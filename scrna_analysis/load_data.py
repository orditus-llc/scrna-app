"""Load single-cell data and check that it is a usable raw-count matrix: one file, or several
samples (one file per sample, or one file with a sample column).

Formats: AnnData `.h5ad`, the 10x Genomics `.h5` file from Cell Ranger
(filtered_feature_bc_matrix.h5; gene expression features only, named by gene symbol), and text
tables `.csv` / `.tsv` / `.txt` (optionally `.gz`; see `text_tables`), Loom and MuData (`other_formats`),
Seurat / SingleCellExperiment objects saved from R as `.rds` / `.rda` / `.RData` (`r_objects`), and a
Matrix Market folder
(10x's filtered_feature_bc_matrix, or any .mtx with two name files) uploaded as one `.zip`, `.tar.gz`
/ `.tgz` or `.tar` (see `archives`). The format is recognized from the file name. Sequencing reads (FASTQ, BAM/SAM/CRAM) and gene annotations (GTF/GFF) are recognized
and refused with an explanation: they aren't count matrices.

The checks are generic (they apply to any dataset): the matrix is non-empty, has no missing
values, and cell names are unique. Duplicate gene names are made unique, as in the reference
analysis, and the number changed is reported. What kind of values the file holds (raw counts or
already processed values, and where in the file) is recognized by `input_values.find_values` and
reported; the user then confirms which values to analyze (`input_values.check_choice`). A file
with only scaled values is refused.

Several samples are combined into one dataset with a `sample` column (and a `condition` column
when conditions are given), keeping the genes measured in every sample; each cell's name gets
its sample's name in front, since different files often reuse the same barcodes. A single
dataset is loaded as it always was (no sample column), so single-sample analyses don't change.

Dataset-specific expectations (e.g. the PBMC3k shape) belong in tests, not here.
"""

from __future__ import annotations

import re
import warnings
from dataclasses import dataclass, field, replace
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

from scrna_analysis import archives, input_values, other_formats, r_objects, text_tables
from scrna_analysis.params import CONDITION_COLUMN_HINTS, MAX_SAMPLES, SAMPLE_COLUMN_HINTS, TISSUE_COLUMN_HINTS

# File-name ending -> format. Shown to users as the accepted formats. Text tables may also end in .gz.
FORMATS = {".h5ad": "AnnData (.h5ad)", ".h5": "10x Genomics (.h5)",
           ".csv": "Text table (.csv)", ".tsv": "Text table (.tsv)", ".txt": "Text table (.txt)",
           ".loom": "Loom (.loom)", ".h5mu": "MuData (.h5mu)",
           ".rds": "R object (.rds)", ".rda": "R data (.rda)", ".rdata": "R data (.RData)",
           # One archive: a Matrix Market folder (e.g. 10x's) or an AnnData Zarr store.
           ".zip": "Archive (.zip)", ".tar.gz": "Archive (.tar.gz)", ".tgz": "Archive (.tgz)", ".tar": "Archive (.tar)"}
COMPRESSIBLE = text_tables.TEXT_ENDINGS  # endings that may carry .gz

# Files that aren't count matrices, with what they are and what to upload instead (also .gz).
_ALIGN = ("Reads must first be aligned to a genome and counted per gene and cell, for example with Cell Ranger, "
          "STARsolo, alevin-fry or kallisto | bustools. Then upload their output: the filtered matrix (.h5) or a "
          "table of counts.")
NOT_COUNT_MATRICES = {
    ".fastq": f"holds raw sequencing reads (FASTQ), not a count matrix. {_ALIGN}",
    ".fq": f"holds raw sequencing reads (FASTQ), not a count matrix. {_ALIGN}",
    ".bam": f"holds aligned sequencing reads (BAM), not a count matrix. {_ALIGN}",
    ".sam": f"holds aligned sequencing reads (SAM), not a count matrix. {_ALIGN}",
    ".cram": f"holds aligned sequencing reads (CRAM), not a count matrix. {_ALIGN}",
    ".gtf": ("is a gene annotation (GTF): it tells alignment tools where genes are, and holds no cells. Upload the "
             "count matrix made with it instead."),
    ".gff": ("is a gene annotation (GFF): it tells alignment tools where genes are, and holds no cells. Upload the "
             "count matrix made with it instead."),
    ".gff3": ("is a gene annotation (GFF3): it tells alignment tools where genes are, and holds no cells. Upload "
              "the count matrix made with it instead."),
    ".mtx": ("is a Matrix Market file on its own; its cell and gene names are in separate files. Upload the whole "
             "folder (matrix, barcodes and features or genes) as one .zip or .tar.gz."),
    ".mm": ("is a Matrix Market file on its own; its cell and gene names are in separate files. Upload the whole "
            "folder (matrix and its two name files) as one .zip or .tar.gz."),
}


def file_format(name: str) -> tuple[str, bool]:
    """A file name's format ending (".csv") and whether it is .gz-compressed. Raises
    `InputValidationError` for files that aren't count matrices and for unsupported formats."""
    lower = name.lower()
    archive = archives.archive_ending(lower)
    if archive is not None:
        return archive, False
    compressed = lower.endswith(".gz")
    ending = Path(lower[:-3] if compressed else lower).suffix
    if ending in NOT_COUNT_MATRICES:
        raise InputValidationError(f"'{name}' {NOT_COUNT_MATRICES[ending]}")
    if ending not in FORMATS or (compressed and ending not in COMPRESSIBLE):
        names = ", ".join(FORMATS.values())
        raise InputValidationError(f"'{name}' isn't a supported format. Use {names} (text tables may be .gz; a "
                                   "matrix folder is uploaded as one archive).")
    return ending, compressed

# Ensembl gene IDs (ENSG00000…, ENSMUSG00000…): a dataset named by these instead of gene
# symbols won't match mitochondrial-gene patterns or marker genes.
ENSEMBL_ID = re.compile(r"^ENS[A-Z]*G\d{6,}")

SAMPLE_KEY = "sample"  # obs column naming each cell's sample (only when there are several)
CONDITION_KEY = "condition"  # obs column with each cell's sample's condition (when given)
DONOR_KEY = "donor"  # obs column with each cell's sample's donor / patient (when given; for pairing samples)
BATCH_KEY = "batch"  # obs column with each cell's sample's batch (when given; for correction and adjustment)
DETAIL_KEYS = (DONOR_KEY, BATCH_KEY)  # optional per-sample details: given for every sample or none
MAX_NAME_LENGTH = 40  # sample and condition names


class InputValidationError(ValueError):
    """The input data can't be analyzed. The message says why."""


@dataclass(frozen=True)
class LoadSummary:
    """What was loaded and what (if anything) was changed on loading."""

    path: str
    n_cells: int
    n_genes: int
    n_duplicate_gene_names: int  # gene names that were made unique (e.g. "TBCE" -> "TBCE-1")
    matrix_format: str  # e.g. "csr_matrix" or "ndarray"
    file_format: str = FORMATS[".h5ad"]
    notes: tuple[str, ...] = field(default_factory=tuple)  # things the user should know (not errors)
    # Several samples: one entry per sample (name, condition, cells, file); empty for one dataset.
    samples: tuple[dict, ...] = field(default_factory=tuple)
    n_genes_not_in_all_samples: int = 0  # genes left out because some sample didn't measure them
    # What kind of values each matrix in the file holds, and the suggested one (see `input_values`).
    values: input_values.FileValues | None = None
    # Text tables: how the table was read (genes in rows or columns, detected or the user's answer).
    table: text_tables.TableInfo | None = None
    # Several samples: how each sample's text table / Matrix Market file was read (sample -> TableInfo).
    tables_by_sample: dict | None = None
    # Several samples: the matrix taken from every file, and its kind in each file (sample -> kind).
    values_used: str | None = None
    kind_by_sample: dict | None = None


def load_dataset(path: str | Path, file_name: str | None = None,
                 genes_in: str | None = None) -> tuple[ad.AnnData, LoadSummary]:
    """Read a `.h5ad` or 10x `.h5` file, make gene names unique, check it, and recognize its values.

    The file is returned as read (with all its matrices); `summary.values` says what each holds.
    Take the values to analyze with `input_values.values_from`.

    Parameters
    ----------
    path
        Where the file is stored.
    file_name
        The file's original name, if `path` is a stored copy (e.g. an upload saved as "0.h5").
        Used to recognize the format and in messages. Defaults to the name in `path`.
    genes_in
        Text tables only: "rows" or "columns" (the user's answer); None = guessed from the names.

    Returns
    -------
    The loaded AnnData (a new object; the file is not changed) and a `LoadSummary`.

    Raises
    ------
    FileNotFoundError
        If the file doesn't exist.
    InputValidationError
        If the format isn't supported, the file can't be read, the matrix fails a basic check,
        or it holds no usable values (e.g. only scaled values).
    """
    path = Path(path)
    name = file_name or path.name
    if not path.is_file():
        raise FileNotFoundError(f"Input file not found: {name}")
    suffix, compressed = file_format(name)
    table = None
    folder = None
    read_info = None
    try:
        with warnings.catch_warnings():
            # Repeated gene names are expected and handled below (made unique and reported).
            warnings.filterwarnings("ignore", message="Variable names are not unique")
            if suffix == ".h5ad":
                adata = ad.read_h5ad(path)
            elif suffix == ".h5":  # 10x .h5: gene expression only (antibody or CRISPR features are left out)
                adata = sc.read_10x_h5(path, gex_only=True)
            elif suffix == ".loom":
                adata, read_info = other_formats.read_loom(path, name)
            elif suffix == ".h5mu":
                adata, read_info = other_formats.read_h5mu(path, name)
            elif suffix in r_objects.R_ENDINGS:
                adata, read_info = r_objects.read_r_file(path, name)
            elif suffix in archives.ARCHIVE_ENDINGS:
                adata, folder = archives.read_archive(path, name, genes_in)
                # A 10x folder's layout is fixed (genes in rows), so only plain Matrix Market files carry the question.
                table = folder.table if folder.layout == "matrix market" else None
            else:
                adata, table = text_tables.read_table(path, name, genes_in)
    except (text_tables.TableError, archives.ArchiveError, other_formats.FormatError, r_objects.RObjectError) as error:
        raise InputValidationError(str(error)) from None
    except Exception as error:  # a damaged or mislabeled file
        raise InputValidationError(
            f"'{name}' couldn't be read as {FORMATS[suffix]}: {error}"
        ) from error

    n_duplicate_gene_names = int(adata.var_names.duplicated().sum())
    if n_duplicate_gene_names:
        adata.var_names_make_unique()

    check_matrix(adata)
    found = input_values.find_values(adata)
    if found.suggested is None:
        raise InputValidationError(" ".join(found.notes))

    notes = []  # the values' notes stay with `summary.values` (shown with "What's in the file?")
    shown_format = FORMATS[suffix].replace(")", ".gz)") if compressed else FORMATS[suffix]
    if folder is not None:  # e.g. "Archive (.zip) · 10x Genomics folder, in outs/filtered_feature_bc_matrix"
        shown_format += " · " + {"10x": "10x Genomics folder", "matrix market": "Matrix Market folder",
                                 "zarr": "AnnData Zarr store"}[folder.layout]
        shown_format += f", in {folder.folder}" if folder.folder else ""
    if read_info is not None:  # Loom / MuData: what was read, and what was left out
        shown_format += f" · {read_info.detail}" if read_info.detail else ""
        notes.extend(read_info.notes)
    if looks_like_gene_ids(adata.var_names):
        notes.append(
            "Genes are named by Ensembl IDs (e.g. ENSG…), not gene symbols. Mitochondrial genes "
            "and marker genes are found by symbol, so they may not be found."
        )

    summary = LoadSummary(
        path=str(path),
        n_cells=adata.n_obs,
        n_genes=adata.n_vars,
        n_duplicate_gene_names=n_duplicate_gene_names,
        matrix_format=type(adata.X).__name__,
        file_format=shown_format,
        notes=tuple(notes),
        values=found,
        table=table,
    )
    return adata, summary


def looks_like_gene_ids(names) -> bool:
    """True if most gene names are Ensembl IDs rather than gene symbols."""
    names = list(names)
    if not names:
        return False
    return sum(bool(ENSEMBL_ID.match(str(n))) for n in names) > len(names) / 2


def load_h5ad(path: str | Path) -> tuple[ad.AnnData, LoadSummary]:
    """Read an `.h5ad` file (see `load_dataset`). Raises `InputValidationError` for other formats."""
    path = Path(path)
    if path.suffix != ".h5ad":
        raise InputValidationError(f"Expected an .h5ad file, got '{path.name}'.")
    return load_dataset(path)


def check_matrix(adata: ad.AnnData) -> None:
    """Raise `InputValidationError` if `adata.X` fails a basic check (any kind of values): there
    are cells and genes, cell names are unique, there are no NaN values, and not every value is zero."""
    if adata.n_obs == 0 or adata.n_vars == 0:
        raise InputValidationError(
            f"The matrix is empty ({adata.n_obs:,} cells × {adata.n_vars:,} genes)."
        )
    if not adata.obs_names.is_unique:
        n_dup = int(adata.obs_names.duplicated().sum())
        raise InputValidationError(
            f"{n_dup} cell names are duplicated. Cell barcodes must be unique."
        )
    values = _stored_values(adata.X)
    if np.isnan(values).any():
        raise InputValidationError("The matrix contains missing (NaN) values.")
    if not values.any():
        raise InputValidationError("All values are zero.")


def validate_raw_counts(adata: ad.AnnData) -> None:
    """Raise `InputValidationError` if `adata.X` isn't a usable raw-count matrix.

    Checks, in order: there are cells and genes; cell names are unique; there are no
    NaN values; values are non-negative; values are whole numbers (normalized or
    log-transformed data has fractions); and at least one count is non-zero.
    """
    if adata.n_obs == 0 or adata.n_vars == 0:
        raise InputValidationError(
            f"The matrix is empty ({adata.n_obs:,} cells × {adata.n_vars:,} genes)."
        )
    if not adata.obs_names.is_unique:
        n_dup = int(adata.obs_names.duplicated().sum())
        raise InputValidationError(
            f"{n_dup} cell names are duplicated. Cell barcodes must be unique."
        )

    values = _stored_values(adata.X)
    if np.isnan(values).any():
        raise InputValidationError("The matrix contains NaN values; raw counts can't be NaN.")
    if (values < 0).any():
        raise InputValidationError(
            "The matrix contains negative values, so it isn't raw counts "
            "(it may be scaled or batch-corrected data)."
        )
    if not np.array_equal(values, np.round(values)):
        raise InputValidationError(
            "The matrix contains non-integer values, so it isn't raw counts "
            "(it may already be normalized or log-transformed)."
        )
    if not values.any():
        raise InputValidationError("All counts are zero.")


def _stored_values(matrix) -> np.ndarray:
    """The stored values of a dense or sparse matrix, as a flat array.

    For sparse matrices only the stored (non-zero) entries are returned; the implicit
    zeros are valid counts and don't need checking.
    """
    if sparse.issparse(matrix):
        return np.asarray(matrix.data)
    return np.asarray(matrix).ravel()


# --- Several samples -----------------------------------------------------------------------

@dataclass(frozen=True)
class SampleFile:
    """One sample's file, as the user named it (`condition` is optional, e.g. "control")."""

    path: str
    name: str
    file_name: str | None = None  # the original name, if `path` is a stored copy (an upload)
    condition: str | None = None
    donor: str | None = None  # the donor / patient the sample came from (optional; pairs samples)
    batch: str | None = None  # the batch it was processed in (optional; for batch correction / adjustment)


def clean_name(value, what: str) -> str:
    """A sample or condition name, tidied (spaces). Raises `InputValidationError` if unusable."""
    name = " ".join(str(value).split())
    if not name:
        raise InputValidationError(f"Every {what} needs a name.")
    if len(name) > MAX_NAME_LENGTH:
        raise InputValidationError(f"The {what} name '{name[:30]}…' is too long; keep it under {MAX_NAME_LENGTH} characters.")
    return name


def _check_sample_count(names: list[str]) -> None:
    if len(names) < 2:
        raise InputValidationError("Several samples need at least two; load a single file as one dataset instead.")
    if len(names) > MAX_SAMPLES:
        raise InputValidationError(f"{len(names)} samples is more than the app handles for now ({MAX_SAMPLES}).")
    repeated = sorted({n for n in names if names.count(n) > 1})
    if repeated:
        raise InputValidationError(f"Sample names must be different; repeated: {', '.join(repeated)}.")


def load_samples(files: list[SampleFile], where: str | None = None,
                 genes_in: str | dict[str, str] | None = None) -> tuple[ad.AnnData, LoadSummary]:
    """Load one file per sample (each checked like `load_dataset`) and combine them: a `sample`
    column, a `condition` column if any condition is given, each cell named "<sample>:<barcode>",
    and only the genes measured in every sample (how many were left out is reported).

    The same matrix is taken from every file (`where`, see `input_values`; default: the suggested
    one, which must be usable in every file). Every sample must hold the same kind of values (raw
    counts and log-transformed raw counts count as the same, since both give raw counts).
    `summary.values` lists the matrices usable in every file with their kind.

    `genes_in` (text tables / Matrix Market files): one answer for every file, or sample name ->
    "rows" / "columns" (the user's answer per file; files left out use what their names show)."""
    names = [clean_name(f.name, "sample") for f in files]
    _check_sample_count(names)
    details = {key: [clean_name(getattr(f, key), key) if getattr(f, key) and str(getattr(f, key)).strip() else None
                     for f in files] for key in DETAIL_KEYS}
    for key, given in details.items():  # all or none: a half-filled column would pair or correct wrongly
        missing = [n for n, v in zip(names, given) if v is None]
        if missing and len(missing) < len(names):
            raise InputValidationError(f"Give a {key} for every sample or for none; missing for {', '.join(missing)}.")

    def layout(name: str) -> str | None:
        return genes_in.get(name) if isinstance(genes_in, dict) else genes_in

    loaded = [(f, name, *load_dataset(f.path, f.file_name, layout(name))) for f, name in zip(files, names)]
    loaded = _match_unclear_layouts(loaded, layout)
    found = _common_values([(name, s.values) for _, name, _, s in loaded])
    where = where or found.suggested
    if where is None or where not in {s.where for s in found.sources if s.usable}:
        raise InputValidationError("The samples' files don't share a matrix of usable values, so they can't be "
                                   "combined. Use files that hold the same kind of values.")
    parts, samples, notes, formats = [], [], [], set()
    id_named = []
    kind_by_sample = {}
    for f, name, adata, s in loaded:
        kind_by_sample[name] = s.values.source(where).kind
        adata = input_values.values_from(adata, where)
        condition = clean_name(f.condition, "condition") if f.condition and str(f.condition).strip() else None
        adata.obs_names = [f"{name}:{barcode}" for barcode in adata.obs_names]
        adata.obs[SAMPLE_KEY] = name
        if condition is not None:
            adata.obs[CONDITION_KEY] = condition
        i = names.index(name)
        extra = {key: details[key][i] for key in DETAIL_KEYS if details[key][i] is not None}
        for key, value in extra.items():
            adata.obs[key] = value
        id_named.append(looks_like_gene_ids(adata.var_names))
        formats.add(s.file_format)
        samples.append({"name": name, "condition": condition, **extra, "n_cells": s.n_cells, "n_genes": s.n_genes,
                        "file": f.file_name or Path(f.path).name, "path": str(f.path)})
        parts.append(adata)
    if len(set(id_named)) > 1:
        raise InputValidationError("Some samples name genes by Ensembl ID and others by gene symbol, so their genes "
                                   "can't be matched. Use the same gene naming for every sample.")
    if any(s["condition"] for s in samples):
        for adata in parts:
            if CONDITION_KEY not in adata.obs:
                adata.obs[CONDITION_KEY] = ""
    all_genes = set().union(*(set(a.var_names) for a in parts))
    combined = ad.concat(parts, join="inner", merge="same")
    combined.obs[SAMPLE_KEY] = pd.Categorical(combined.obs[SAMPLE_KEY], categories=names)
    for key in (CONDITION_KEY, *DETAIL_KEYS):
        if key in combined.obs:
            combined.obs[key] = combined.obs[key].astype("category")
    if combined.n_vars == 0:
        raise InputValidationError("The samples have no genes in common, so they can't be combined.")
    dropped = len(all_genes) - combined.n_vars
    if dropped:
        notes.append(f"{dropped:,} genes measured in only some samples were left out; {combined.n_vars:,} genes "
                     "are in every sample.")
    if any(id_named):
        notes.append("Genes are named by Ensembl IDs (e.g. ENSG…), not gene symbols. Mitochondrial genes "
                     "and marker genes are found by symbol, so they may not be found.")
    return combined, LoadSummary(
        path=str(files[0].path), n_cells=combined.n_obs, n_genes=combined.n_vars, n_duplicate_gene_names=0,
        matrix_format=type(combined.X).__name__, file_format=" + ".join(sorted(formats)), notes=tuple(notes),
        samples=tuple(samples), n_genes_not_in_all_samples=dropped, values=found, values_used=where,
        kind_by_sample=kind_by_sample,
        tables_by_sample={name: s.table for _, name, _, s in loaded if s.table is not None} or None)


def _match_unclear_layouts(loaded: list, layout) -> list:
    """Tables whose names don't show the layout (and that the user hasn't answered) are turned the way round
    that shares gene names with the other samples (app's own rule, 2026-11-30): files of known layout give
    the reference genes; when there are none, the first unclear table is the reference (and is still asked)."""
    def unclear(s):
        return s.table is not None and s.table.detected is None
    unanswered = [i for i, (_, name, _, s) in enumerate(loaded) if unclear(s) and layout(name) is None]
    if not unanswered:
        return loaded
    reference = set().union(*(set(a.var_names) for i, (_, _, a, _) in enumerate(loaded) if i not in unanswered))
    if not reference:
        reference = set(loaded[unanswered[0]][2].var_names)
        unanswered = unanswered[1:]
    out = list(loaded)
    for i in unanswered:
        f, name, adata, s = out[i]
        as_read, turned = len(reference & set(adata.var_names)), len(reference & set(adata.obs_names))
        if max(as_read, turned) == 0:
            continue  # no clue: still asked
        genes_in = s.table.genes_in
        if turned > as_read:
            adata = adata.T.copy()
            genes_in = (text_tables.GENES_IN_COLUMNS if genes_in == text_tables.GENES_IN_ROWS
                        else text_tables.GENES_IN_ROWS)
        table = replace(s.table, genes_in=genes_in, detected=genes_in,
                        reason="its names match the other samples' genes")
        out[i] = (f, name, adata, replace(s, table=table, values=input_values.find_values(adata),
                                          n_cells=adata.n_obs, n_genes=adata.n_vars))
    return out


def _same_kind(kinds: set[str]) -> bool:
    """Whether these kinds of values can be analyzed together."""
    raw_kinds = {input_values.RAW_COUNTS, input_values.LOG_COUNTS}
    return len(kinds) == 1 or kinds <= raw_kinds


def _common_values(found: list[tuple[str, input_values.FileValues]]) -> input_values.FileValues:
    """The matrices present in every sample's file. A matrix whose kind differs between samples is
    listed as unusable (scaled) only if any sample's is scaled; otherwise samples of different kinds
    are refused. Suggested: the first sample's suggestion if it is usable in every file."""
    first = found[0][1]
    common = []
    for source in first.sources:
        in_all = [(name, fv.source(source.where)) for name, fv in found
                  if source.where in {s.where for s in fv.sources}]
        if len(in_all) < len(found):
            continue
        kinds = {s.kind for _, s in in_all}
        if not _same_kind(kinds):
            if input_values.SCALED in kinds:
                continue
            detail = "; ".join(f"{name}: {input_values.KIND_TEXT[s.kind].lower()}" for name, s in in_all)
            raise InputValidationError(f"The samples hold different kinds of values in the "
                                       f"{source.label.lower() if source.where != input_values.RAW_PART else 'raw part'} "
                                       f"({detail}). Use the same kind of values for every sample.")
        common.append(input_values.ValueSource(
            where=source.where, kind=source.kind if len(kinds) == 1 else input_values.RAW_COUNTS,
            n_cells=sum(s.n_cells for _, s in in_all), n_genes=min(s.n_genes for _, s in in_all),
            target_total=source.target_total if len(kinds) == 1 else None,
            max_value=max(s.max_value for _, s in in_all)))
    usable = [s.where for s in common if s.usable]
    suggested = first.suggested if first.suggested in usable else next(iter(usable), None)
    return input_values.FileValues(sources=tuple(common), suggested=suggested,
                                   notes=first.notes if suggested == first.suggested else ())


def tissues_found(obs: pd.DataFrame) -> dict | None:
    """When a tissue column (`TISSUE_COLUMN_HINTS`, names compared ignoring case) holds more than one tissue:
    {column, tissues: [{tissue, n_cells}] largest first}. None otherwise (no such column, or one tissue)."""
    for hint in TISSUE_COLUMN_HINTS:
        column = next((c for c in obs.columns if str(c).lower() == hint), None)
        if column is None:
            continue
        counts = obs[column].dropna().astype(str).value_counts()
        if len(counts) > 1:
            return {"column": str(column), "tissues": [{"tissue": t, "n_cells": int(n)} for t, n in counts.items()]}
    return None


def sample_column_choices(adata: ad.AnnData) -> list[dict]:
    """Columns of a loaded file that could name samples (or conditions): text or category columns
    with 2 to `MAX_SAMPLES` values and none missing. Each: {column, n_values, values (up to 6),
    hint: "sample" | "condition" | None}, likely sample columns first. Only suggestions."""
    def hint(column: str) -> str | None:
        low = column.lower()
        if low in SAMPLE_COLUMN_HINTS:
            return "sample"
        if low in CONDITION_COLUMN_HINTS:
            return "condition"
        return None

    found = []
    for column in adata.obs.columns:
        values = adata.obs[column]
        if not (isinstance(values.dtype, pd.CategoricalDtype) or values.dtype == object or pd.api.types.is_string_dtype(values)):
            continue
        if values.isna().any():
            continue
        unique = pd.unique(values.astype(str))
        if 2 <= len(unique) <= MAX_SAMPLES:
            found.append({"column": str(column), "n_values": len(unique), "values": [str(v) for v in unique[:6]],
                          "hint": hint(str(column))})
    order = {"sample": 0, None: 1, "condition": 2}
    return sorted(found, key=lambda c: (order[c["hint"]], SAMPLE_COLUMN_HINTS.index(c["column"].lower())
                                        if c["hint"] == "sample" else 0, c["column"]))


def samples_from_column(adata: ad.AnnData, sample_column: str, condition_column: str | None = None,
                        file_name: str | None = None) -> tuple[ad.AnnData, tuple[dict, ...], tuple[str, ...]]:
    """Use a column of a loaded file as its samples (and optionally another as conditions). Returns
    a new AnnData with `sample` (and `condition`) columns, the samples, and notes. A sample can have
    only one condition: when a sample's cells fall under several conditions, each combination is
    its own sample ("patient_1 · ctrl"), and a note says so (the app's own rule)."""
    for column in (sample_column, condition_column):
        if column is not None and column not in adata.obs:
            raise InputValidationError(f"The file has no column named '{column}'.")
    if condition_column == sample_column:
        raise InputValidationError("Choose different columns for the samples and the conditions.")
    if adata.obs[sample_column].isna().any():
        raise InputValidationError(f"Some cells have no value in '{sample_column}', so their sample is unknown.")
    out = adata.copy()
    sample = out.obs[sample_column].astype(str).map(lambda v: " ".join(v.split()))
    notes = []
    if condition_column is not None:
        if out.obs[condition_column].isna().any():
            raise InputValidationError(f"Some cells have no value in '{condition_column}', so their condition is unknown.")
        condition = out.obs[condition_column].astype(str).map(lambda v: " ".join(v.split()))
        mixed = pd.crosstab(sample, condition).gt(0).sum(axis=1)
        if (mixed > 1).any():
            sample = sample + " · " + condition
            notes.append(f"Each value of '{sample_column}' has cells under several conditions, so each combination of "
                         f"'{sample_column}' and '{condition_column}' is treated as its own sample.")
        out.obs[CONDITION_KEY] = pd.Categorical(condition)
    names = list(pd.unique(sample))
    for name in names:
        clean_name(name, "sample")
    _check_sample_count(names)
    out.obs[SAMPLE_KEY] = pd.Categorical(sample, categories=names)
    counts = out.obs[SAMPLE_KEY].value_counts()
    first_condition = (out.obs.groupby(SAMPLE_KEY, observed=True)[CONDITION_KEY].first()
                       if CONDITION_KEY in out.obs else {})
    samples = tuple({"name": n, "condition": (str(first_condition[n]) if CONDITION_KEY in out.obs else None),
                     "n_cells": int(counts[n]), "file": file_name, "column": sample_column} for n in names)
    return out, samples, tuple(notes)
