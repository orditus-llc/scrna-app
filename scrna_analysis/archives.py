"""Read a Matrix Market folder or an AnnData Zarr store uploaded as one archive (.zip, .tar.gz / .tgz or .tar).

An AnnData Zarr store (a folder written by `adata.write_zarr`, holding X, obs, var, …) is read with
AnnData's own reader. Otherwise the archive must hold a Matrix Market folder:

The usual layout is 10x Genomics' (Cell Ranger's `filtered_feature_bc_matrix/`): `matrix.mtx` with
`barcodes.tsv` and `features.tsv` (or `genes.tsv` in older versions), each optionally .gz. A plain
Matrix Market file (`.mtx` / `.mm`) with two name files is read too: which name file is which follows
from the matrix's size, and whether genes are its rows or columns from the names (or the user's answer).

Unpacking is careful, because archives come from users: nothing may land outside a fresh temporary
folder (no `..` or absolute paths), links and device files are refused, and the number of files and
the total unpacked size are limited (an archive can be built to expand enormously). The folder is
deleted after reading.
"""

from __future__ import annotations

import shutil
import tarfile
import tempfile
import zipfile
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import io as sio
from scipy import sparse

from scrna_analysis import text_tables

ARCHIVE_ENDINGS = (".zip", ".tar.gz", ".tgz", ".tar")
MAX_FILES = 1000  # the app's own rule
MAX_UNPACKED_BYTES = 20 * 1024**3  # 20 GB, the app's own rule
MATRIX_ENDINGS = (".mtx", ".mm")


class ArchiveError(ValueError):
    """The archive can't be used. The message says why."""


@dataclass(frozen=True)
class MatrixFolder:
    """The matrix found in an archive and how it was read."""

    folder: str  # its folder inside the archive ("" = top level)
    layout: str  # "10x", "matrix market" or "zarr"
    table: text_tables.TableInfo | None  # genes in rows or columns (detected or the user's answer); None for Zarr


def archive_ending(name: str) -> str | None:
    """The archive ending of a file name (".tar.gz" before ".gz"), or None."""
    lower = name.lower()
    return next((e for e in ARCHIVE_ENDINGS if lower.endswith(e)), None)


def _safe_name(name: str) -> PurePosixPath:
    path = PurePosixPath(name.replace("\\", "/"))
    if path.is_absolute() or ".." in path.parts or (path.parts and path.parts[0].endswith(":")):
        raise ArchiveError(f"The archive has an entry that points outside its folder ('{name}'), so it isn't unpacked.")
    return path


def unpack(path: str | Path, file_name: str, into: Path) -> None:
    """Unpack the archive into the (empty) folder `into`, checking every entry first."""
    ending = archive_ending(file_name)
    try:
        if ending == ".zip":
            with zipfile.ZipFile(path) as z:
                entries = [i for i in z.infolist() if not i.is_dir()]
                _check(len(entries), sum(i.file_size for i in entries))
                for info in entries:
                    if (info.external_attr >> 16) & 0o170000 == 0o120000:  # a link stored in the zip
                        raise ArchiveError(f"The archive has a link ('{info.filename}'); links aren't unpacked.")
                    target = into / _safe_name(info.filename)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    with z.open(info) as src, open(target, "wb") as dst:
                        shutil.copyfileobj(src, dst)
        else:
            mode = "r:gz" if ending in (".tar.gz", ".tgz") else "r:"
            with tarfile.open(path, mode) as t:
                members = t.getmembers()
                for m in members:
                    _safe_name(m.name)
                    if not (m.isfile() or m.isdir()):
                        raise ArchiveError(f"The archive has a link or special file ('{m.name}'); only folders and "
                                           "files are unpacked.")
                files = [m for m in members if m.isfile()]
                _check(len(files), sum(m.size for m in files))
                for m in files:
                    target = into / _safe_name(m.name)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    with t.extractfile(m) as src, open(target, "wb") as dst:
                        shutil.copyfileobj(src, dst)
    except ArchiveError:
        raise
    except (zipfile.BadZipFile, tarfile.TarError, OSError, EOFError) as error:
        raise ArchiveError(f"'{file_name}' couldn't be unpacked: {error}") from error


def _check(n_files: int, n_bytes: int) -> None:
    if n_files > MAX_FILES:
        raise ArchiveError(f"The archive holds {n_files:,} files; at most {MAX_FILES:,} are unpacked. Upload only "
                           "the matrix folder.")
    if n_bytes > MAX_UNPACKED_BYTES:
        raise ArchiveError(f"The archive would unpack to {n_bytes / 1024**3:,.1f} GB; at most "
                           f"{MAX_UNPACKED_BYTES / 1024**3:,.0f} GB is allowed. Upload only the matrix folder.")


def _zarr_stores(root: Path) -> list[Path]:
    """AnnData Zarr stores in the unpacked folder: a Zarr group (.zgroup or zarr.json) with obs and var."""
    stores = [p for p in sorted(root.rglob("*")) if p.is_dir() and "__MACOSX" not in p.parts
              and ((p / ".zgroup").is_file() or (p / "zarr.json").is_file())
              and (p / "obs").is_dir() and (p / "var").is_dir()]
    # A store's own subgroups (e.g. layers) don't count separately.
    return [s for s in stores if not any(o != s and o in s.parents for o in stores)]


def _strip_gz(name: str) -> str:
    return name[:-3] if name.lower().endswith(".gz") else name


def _matrices(root: Path) -> list[Path]:
    """Matrix Market files in the unpacked folder (macOS's hidden "._" copies left out)."""
    return sorted(p for p in root.rglob("*") if p.is_file() and not p.name.startswith("._")
                  and "__MACOSX" not in p.parts and _strip_gz(p.name).lower().endswith(MATRIX_ENDINGS))


def _name_files(folder: Path, matrix: Path) -> list[Path]:
    return sorted(p for p in folder.iterdir() if p.is_file() and p != matrix and not p.name.startswith("._")
                  and _strip_gz(p.name).lower().endswith((".tsv", ".txt", ".csv")))


def _read_names(path: Path) -> pd.DataFrame:
    """A name file: one name per line (tab-separated columns allowed), no header."""
    return pd.read_csv(path, sep="\t", header=None, dtype=str, compression="infer").fillna("")


def read_archive(path: str | Path, file_name: str, genes_in: str | None = None) -> tuple[ad.AnnData, MatrixFolder]:
    """Unpack and read the Matrix Market folder in an archive, as cells × genes. Raises `ArchiveError`."""
    into = Path(tempfile.mkdtemp(prefix="orditus_archive_"))
    try:
        unpack(path, file_name, into)
        stores = _zarr_stores(into)
        if len(stores) > 1:
            raise ArchiveError(f"'{file_name}' holds {len(stores)} AnnData Zarr stores; upload one per archive.")
        if stores:
            try:
                adata = ad.read_zarr(stores[0])
            except Exception as error:
                raise ArchiveError(f"The Zarr store in '{file_name}' couldn't be read: {error}") from error
            inside = str(stores[0].relative_to(into)) if stores[0] != into else ""
            return adata, MatrixFolder(folder=inside, layout="zarr", table=None)
        matrices = _matrices(into)
        if not matrices:
            raise ArchiveError(f"'{file_name}' has no Matrix Market file (matrix.mtx or .mm, optionally .gz) and no "
                               "AnnData Zarr store. Upload the matrix folder (e.g. Cell Ranger's filtered_feature_bc_matrix) "
                               "or the .zarr folder.")
        if len(matrices) > 1:
            where = ", ".join(str(m.relative_to(into)) for m in matrices)
            raise ArchiveError(f"'{file_name}' holds {len(matrices)} matrices ({where}). Upload one matrix folder per "
                               "archive; for several samples, choose one archive per sample.")
        matrix = matrices[0]
        folder = matrix.parent
        inside = str(folder.relative_to(into)) if folder != into else ""
        lower = {_strip_gz(p.name).lower(): p for p in _name_files(folder, matrix)}
        if "barcodes.tsv" in lower and ("features.tsv" in lower or "genes.tsv" in lower):
            return _read_10x(folder, matrix, lower), MatrixFolder(
                folder=inside, layout="10x",
                table=text_tables.TableInfo(genes_in=text_tables.GENES_IN_ROWS, detected=text_tables.GENES_IN_ROWS,
                                            reason="it is a 10x Genomics matrix folder", separator="tab"))
        adata, table = _read_plain(folder, matrix, genes_in)
        return adata, MatrixFolder(folder=inside, layout="matrix market", table=table)
    finally:
        shutil.rmtree(into, ignore_errors=True)


def _read_10x(folder: Path, matrix: Path, files: dict[str, Path]) -> ad.AnnData:
    """Scanpy's 10x reader. It expects the standard names, so the files are linked under them first."""
    standard = folder / "_orditus_10x"
    standard.mkdir()
    v3 = "features.tsv" in files
    gz = ".gz" if v3 else ""
    for name, source in (("matrix.mtx", matrix), ("barcodes.tsv", files["barcodes.tsv"]),
                         ("features.tsv" if v3 else "genes.tsv", files["features.tsv" if v3 else "genes.tsv"])):
        target = standard / (name + gz)
        if v3 and not source.name.lower().endswith(".gz"):
            import gzip
            with open(source, "rb") as src, gzip.open(target, "wb") as dst:
                shutil.copyfileobj(src, dst)
        elif not v3 and source.name.lower().endswith(".gz"):
            import gzip
            with gzip.open(source, "rb") as src, open(target, "wb") as dst:
                shutil.copyfileobj(src, dst)
        else:
            shutil.copyfile(source, target)
    try:
        return sc.read_10x_mtx(standard, var_names="gene_symbols", make_unique=False, gex_only=True)
    except Exception as error:
        raise ArchiveError(f"The 10x matrix folder couldn't be read: {error}") from error


def _read_plain(folder: Path, matrix: Path, genes_in: str | None) -> tuple[ad.AnnData, text_tables.TableInfo]:
    """A Matrix Market file with two name files: one names the matrix's rows, the other its columns."""
    try:
        values = sparse.csr_matrix(sio.mmread(matrix))
    except Exception as error:
        raise ArchiveError(f"'{matrix.name}' couldn't be read as a Matrix Market file: {error}") from error
    n_rows, n_cols = values.shape
    names = {p: _read_names(p).iloc[:, 0] for p in _name_files(folder, matrix)}
    for_rows = [p for p, n in names.items() if len(n) == n_rows]
    for_cols = [p for p, n in names.items() if len(n) == n_cols and p not in for_rows[:1]]
    if not for_rows or not for_cols or (n_rows == n_cols and len(names) != 2):
        raise ArchiveError(f"Next to '{matrix.name}' there must be two name files: one with {n_rows:,} names (its rows) "
                           f"and one with {n_cols:,} names (its columns).")
    rows, cols = pd.Index(names[for_rows[0]].astype(str)), pd.Index(names[for_cols[0]].astype(str))
    detected, reason = text_tables.guess_genes_in(rows, cols)
    used = genes_in or detected or text_tables.GENES_IN_ROWS
    if used == text_tables.GENES_IN_ROWS:
        adata = ad.AnnData(X=values.T.tocsr().astype(np.float32), obs=pd.DataFrame(index=cols),
                           var=pd.DataFrame(index=rows))
    else:
        adata = ad.AnnData(X=values.astype(np.float32), obs=pd.DataFrame(index=rows), var=pd.DataFrame(index=cols))
    return adata, text_tables.TableInfo(genes_in=used, detected=detected, reason=reason, separator="tab")
