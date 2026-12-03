"""Read a count matrix stored as a text table (.csv, .tsv, .txt, optionally .gz-compressed).

A table has one row per gene and one column per cell, or the other way round. The first column holds
the row names and the first line the column names. Columns of text (not numbers) are kept as
annotations of the rows (e.g. a gene-symbol column next to gene IDs, or a cell-type column), never as
expression values.

Whether genes are in the rows or the columns is guessed from the names (cell barcodes, Ensembl gene
IDs, mitochondrial gene names); when the names don't tell, the user is asked on Data Overview. Until
then the table is read with genes in the rows, the more common layout.

The table is read in pieces and stored sparse, so a large table never needs all its values in memory
at once as numbers. Generic: no dataset-specific names or sizes.
"""

from __future__ import annotations

import csv
import gzip
import re
from dataclasses import dataclass, field
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

GENES_IN_ROWS = "rows"
GENES_IN_COLUMNS = "columns"
GENES_IN = (GENES_IN_ROWS, GENES_IN_COLUMNS)

TEXT_ENDINGS = (".csv", ".tsv", ".txt")
CHUNK_ROWS = 2000  # rows read at a time

# Clues in names (the app's own rules). A cell barcode contains a run of 8+ DNA letters
# (10x: AAACCTGAGAAGGCCT-1, often with a sample prefix or suffix); an Ensembl gene ID starts with
# ENS…G and digits; mitochondrial genes start with a known prefix.
BARCODE = re.compile(r"[ACGTN]{8,}")
GENE_ID = re.compile(r"^ENS[A-Z]*G\d{6,}")
MITO = re.compile(r"^(MT-|mt-|Mt-|mt:)")
CLEAR_SHARE = 0.5  # more than half of the names must show a clue
TEXT_COLUMN_SHARE = 0.5  # a column is values when more than half of its filled entries are numbers


class TableError(ValueError):
    """The table can't be read as a count matrix. The message says why."""


@dataclass(frozen=True)
class TableInfo:
    """How the table was read."""

    genes_in: str  # GENES_IN_ROWS or GENES_IN_COLUMNS: the layout used
    detected: str | None  # the layout the names show, or None when they don't tell
    reason: str  # why, in words
    separator: str  # "comma", "tab" or "spaces"
    annotation_columns: tuple[str, ...] = field(default_factory=tuple)  # text columns kept as annotations


def _open(path: Path, compressed: bool):
    return gzip.open(path, "rt", newline="") if compressed else open(path, newline="")


def _separator(path: Path, ending: str, compressed: bool) -> tuple[str, str]:
    """The column separator (for pandas) and its name. .csv = comma, .tsv = tab; .txt is looked at."""
    if ending == ".csv":
        return ",", "comma"
    if ending == ".tsv":
        return "\t", "tab"
    with _open(path, compressed) as f:
        first = f.readline()
    if "\t" in first:
        return "\t", "tab"
    if "," in first:
        return ",", "comma"
    return r"\s+", "spaces"


def _share(names: pd.Index, pattern: re.Pattern) -> float:
    names = names.astype(str)
    return float(np.mean([bool(pattern.search(n)) for n in names])) if len(names) else 0.0


def guess_genes_in(row_names: pd.Index, column_names: pd.Index) -> tuple[str | None, str]:
    """Whether genes are in the rows or the columns, from the names (or None), and why."""
    row_bc, col_bc = _share(row_names, BARCODE), _share(column_names, BARCODE)
    if col_bc > CLEAR_SHARE and row_bc <= CLEAR_SHARE:
        return GENES_IN_ROWS, "the column names look like cell barcodes"
    if row_bc > CLEAR_SHARE and col_bc <= CLEAR_SHARE:
        return GENES_IN_COLUMNS, "the row names look like cell barcodes"
    row_ids, col_ids = _share(row_names, GENE_ID), _share(column_names, GENE_ID)
    if row_ids > CLEAR_SHARE and col_ids <= CLEAR_SHARE:
        return GENES_IN_ROWS, "the row names are Ensembl gene IDs"
    if col_ids > CLEAR_SHARE and row_ids <= CLEAR_SHARE:
        return GENES_IN_COLUMNS, "the column names are Ensembl gene IDs"
    row_mt = any(MITO.match(str(n)) for n in row_names)
    col_mt = any(MITO.match(str(n)) for n in column_names)
    if row_mt and not col_mt:
        return GENES_IN_ROWS, "the row names include mitochondrial genes (MT-…)"
    if col_mt and not row_mt:
        return GENES_IN_COLUMNS, "the column names include mitochondrial genes (MT-…)"
    return None, "the names don't show which are genes and which are cells"


def read_table(path: str | Path, file_name: str, genes_in: str | None = None) -> tuple[ad.AnnData, TableInfo]:
    """Read a text table as cells × genes. `genes_in` is the user's answer (None = guess from the
    names; when they don't tell, genes in rows). Raises `TableError` with a plain-language message."""
    path = Path(path)
    lower = file_name.lower()
    compressed = lower.endswith(".gz")
    ending = Path(lower[:-3] if compressed else lower).suffix
    if genes_in is not None and genes_in not in GENES_IN:
        raise TableError("Say whether genes are in the rows or the columns of the table.")
    sep, sep_name = _separator(path, ending, compressed)

    try:
        reader = pd.read_csv(path, sep=sep, index_col=0, chunksize=CHUNK_ROWS, dtype=str,
                             compression="gzip" if compressed else None, engine="c" if sep != r"\s+" else "python",
                             quoting=csv.QUOTE_MINIMAL, keep_default_na=False)
        blocks, row_names, text_parts = [], [], []
        numeric: list[str] | None = None
        text: list[str] = []
        for chunk in reader:
            if numeric is None:  # the first piece decides which columns hold numbers
                if chunk.shape[1] == 0:
                    raise TableError(f"'{file_name}' has only one column; a count table needs names plus values.")
                # A column is text (an annotation) when most of its filled values aren't numbers; a column of
                # numbers with a few bad values stays a value column, and the bad values are reported below.
                as_numbers = chunk.apply(pd.to_numeric, errors="coerce")
                filled = chunk.apply(lambda c: c.str.strip() != "")
                numeric = [c for c in chunk.columns
                           if as_numbers[c][filled[c]].notna().mean() > TEXT_COLUMN_SHARE or not filled[c].any()]
                text = [c for c in chunk.columns if c not in numeric]
                if not numeric:
                    raise TableError(f"'{file_name}' has no columns of numbers, so it isn't a count table.")
            values = chunk[numeric].apply(lambda c: c.str.strip().replace("", "nan"))
            try:
                block = values.astype(np.float32).to_numpy()
            except ValueError:
                bad = values.apply(pd.to_numeric, errors="coerce").isna() & (values != "nan")
                row, column = bad.stack()[bad.stack()].index[0]
                raise TableError(f"'{file_name}' has a value that isn't a number in row '{row}', column "
                                 f"'{column}' (\"{values.loc[row, column]}\").") from None
            blocks.append(sparse.csr_matrix(block))
            row_names.extend(chunk.index.astype(str))
            if text:
                text_parts.append(chunk[text])
    except TableError:
        raise
    except Exception as error:  # damaged or not a table
        raise TableError(f"'{file_name}' couldn't be read as a text table: {error}") from error
    if not row_names:
        raise TableError(f"'{file_name}' has no rows of values.")

    matrix = sparse.vstack(blocks).tocsr()
    rows = pd.Index(row_names)
    columns = pd.Index([str(c) for c in numeric])
    annotations = pd.concat(text_parts) if text_parts else pd.DataFrame(index=rows)
    annotations.index = rows

    detected, reason = guess_genes_in(rows, columns)
    used = genes_in or detected or GENES_IN_ROWS
    if used == GENES_IN_ROWS:
        adata = ad.AnnData(X=matrix.T.tocsr(), obs=pd.DataFrame(index=columns), var=annotations)
    else:
        adata = ad.AnnData(X=matrix, obs=annotations, var=pd.DataFrame(index=columns))
    info = TableInfo(genes_in=used, detected=detected, reason=reason, separator=sep_name,
                     annotation_columns=tuple(str(c) for c in text))
    return adata, info
