"""Read Loom (.loom) and MuData (.h5mu) files; AnnData Zarr stores come in archives (see `archives`).

- Loom (an HDF5 file; layout at linnarssonlab.org/loompy/format): `/matrix` is genes × cells, gene and
  cell names are row and column attributes, and `/layers` holds more matrices of the same shape
  (velocyto writes spliced / unspliced / ambiguous counts there). Read with h5py, a column block at a
  time, so no extra package is needed. Layers are kept, so "What's in the file?" lists them.
- MuData (an HDF5 file holding one AnnData per measurement, e.g. RNA and proteins): only the gene
  expression part is read; the others are named in a note.

Generic: no dataset-specific names or sizes.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import anndata as ad
import anndata.io as aio
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

LOOM_GENE_KEYS = ("Gene", "gene_names", "var_names", "gene", "genes", "Accession")
LOOM_CELL_KEYS = ("CellID", "obs_names", "cell_names", "cell", "cells", "barcodes")
LOOM_BLOCK = 5000  # cells read at a time
RNA_NAMES = ("rna", "gex", "gene expression", "genes")


class FormatError(ValueError):
    """The file can't be read. The message says why."""


@dataclass(frozen=True)
class ReadInfo:
    """What was read and what was left out, in words (shown with the loaded data)."""

    detail: str  # shown after the format, e.g. "RNA part 'rna'"
    notes: tuple[str, ...] = field(default_factory=tuple)


def _text(values) -> np.ndarray:
    values = np.asarray(values)
    return np.array([v.decode() if isinstance(v, bytes) else str(v) for v in values.ravel()]) if values.dtype.kind in "SOU" else values


def _loom_matrix(dataset, n_genes: int, n_cells: int) -> sparse.csr_matrix:
    """A genes × cells Loom matrix as cells × genes, read a block of cells at a time."""
    blocks = [sparse.csr_matrix(np.asarray(dataset[:, start:start + LOOM_BLOCK], dtype=np.float32).T)
              for start in range(0, n_cells, LOOM_BLOCK)]
    return sparse.vstack(blocks).tocsr() if blocks else sparse.csr_matrix((0, n_genes), dtype=np.float32)


def read_loom(path, file_name: str) -> tuple[ad.AnnData, ReadInfo]:
    """Read a Loom file as cells × genes (layers kept). Raises `FormatError`."""
    try:
        with h5py.File(path, "r") as f:
            if "matrix" not in f:
                raise FormatError(f"'{file_name}' has no /matrix, so it isn't a Loom file.")
            n_genes, n_cells = f["matrix"].shape
            rows, cols = f.get("row_attrs", {}), f.get("col_attrs", {})
            gene_key = next((k for k in LOOM_GENE_KEYS if k in rows), None)
            cell_key = next((k for k in LOOM_CELL_KEYS if k in cols), None)
            if gene_key is None or cell_key is None:
                missing = "gene names" if gene_key is None else "cell names"
                raise FormatError(f"'{file_name}' has no {missing} (looked for row attributes "
                                  f"{', '.join(LOOM_GENE_KEYS)} and column attributes {', '.join(LOOM_CELL_KEYS)}).")
            var = pd.DataFrame({k: _text(rows[k][()]) for k in rows if rows[k].shape == (n_genes,) and k != gene_key},
                               index=pd.Index(_text(rows[gene_key][()])))
            if gene_key != "Accession" and "Accession" in var:
                var = var.rename(columns={"Accession": "gene_ids"})
            obs = pd.DataFrame({k: _text(cols[k][()]) for k in cols if cols[k].shape == (n_cells,) and k != cell_key},
                               index=pd.Index(_text(cols[cell_key][()])))
            adata = ad.AnnData(X=_loom_matrix(f["matrix"], n_genes, n_cells), obs=obs, var=var)
            for name, layer in (f["layers"].items() if "layers" in f else []):
                if layer.shape == (n_genes, n_cells):
                    adata.layers[name] = _loom_matrix(layer, n_genes, n_cells)
    except FormatError:
        raise
    except (OSError, KeyError, ValueError) as error:
        raise FormatError(f"'{file_name}' couldn't be read as a Loom file: {error}") from error
    notes = []
    if {"spliced", "unspliced"} <= set(adata.layers):
        notes.append("This looks like a velocyto file: its main matrix usually holds spliced counts only, while a "
                     "cell's total is spliced + unspliced (+ ambiguous). The layers are listed under What's in the file.")
    return adata, ReadInfo(detail=f"{len(adata.layers)} layers" if len(adata.layers) else "", notes=tuple(notes))


def read_h5mu(path, file_name: str) -> tuple[ad.AnnData, ReadInfo]:
    """Read the gene expression part of a MuData file. Raises `FormatError`."""
    try:
        with h5py.File(path, "r") as f:
            if "mod" not in f or not len(f["mod"]):
                raise FormatError(f"'{file_name}' has no parts (/mod), so it isn't a MuData file.")
            parts = list(f["mod"].keys())
            exact = [p for p in parts if p.lower() in RNA_NAMES]
            loose = [p for p in parts if any(n in p.lower() for n in ("rna", "gex"))]
            chosen = exact[:1] or (loose if len(loose) == 1 else []) or (parts if len(parts) == 1 else [])
            if not chosen:
                raise FormatError(f"'{file_name}' has {len(parts)} parts ({', '.join(parts)}) and none is clearly gene "
                                  "expression (named rna or gex). Save the gene expression part as an .h5ad file.")
            adata = aio.read_elem(f["mod"][chosen[0]])
    except FormatError:
        raise
    except (OSError, KeyError, ValueError, TypeError) as error:
        raise FormatError(f"'{file_name}' couldn't be read as a MuData file: {error}") from error
    others = [p for p in parts if p != chosen[0]]
    notes = ([f"Only the gene expression part ('{chosen[0]}') was read; left out: {', '.join(others)}."] if others else [])
    return adata, ReadInfo(detail=f"gene expression part '{chosen[0]}'", notes=tuple(notes))
