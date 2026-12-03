"""Seurat and SingleCellExperiment objects saved from R (input formats step D, 2026-11-30).

The R files in tests/fixtures/r_objects/ were made by scripts/make_r_test_files.R from 80 demo cells ×
300 genes (tests/fixtures/r_objects/source/). The answer key is that same piece of the demo, read here in
Python: every file must give back exactly its cells, genes and values. (Seurat renames genes with "_"
to "-", so for Seurat files the expected names are renamed the same way.)
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import io as sio
from scipy import sparse

from scrna_analysis import input_values as iv
from scrna_analysis.load_data import InputValidationError, load_dataset

FILES = Path(__file__).parent / "fixtures" / "r_objects"


@pytest.fixture(scope="module")
def source():
    counts = sparse.csr_matrix(sio.mmread(FILES / "source" / "counts.mtx")).T.tocsr()  # cells × genes
    genes = (FILES / "source" / "genes.txt").read_text().split()
    cells = (FILES / "source" / "cells.txt").read_text().split()
    return counts, genes, cells


def _lognorm(counts):
    totals = np.asarray(counts.sum(axis=1)).ravel()
    out = sparse.diags(1e4 / totals) @ counts
    out.data = np.log1p(out.data)
    return out


def _seurat_genes(genes):
    return [g.replace("_", "-") for g in genes]


def test_seurat_v5(source):
    counts, genes, cells = source
    adata, summary = load_dataset(FILES / "seurat_v5.rds")
    assert list(adata.obs_names) == cells and list(adata.var_names) == _seurat_genes(genes)
    assert (adata.X != counts).nnz == 0
    np.testing.assert_allclose(adata.layers["data"].toarray(), _lognorm(counts).toarray(), rtol=1e-5)
    assert list(adata.obs["group"]) == ["a", "b"] * 40 and "nCount_RNA" in adata.obs
    assert summary.file_format == "R object (.rds) · Seurat object, assay RNA (Seurat v5)"
    assert summary.values.suggested == "X" and summary.values.source("layer:data").kind == iv.LOG_NORMALIZED


def test_seurat_v5_split_layers_are_joined(source):
    counts, genes, cells = source
    adata, summary = load_dataset(FILES / "seurat_v5_split.rds")
    assert sorted(adata.obs_names) == sorted(cells)
    back = adata[cells, _seurat_genes(genes)]
    assert (back.X != counts).nnz == 0
    assert any("joined back" in n for n in summary.notes)


def test_seurat_with_only_normalized_values(source):
    counts, genes, cells = source
    adata, summary = load_dataset(FILES / "seurat_v5_data_only.rds")
    np.testing.assert_allclose(adata.X.toarray(), _lognorm(counts).toarray(), rtol=1e-5)
    assert summary.values.source("X").kind == iv.LOG_NORMALIZED  # offered as normalized values


def test_seurat_v3(source):
    counts, genes, cells = source
    adata, summary = load_dataset(FILES / "seurat_v3.rds")
    assert list(adata.obs_names) == cells and list(adata.var_names) == _seurat_genes(genes)
    assert (adata.X != counts).nnz == 0 and "data" in adata.layers
    assert "Seurat v3/v4" in summary.file_format


@pytest.mark.parametrize("name", ["sce.rds", "sce_dense.rds"])
def test_single_cell_experiment(source, name):
    counts, genes, cells = source
    adata, summary = load_dataset(FILES / name)
    assert list(adata.obs_names) == cells and list(adata.var_names) == genes  # SCE keeps the names
    assert (sparse.csr_matrix(adata.X) != counts).nnz == 0
    if name == "sce.rds":
        assert list(adata.obs["group"]) == ["a", "b"] * 40 and "logcounts" in adata.layers
        assert summary.file_format == "R object (.rds) · SingleCellExperiment, assays counts, logcounts"


def test_rdata_with_one_object(source):
    counts, _, cells = source
    adata, summary = load_dataset(FILES / "one_object.RData")
    assert list(adata.obs_names) == cells and (adata.X != counts).nnz == 0
    assert summary.file_format.startswith("R data (.RData) · Seurat object") and "object 's5'" in summary.file_format


@pytest.mark.parametrize("name,message", [
    ("two_objects.RData", "holds 2 single-cell objects"),
    ("not_single_cell.rds", "holds data.frame, not a Seurat"),
])
def test_r_refusals(name, message):
    with pytest.raises(InputValidationError, match=message):
        load_dataset(FILES / name)


def test_damaged_r_file(tmp_path):
    path = tmp_path / "broken.rds"
    path.write_bytes(b"not an R file")
    with pytest.raises(InputValidationError, match="couldn't be read as an R file"):
        load_dataset(path)
