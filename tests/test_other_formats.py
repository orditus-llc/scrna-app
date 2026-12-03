"""Loom, MuData and AnnData Zarr stores (input formats step C, 2026-11-30). Every file is written here
from the demo's own counts, following each format's published layout, so the answer is known: loading
must give back exactly the same cells, genes and values."""

from __future__ import annotations

import zipfile
from pathlib import Path

import anndata as ad
import anndata.io as aio
import h5py
import numpy as np
import pytest
from scipy import sparse

from scrna_analysis import input_values as iv
from scrna_analysis.load_data import InputValidationError, load_dataset


@pytest.fixture(scope="module")
def demo(raw_data_path) -> ad.AnnData:
    adata, _ = load_dataset(raw_data_path)
    adata = adata[:200].copy()
    return adata[:, np.asarray((adata.X > 0).sum(axis=0)).ravel() > 0].copy()


def _same(loaded, demo):
    assert list(loaded.obs_names) == list(demo.obs_names)
    assert list(loaded.var_names) == list(demo.var_names)
    assert (sparse.csr_matrix(loaded.X) != demo.X).nnz == 0


def write_loom(path: Path, adata: ad.AnnData, layers: dict | None = None, gene_key="Gene", cell_key="CellID"):
    """The Loom layout: /matrix genes × cells, names as row/column attributes, /layers."""
    with h5py.File(path, "w") as f:
        f.create_dataset("matrix", data=adata.X.T.toarray(), chunks=(64, 64))
        f.create_dataset(f"row_attrs/{gene_key}", data=np.array(adata.var_names, dtype="S"))
        f.create_dataset("row_attrs/Accession", data=np.array(adata.var["gene_ids"], dtype="S"))
        f.create_dataset(f"col_attrs/{cell_key}", data=np.array(adata.obs_names, dtype="S"))
        for name, values in (layers or {}).items():
            f.create_dataset(f"layers/{name}", data=values.T, chunks=(64, 64))
    return path


def test_loom(demo, tmp_path):
    loaded, summary = load_dataset(write_loom(tmp_path / "demo.loom", demo))
    _same(loaded, demo)
    assert list(loaded.var["gene_ids"]) == list(demo.var["gene_ids"])
    assert summary.file_format == "Loom (.loom)" and summary.values.source("X").kind == iv.RAW_COUNTS


def test_loom_layers_and_velocyto_note(demo, tmp_path):
    x = demo.X.toarray()
    unspliced = (x > 2).astype(np.float32)
    path = write_loom(tmp_path / "velo.loom", demo, {"spliced": x, "unspliced": unspliced}, gene_key="gene_names",
                      cell_key="obs_names")
    loaded, summary = load_dataset(path)
    _same(loaded, demo)
    assert set(loaded.layers) == {"spliced", "unspliced"}
    np.testing.assert_array_equal(loaded.layers["unspliced"].toarray(), unspliced)
    assert {s.where for s in summary.values.sources} == {"X", "layer:spliced", "layer:unspliced"}
    assert "velocyto" in " ".join(summary.notes) and summary.file_format == "Loom (.loom) · 2 layers"


def test_loom_without_names_and_not_loom(tmp_path):
    path = tmp_path / "nameless.loom"
    with h5py.File(path, "w") as f:
        f.create_dataset("matrix", data=np.ones((3, 2)))
    with pytest.raises(InputValidationError, match="has no gene names"):
        load_dataset(path)
    other = tmp_path / "other.loom"
    with h5py.File(other, "w") as f:
        f.create_dataset("something", data=[1])
    with pytest.raises(InputValidationError, match="isn't a Loom file"):
        load_dataset(other)


def write_h5mu(path: Path, parts: dict[str, ad.AnnData]) -> Path:
    """MuData's layout: each part is an AnnData stored under /mod/<name>."""
    with h5py.File(path, "w") as f:
        f.attrs["encoding-type"] = "MuData"
        for name, part in parts.items():
            aio.write_elem(f, f"mod/{name}", part)
    return path


def test_h5mu_reads_the_rna_part(demo, tmp_path):
    proteins = ad.AnnData(sparse.csr_matrix(np.ones((demo.n_obs, 3), dtype=np.float32)), obs=demo.obs.copy())
    proteins.var_names = ["CD3", "CD4", "CD8"]
    loaded, summary = load_dataset(write_h5mu(tmp_path / "multi.h5mu", {"rna": demo, "prot": proteins}))
    _same(loaded, demo)
    assert summary.file_format == "MuData (.h5mu) · gene expression part 'rna'"
    assert "left out: prot" in summary.notes[0]


def test_h5mu_without_a_clear_rna_part(demo, tmp_path):
    path = write_h5mu(tmp_path / "unclear.h5mu", {"a": demo, "b": demo})
    with pytest.raises(InputValidationError, match="none is clearly gene expression"):
        load_dataset(path)
    only = write_h5mu(tmp_path / "single.h5mu", {"measurements": demo})
    _same(load_dataset(only)[0], demo)  # a single part is taken


def test_zarr_store_in_a_zip(demo, tmp_path):
    store = tmp_path / "upload" / "demo.zarr"
    demo.write_zarr(store)
    path = tmp_path / "demo_zarr.zip"
    with zipfile.ZipFile(path, "w") as z:
        for p in sorted(store.rglob("*")):
            if p.is_file():
                z.write(p, p.relative_to(store.parent))
    loaded, summary = load_dataset(path)
    _same(loaded, demo)
    assert summary.file_format == "Archive (.zip) · AnnData Zarr store, in demo.zarr"
