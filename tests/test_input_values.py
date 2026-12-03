"""Tests for `scrna_analysis.input_values`: recognizing what kind of values a file holds.

- Known answers: small hand-made matrices of each kind (dense and sparse).
- The demo made into each kind here, in the test, with Scanpy's own functions.
- A real processed file (Scanpy's processed PBMC3k): its scaled main matrix is recognized and
  refused, and undoing the log in its raw part gives back exactly the raw PBMC3k counts.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pytest
import scanpy as sc
from scipy import sparse

from scrna_analysis import input_values as iv
from scrna_analysis.load_data import load_dataset


def _counts(n_cells=40, n_genes=30, seed=0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    counts = rng.poisson(rng.uniform(0.2, 5, size=n_genes), size=(n_cells, n_genes)).astype(np.float32)
    counts[:, 0] += 1  # every cell has something
    return counts


def _normalized(counts, target=1e4) -> np.ndarray:
    return (counts / counts.sum(axis=1, keepdims=True) * target).astype(np.float32)


KNOWN = {
    "raw counts": (lambda c: c, iv.RAW_COUNTS),
    "log of counts": (lambda c: np.log1p(c), iv.LOG_COUNTS),
    "normalized": (lambda c: _normalized(c), iv.NORMALIZED),
    "log-normalized": (lambda c: np.log1p(_normalized(c)), iv.LOG_NORMALIZED),
    "log-normalized, genes removed afterwards": (lambda c: np.log1p(_normalized(c))[:, :20], iv.UNCLEAR),
    "scaled": (lambda c: (c - c.mean(axis=0)) / (c.std(axis=0) + 1), iv.SCALED),
}


@pytest.mark.parametrize("name", KNOWN)
@pytest.mark.parametrize("as_sparse", [False, True])
def test_known_kinds(name, as_sparse):
    make, expected = KNOWN[name]
    matrix = make(_counts()).astype(np.float32)
    if as_sparse:
        matrix = sparse.csr_matrix(matrix)
    kind, target = iv.classify(matrix)
    assert kind == expected
    if expected in (iv.NORMALIZED, iv.LOG_NORMALIZED):
        assert target == pytest.approx(1e4, rel=1e-3)
    else:
        assert target is None


def test_large_counts_survive_the_log():
    """Big counts stored as log values in 32-bit floats still come back as whole numbers."""
    counts = _counts() * 5000
    assert iv.classify(np.log1p(counts).astype(np.float32))[0] == iv.LOG_COUNTS


def test_normalized_to_another_total():
    kind, target = iv.classify(np.log1p(_normalized(_counts(), target=1e6)))
    assert kind == iv.LOG_NORMALIZED and target == pytest.approx(1e6, rel=1e-3)


# --- The demo, made into each kind with Scanpy --------------------------------------------

@pytest.fixture(scope="module")
def demo(raw_data_path):
    adata, _ = load_dataset(raw_data_path)
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)
    return adata


def test_demo_raw_counts(demo):
    assert iv.classify(demo.X)[0] == iv.RAW_COUNTS


@pytest.mark.parametrize("target_sum", [1e4, None])
def test_demo_log_normalized(demo, target_sum):
    x = demo.copy()
    sc.pp.normalize_total(x, target_sum=target_sum)
    totals = np.asarray(x.X.sum(axis=1)).ravel()
    sc.pp.log1p(x)
    kind, target = iv.classify(x.X)
    assert kind == iv.LOG_NORMALIZED
    assert target == pytest.approx(float(np.median(totals)), rel=1e-3)


def test_demo_normalized_not_logged(demo):
    x = demo.copy()
    sc.pp.normalize_total(x, target_sum=1e4)
    assert iv.classify(x.X) == (iv.NORMALIZED, pytest.approx(1e4, rel=1e-3))


def test_demo_after_the_full_preprocessing(scaled_pbmc3k):
    """The app's own preprocessed object: main matrix scaled, counts layer (same genes), raw part
    log-normalized for all genes. The raw counts cover only the highly variable genes, so the
    all-gene values are suggested (analyst's choice 2026-11-25), with a note saying why."""
    found = iv.find_values(scaled_pbmc3k)
    kinds = {s.where: s.kind for s in found.sources}
    assert kinds == {iv.MAIN: iv.SCALED, "layer:counts": iv.RAW_COUNTS, iv.RAW_PART: iv.LOG_NORMALIZED}
    assert found.suggested == iv.RAW_PART
    n_hvg, n_all = scaled_pbmc3k.n_vars, scaled_pbmc3k.raw.n_vars
    assert any(f"only {n_hvg:,} genes" in n and f"all {n_all:,} genes" in n for n in found.notes)


def test_find_values_prefers_raw_counts_with_the_most_genes(demo):
    x = demo.copy()
    x.raw = x.copy()  # all genes, raw counts (a copy: `x.raw = x` shares memory with X)
    sc.pp.normalize_total(x)
    sc.pp.log1p(x)
    x = x[:, :500].copy()
    x.layers["counts"] = x.raw[:, x.var_names].X.copy()  # raw counts, fewer genes
    found = iv.find_values(x)
    assert found.source("layer:counts").kind == iv.RAW_COUNTS
    assert found.source(iv.RAW_PART).kind == iv.RAW_COUNTS
    assert found.suggested == iv.RAW_PART


def test_main_matrix_suggested_when_it_holds_raw_counts(demo):
    found = iv.find_values(demo)
    assert found.suggested == iv.MAIN and found.notes == ()


def test_only_scaled_values_nothing_suggested():
    found = iv.find_values(ad.AnnData(KNOWN["scaled"][0](_counts())))
    assert found.suggested is None
    assert "scaled" in found.notes[0]


# --- values_from ----------------------------------------------------------------------------

def test_values_from_restores_log_counts_and_leaves_the_input_alone():
    counts = _counts()
    adata = ad.AnnData(np.log1p(counts).astype(np.float32))
    adata.uns["log1p"] = {"base": None}
    before = adata.X.copy()
    out = iv.values_from(adata, iv.MAIN)
    np.testing.assert_array_equal(out.X, counts)
    assert "log1p" not in out.uns
    np.testing.assert_array_equal(adata.X, before)
    assert "log1p" in adata.uns


def test_values_from_layer_and_refusals():
    counts = _counts()
    adata = ad.AnnData(KNOWN["scaled"][0](counts).astype(np.float32))
    adata.layers["counts"] = counts
    np.testing.assert_array_equal(iv.values_from(adata, "layer:counts").X, counts)
    with pytest.raises(iv.ValuesError, match="negative"):
        iv.values_from(adata, iv.MAIN)
    with pytest.raises(iv.ValuesError, match="no \"raw\" part"):
        iv.values_from(adata, iv.RAW_PART)
    with pytest.raises(iv.ValuesError, match="no matrix"):
        iv.values_from(adata, "layer:spliced")


# --- A real processed file -----------------------------------------------------------------

@pytest.fixture(scope="module")
def processed(processed_path):
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FutureWarning)
        return ad.read_h5ad(processed_path)


def test_processed_file_is_recognized(processed):
    found = iv.find_values(processed)
    assert found.source(iv.MAIN).kind == iv.SCALED
    assert found.source(iv.RAW_PART).kind == iv.LOG_COUNTS
    assert found.suggested == iv.RAW_PART


def test_processed_file_raw_part_gives_back_the_raw_counts(processed, raw_data_path):
    """Answer key: undoing the log gives exactly the counts in the raw PBMC3k file."""
    restored = iv.values_from(processed, iv.RAW_PART)
    raw, _ = load_dataset(raw_data_path)
    raw = raw[restored.obs_names, restored.var_names]
    assert restored.shape == raw.shape
    assert (restored.X != raw.X).nnz == 0


# --- The user's answer (check_choice) -------------------------------------------------------

def _file(**layers) -> iv.FileValues:
    counts = _counts()
    adata = ad.AnnData(np.log1p(_normalized(counts)).astype(np.float32))
    for name, make in layers.items():
        adata.layers[name] = make(counts).astype(np.float32)
    return iv.find_values(adata)


def test_choice_raw_counts_from_a_layer():
    found = _file(counts=lambda c: c)
    choice = iv.check_choice(found, iv.RAW, "layer:counts")
    assert choice == {"values": iv.RAW, "where": "layer:counts", "kind": iv.RAW_COUNTS, "logged": None, "warning": None}
    assert iv.default_choice(found)["where"] == "layer:counts"


def test_choice_normalized_takes_the_log_state_from_the_numbers():
    choice = iv.check_choice(_file(), iv.NORM, iv.MAIN, logged=False)  # the numbers say logged
    assert choice["kind"] == iv.LOG_NORMALIZED and choice["logged"] is True


def test_choice_refusals_and_warning():
    found = _file(counts=lambda c: c, scaled=KNOWN["scaled"][0])
    with pytest.raises(iv.ValuesError, match="not raw counts"):
        iv.check_choice(found, iv.RAW, iv.MAIN)
    with pytest.raises(iv.ValuesError, match="scaled"):
        iv.check_choice(found, iv.NORM, "layer:scaled")
    with pytest.raises(iv.ValuesError, match="raw counts or normalized"):
        iv.check_choice(found, "counts", iv.MAIN)
    choice = iv.check_choice(found, iv.NORM, "layer:counts", logged=True)  # whole numbers: not logged
    assert choice["logged"] is False and "looks like raw counts" in choice["warning"]


def test_unclear_values_need_the_users_answer():
    counts = _counts()
    found = iv.find_values(ad.AnnData(KNOWN["log-normalized, genes removed afterwards"][0](counts)))
    assert found.suggested == iv.MAIN and iv.default_choice(found) is None
    assert iv.check_choice(found, iv.NORM, logged=True)["logged"] is True
