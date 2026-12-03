"""Tests for "What's in the file?" through a whole run (`AnalysisRun`): which values are loaded,
confirming another choice, and what that clears. Part 2 of the normalized-input plan (2026-11-25).

Files are made here from the demo's raw counts with Scanpy, so the right answer is known.
"""

from __future__ import annotations

import warnings

import anndata as ad
import numpy as np
import pytest
import scanpy as sc

from scrna_analysis import input_values as iv
from scrna_analysis.load_data import SampleFile, load_dataset
from scrna_analysis.pipeline import AnalysisRun, PipelineError


@pytest.fixture(scope="module")
def counts(raw_data_path) -> ad.AnnData:
    """A small piece of the demo: raw counts."""
    adata, _ = load_dataset(raw_data_path)
    adata = adata[:400].copy()
    sc.pp.filter_genes(adata, min_cells=1)
    return adata


def _normalized_with_counts(counts: ad.AnnData) -> ad.AnnData:
    """Log-normalized main matrix, raw counts kept in a layer (a common way files are shared)."""
    x = counts.copy()
    x.layers["counts"] = x.X.copy()
    sc.pp.normalize_total(x, target_sum=1e4)
    sc.pp.log1p(x)
    return x


def _write(adata: ad.AnnData, path) -> str:
    adata.write_h5ad(path)
    return str(path)


def test_raw_counts_file_loads_as_before(raw_data_path):
    run = AnalysisRun(raw_data_path)
    run.load()
    assert run.values_choice == {"values": iv.RAW, "where": iv.MAIN, "kind": iv.RAW_COUNTS, "logged": None}
    assert run.stage_result("load").summary["values"]["used"] == iv.MAIN


def test_counts_layer_is_suggested_and_loaded(counts, tmp_path):
    run = AnalysisRun(_write(_normalized_with_counts(counts), tmp_path / "n.h5ad"), require_metadata=True)
    run.load()
    assert run.values_choice["where"] == "layer:counts"
    assert (run.result("load").X != counts.X).nnz == 0  # the raw counts, not the normalized values
    with pytest.raises(PipelineError, match="Confirm"):
        run.compute_qc_metrics()


def test_confirming_another_matrix_reloads_and_clears(counts, tmp_path):
    run = AnalysisRun(_write(_normalized_with_counts(counts), tmp_path / "n.h5ad"), require_metadata=True)
    run.load()
    run.confirm_metadata("human", "blood", values=iv.RAW)  # the suggestion: nothing reloaded
    assert [h["stage"] for h in run.history] == ["load", "metadata"]
    run.compute_qc_metrics()

    run.confirm_metadata("human", "blood", values=iv.NORM, where=iv.MAIN)
    # Re-loaded (clearing Quality Control), then Quality Control's two steps ran by themselves as skipped (Part 4).
    assert [h["stage"] for h in run.history][-4:] == ["load", "metadata", "qc_metrics", "filter"]
    assert run.history[-3]["cleared_later_stages"] == ["qc_metrics"]
    assert run.stage_result("qc_metrics").summary["skipped"] == "normalized"
    assert run.stage_result("filter").summary["skipped"] == "normalized"
    assert iv.classify(run.result("load").X)[0] == iv.LOG_NORMALIZED
    assert run.record()["input"]["metadata"]["values"] == {
        "values": iv.NORM, "where": iv.MAIN, "kind": iv.LOG_NORMALIZED, "logged": True}


def test_wrong_answer_changes_nothing(counts, tmp_path):
    run = AnalysisRun(_write(_normalized_with_counts(counts), tmp_path / "n.h5ad"), require_metadata=True)
    run.load()
    with pytest.raises(PipelineError, match="not raw counts"):
        run.confirm_metadata("human", "blood", values=iv.RAW, where=iv.MAIN)
    assert not run.metadata_confirmed and len(run.history) == 1


def test_log_counts_are_restored_from_the_processed_file(processed_path, raw_data_path):
    """Scanpy's processed PBMC3k: scaled main matrix; its raw part (log of the counts) is suggested,
    loaded as raw counts, and Quality Control runs on them."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        run = AnalysisRun(processed_path, require_metadata=True)
        run.load()
    assert run.values_choice == {"values": iv.RAW, "where": iv.RAW_PART, "kind": iv.LOG_COUNTS, "logged": None}
    loaded = run.result("load")
    raw, _ = load_dataset(raw_data_path)
    assert (loaded.X != raw[loaded.obs_names, loaded.var_names].X).nnz == 0
    run.confirm_metadata("human", "blood", values=iv.RAW)
    run.compute_qc_metrics()  # mitochondrial genes are found: the raw part has all genes
    assert run.stage_result("qc_metrics").summary["n_mito_genes"] > 0


def test_dataset_supplied_answer_is_checked_against_the_file(counts, tmp_path):
    path = _write(_normalized_with_counts(counts), tmp_path / "n.h5ad")
    run = AnalysisRun(path, metadata={"species": "human", "tissue": "blood",
                                      "values": {"values": iv.RAW, "where": iv.MAIN}})
    with pytest.raises(PipelineError, match="doesn't fit the file"):
        run.load()
    run = AnalysisRun(path, metadata={"species": "human", "tissue": "blood",
                                      "values": {"values": iv.RAW, "where": "layer:counts"}})
    run.load()
    assert run.values_choice["kind"] == iv.RAW_COUNTS and run.metadata_confirmed


def test_samples_take_the_same_matrix_from_every_file(counts, tmp_path):
    half = counts.n_obs // 2
    paths = [_write(_normalized_with_counts(counts[:half].copy()), tmp_path / "a.h5ad"),
             _write(_normalized_with_counts(counts[half:].copy()), tmp_path / "b.h5ad")]
    run = AnalysisRun(None, sample_files=[SampleFile(paths[0], "A"), SampleFile(paths[1], "B")])
    run.load()
    assert run.values_choice["where"] == "layer:counts"
    loaded = run.result("load")
    assert iv.classify(loaded.X)[0] == iv.RAW_COUNTS
    assert run.stage_result("load").summary["values"]["kind_by_sample"] == {"A": iv.RAW_COUNTS, "B": iv.RAW_COUNTS}
