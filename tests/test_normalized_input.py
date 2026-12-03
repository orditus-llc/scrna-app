"""Analyzing already-normalized values (Part 3 of the normalized-input plan, 2026-11-25).

The key check: the demo analyzed from raw counts, and the same cells given to the app as the
log-normalized values that the raw run itself made, must give identical highly variable genes, PCA,
clusters and marker genes. The normalized file is made here in the test from the raw run's own
results, so the answer is known without retyping any number.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
from sklearn.metrics import adjusted_rand_score

from scrna_analysis import celltypist_models as ct
from scrna_analysis import conditions as cond
from scrna_analysis import input_values as iv
from scrna_analysis import preprocessing
from scrna_analysis.export import analyzed_anndata
from scrna_analysis.params import DEFAULT_PARAMS, ConditionParams, RegressOutParams
from scrna_analysis.pipeline import AnalysisRun, PipelineError
from tests.test_conditions import synthetic

STAGES = ("preprocess", "reduce_dimensions", "cluster", "find_markers")


@pytest.fixture(scope="module")
def raw_run(raw_data_path):
    run = AnalysisRun(raw_data_path, DEFAULT_PARAMS)
    for stage in ("load", "compute_qc_metrics", "apply_filter", *STAGES):
        getattr(run, stage)()
    return run


def _normalized_file(raw_run, path, logged=True):
    """The raw run's filtered cells as the log-normalized values its own Preprocessing made
    (or, `logged=False`, the normalized values before the log)."""
    filtered = raw_run.result("filter")
    x = filtered.copy()
    sc.pp.normalize_total(x, target_sum=raw_run.params.normalize.target_sum)
    if logged:
        expected, _ = preprocessing.normalize_and_log(filtered, raw_run.params.normalize)
        np.testing.assert_array_equal(np.log1p(x.X.toarray()), expected.X.toarray())  # same values as the raw run
        x = expected
    out = ad.AnnData(X=x.X.copy(), obs=pd.DataFrame(index=filtered.obs_names), var=pd.DataFrame(index=filtered.var_names))
    out.write_h5ad(path)
    return path


@pytest.fixture(scope="module")
def normalized_run(raw_run, tmp_path_factory):
    path = _normalized_file(raw_run, tmp_path_factory.mktemp("norm") / "lognorm.h5ad")
    run = AnalysisRun(path, DEFAULT_PARAMS)
    run.load()
    assert run.values_choice == {"values": iv.NORM, "where": iv.MAIN, "kind": iv.LOG_NORMALIZED, "logged": True}
    for stage in STAGES:  # Preprocessing runs Quality Control's two (skipped) steps first
        getattr(run, stage)()
    return run


def test_quality_control_counts_genes_and_removes_nothing(raw_run, normalized_run):
    qc_summary = normalized_run.stage_result("qc_metrics").summary
    filt = normalized_run.stage_result("filter").summary
    assert qc_summary["skipped"] == "normalized" and filt["skipped"] == "normalized"
    assert filt["n_cells_kept"] == filt["n_cells_before"] and filt["n_genes_kept"] == filt["n_genes_before"]
    genes = normalized_run.result("qc_metrics").obs["n_genes_by_counts"]
    # Genes per cell stays exact: the same as Quality Control on the raw counts (counted after filtering genes).
    raw_filtered = raw_run.result("filter")
    np.testing.assert_array_equal(genes.to_numpy(), np.asarray((raw_filtered.X != 0).sum(axis=1)).ravel())


def test_same_results_as_from_raw_counts(raw_run, normalized_run):
    raw, norm = raw_run.result("markers"), normalized_run.result("markers")
    assert list(raw.var_names[raw.var["highly_variable"]]) == list(norm.var_names[norm.var["highly_variable"]])
    np.testing.assert_array_equal(raw.obsm["X_pca"], norm.obsm["X_pca"])
    assert adjusted_rand_score(raw.obs["leiden"], norm.obs["leiden"]) == 1.0
    assert list(raw.obs["leiden"]) == list(norm.obs["leiden"])
    for group in raw.obs["leiden"].cat.categories:
        assert (sc.get.rank_genes_groups_df(raw, group)["names"][:25].tolist()
                == sc.get.rank_genes_groups_df(norm, group)["names"][:25].tolist())
    s = normalized_run.stage_result("preprocess").summary
    assert s["already_normalized"] and not s["log_applied"] and s["median_counts_before"] is None
    assert s["target_sum"] == pytest.approx(raw_run.stage_result("preprocess").summary["target_sum"], rel=1e-3)


def test_values_not_yet_logged_get_the_log(raw_run, tmp_path):
    run = AnalysisRun(_normalized_file(raw_run, tmp_path / "norm.h5ad", logged=False), DEFAULT_PARAMS)
    run.load()
    assert run.values_choice["kind"] == iv.NORMALIZED and run.values_choice["logged"] is False
    run.preprocess()
    assert run.stage_result("preprocess").summary["log_applied"]
    raw = raw_run.result("preprocess")
    assert list(raw.var_names) == list(run.result("preprocess").var_names)  # same highly variable genes
    np.testing.assert_allclose(run.result("preprocess").raw.X.toarray(), raw.raw.X.toarray(), rtol=1e-5, atol=1e-6)


def test_regression_is_refused(normalized_run):
    with pytest.raises(PipelineError, match="Switch it off"):
        normalized_run.preprocess(regress_out=RegressOutParams(enabled=True))
    assert normalized_run.status()["preprocess"] == "done"  # nothing changed


def test_export_has_no_counts_layer(normalized_run):
    out = analyzed_anndata(normalized_run)
    assert "counts" not in out.layers
    np.testing.assert_array_equal(out.X.toarray(), normalized_run.result("filter")[out.obs_names].X.toarray())


@pytest.mark.parametrize("target", [1e4, None])  # None = the median, as the app normalizes
def test_celltypist_gets_the_same_input_as_from_raw_counts(raw_run, target):
    counts = raw_run.result("filter")
    expected = ct.normalized_for_celltypist(counts)
    x = counts.copy()
    sc.pp.normalize_total(x, target_sum=target)
    total = float(np.median(np.asarray(x.X.sum(axis=1)).ravel()))
    sc.pp.log1p(x)
    prepared, note = ct.prepared_from_normalized(x, logged=True, target_total=total)
    assert note is None
    np.testing.assert_allclose(prepared.X.toarray(), expected.X.toarray(), rtol=1e-4, atol=1e-5)


def test_celltypist_answers_match_raw_counts(raw_run, normalized_run):
    if not (ct.MODEL_DIR / "Immune_All_Low.pkl").is_file():
        pytest.fail("Missing Immune_All_Low.pkl. Run scripts/download_celltypist_models.py.")
    clusters = raw_run.result("cluster").obs["leiden"]
    _, from_raw = ct.predict(raw_run.result("filter")[clusters.index], clusters, "Immune_All_Low.pkl")
    _, from_norm = ct.predict(normalized_run.result("filter")[clusters.index], clusters, "Immune_All_Low.pkl",
                              normalized=normalized_run._normalized_info())
    assert list(from_raw.clusters["label"]) == list(from_norm.clusters["label"])
    assert from_norm.notes == from_raw.notes


def test_celltypist_notes_when_the_total_is_unknown(raw_run):
    x = raw_run.result("filter")[:50].copy()
    sc.pp.log1p(x)
    _, note = ct.prepared_from_normalized(x, logged=True, target_total=None)
    assert "used as they are" in note


def test_compare_conditions_tests_shares_only():
    a = synthetic()
    params = ConditionParams(group_by="group", reference="ctrl", test="treated", paired_by="donor")
    full = cond.compare_conditions(a, a.obs, "sample", "condition", params)
    shares = cond.compare_conditions(a, a.obs, "sample", "condition", params, raw_counts=False)
    pd.testing.assert_frame_equal(full.composition, shares.composition)
    assert {t.status for t in shares.expression.values()} == {cond.NEEDS_RAW_COUNTS}
    assert all(t.reason == cond.NEEDS_RAW_COUNTS_TEXT for t in shares.expression.values())


# --- Part 5: the record says what was analyzed ------------------------------------------------------

def _app_modules():
    import sys
    from tests.conftest import PROJECT_ROOT
    if str(PROJECT_ROOT / "app") not in sys.path:
        sys.path.insert(0, str(PROJECT_ROOT / "app"))
    import payloads
    import report
    return payloads, report


def test_methods_report_and_settings_say_normalized_values(normalized_run):
    payloads, report = _app_modules()
    methods = report.methods_text(normalized_run)
    assert "The input was already-normalized values supplied by the analyst, log-transformed" in methods
    assert "filtering and normalization were therefore not performed" in methods
    assert "already log-transformed, were used as they were" in methods
    assert "Cells with fewer than" not in methods and "Counts were normalized" not in methods
    settings = {row["label"]: row["value"] for row in payloads.settings_record(normalized_run)}
    assert settings["What's in the file"] == "Normalized values (log-transformed)"
    assert settings["Quality Control"].startswith("skipped") and "Min genes per cell" not in settings
    log = [e["text"] for e in payloads.run_log(normalized_run)]
    assert "Skipped: normalized values · genes per cell counted for information" in log
    html = report.run_report_html(normalized_run, "test")
    assert "What&#x27;s in the file" in html and "Normalized values (log-transformed)" in html


def test_raw_counts_methods_unchanged(raw_run):
    payloads, report = _app_modules()
    methods = report.methods_text(raw_run)
    assert "Counts were normalized to" in methods and "already-normalized" not in methods
    assert "taken from" not in methods
    assert payloads.settings_record(raw_run)[0] == {"label": "What's in the file", "value": "Raw counts"}


def test_export_records_the_input_values(normalized_run):
    import json
    notes = json.loads(analyzed_anndata(normalized_run).uns["orditus"])["export"]
    assert notes["input_values"] == normalized_run.values_choice
    assert notes["layers"] == {} and "Quality Control was skipped" in notes["X"]


def test_methods_for_restored_counts(processed_path):
    import warnings
    _, report = _app_modules()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        run = AnalysisRun(processed_path, DEFAULT_PARAMS)
        run.load()
    assert ("Raw counts (taken from the file's \"raw\" part) were stored log-transformed (log1p) and were restored "
            "exactly") in report.methods_text(run)
