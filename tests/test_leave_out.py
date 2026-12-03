"""Leaving out a sample on Quality Control (multiple samples, step 3, 2026-11-30). Known answer:
leaving a sample out gives exactly the cells and genes of filtering the same data without that sample
(genes counted only in the samples that stay), with per-sample limits and with one set for all."""

from __future__ import annotations

import sys
from dataclasses import replace

import pytest

from scrna_analysis import qc
from scrna_analysis.load_data import SampleFile, load_dataset
from scrna_analysis.params import DEFAULT_PARAMS, QCParams, SuggestionParams
from scrna_analysis.pipeline import AnalysisRun
from tests.conftest import PROJECT_ROOT

sys.path.insert(0, str(PROJECT_ROOT / "app"))
import payloads  # noqa: E402
import report  # noqa: E402


@pytest.fixture(scope="module")
def three(raw_data_path, tmp_path_factory):
    """Three samples from the demo (300 cells each), conditions ctrl / stim / ctrl."""
    adata, _ = load_dataset(raw_data_path)
    folder = tmp_path_factory.mktemp("three")
    files = []
    for i, condition in enumerate(["ctrl", "stim", "ctrl"]):
        path = folder / f"s{i}.h5ad"
        adata[i * 300:(i + 1) * 300].copy().write_h5ad(path)
        files.append(SampleFile(str(path), f"S{i}", condition=condition))
    run = AnalysisRun(None, DEFAULT_PARAMS, sample_files=files)
    run.load()
    run.compute_qc_metrics(QCParams(mito_prefix="MT-"))
    return run


@pytest.mark.parametrize("per_sample", [True, False])
def test_same_as_filtering_without_the_sample(three, per_sample):
    metrics = three.result("qc_metrics")
    limits = three.suggest_filter(SuggestionParams(per_sample=per_sample)).filter
    params = replace(limits, left_out_samples=("S1",))
    out, preview = qc.apply_filter(metrics, params)
    without = metrics[metrics.obs["sample"].astype(str) != "S1"].copy()
    kept_limits = replace(limits, sample_limits=tuple(s for s in limits.sample_limits if s.sample != "S1"))
    expected, _ = qc.apply_filter(without, kept_limits)
    assert list(out.obs_names) == list(expected.obs_names) and list(out.var_names) == list(expected.var_names)
    assert preview.removed_in_order["cells: left_out"] == 300
    assert list(preview.removed_in_order)[0] == "cells: left_out"  # removed first
    assert preview.by_sample["S1"]["n_cells_kept"] == 0
    failures = qc.cell_filter_failures(metrics, params)
    assert failures["left_out"].sum() == 300
    # Nothing left out: the same as before this feature.
    assert "cells: left_out" not in qc.preview_filter(metrics, limits).removed_in_order


def test_refusals(three):
    metrics = three.result("qc_metrics")
    limits = three.suggest_filter(SuggestionParams()).filter
    with pytest.raises(qc.QCError, match="no sample S9"):
        qc.preview_filter(metrics, replace(limits, left_out_samples=("S9",)))
    with pytest.raises(qc.QCError, match="keep at least one"):
        qc.preview_filter(metrics, replace(limits, left_out_samples=("S0", "S1", "S2")))


def test_recorded_everywhere(three):
    run = three
    limits = run.suggest_filter(SuggestionParams()).filter
    run.apply_filter(replace(limits, left_out_samples=("S1",)))
    assert [s["name"] for s in run.samples_in_analysis] == ["S0", "S2"]
    assert run.record()["params"]["filter"]["left_out_samples"] == ["S1"]
    assert run.stage_result("filter").summary["left_out_samples"] == ["S1"]
    assert "left out: S1" in payloads.run_log(run)[-1]["text"]
    assert {"label": "Samples left out", "value": "S1"} in payloads.settings_record(run)
    assert "Sample S1 was left out after quality control." in report.methods_text(run)
    assert "<td class='num'>left out</td>" in report.run_report_html(run, "test")
    # Compare Conditions counts only the samples still in the analysis: one condition is left.
    assert payloads.conditions_available(run)["reason"] == "Give each sample a condition on Data Overview to compare conditions."


def test_page_values_and_table(three):
    metrics = three.result("qc_metrics")
    current = three.params.filter
    boxes = {"min_genes": "200", "min_cells": "3", "max_genes": "", "max_genes_off": True, "max_mt": "",
             "max_mt_off": True, "left_out": ["S2"]}
    params = payloads.filter_params_from_browser(boxes, current)
    assert params.left_out_samples == ("S2",)
    preview = qc.preview_filter(metrics, params)
    rows = payloads.filter_table(params, preview, current, qc.preview_filter(metrics, current))
    assert rows[0]["key"] == "left_out_samples" and rows[0]["removed"] == 300 and rows[0]["samples"] == ["S2"]
    # The whole live preview the page shows (this once failed on the new step's label).
    page = payloads.preview_payload(three, boxes)
    assert page["ok"] and page["removed_steps"][0] == {"what": "cells", "reason": "Sample left out", "removed": 300}
    assert next(r for r in page["by_sample"] if r["sample"] == "S2")["n_cells_kept"] == 0
