"""Several samples with the new inputs (multiple samples, step 1, 2026-11-30): samples in different
formats in one project, tables whose layout is asked per file, normalized samples, and a raw/normalized
mix. Every file is made here (or in tests/fixtures/r_objects/) from the demo's own counts, so the answer
is known: each sample's cells must come back with exactly their own values."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
import scanpy as sc
from scipy import sparse

from scrna_analysis import input_values as iv
from scrna_analysis.load_data import InputValidationError, SampleFile, load_dataset, load_samples
from scrna_analysis.params import DEFAULT_PARAMS
from scrna_analysis.pipeline import AnalysisRun, PipelineError
from tests.test_archives import write_10x, zip_folder
from tests.test_r_objects import FILES as R_FILES


@pytest.fixture(scope="module")
def demo(raw_data_path):
    adata, _ = load_dataset(raw_data_path)
    return adata[:320].copy()


def _csv(adata, path, genes_in="rows"):
    frame = pd.DataFrame(adata.X.toarray().astype(int), index=adata.obs_names, columns=adata.var_names)
    (frame.T if genes_in == "rows" else frame).to_csv(path)
    return path


def test_samples_in_four_formats(demo, tmp_path):
    """An R object, a CSV, a zipped 10x folder and an .h5ad in one project."""
    r_file = R_FILES / "seurat_v3.rds"  # the demo's first 80 cells, 300 genes (Seurat renamed one gene)
    parts = {"B": demo[80:160].copy(), "C": demo[160:240].copy(), "D": demo[240:320].copy()}
    csv = _csv(parts["B"], tmp_path / "b.csv")
    write_10x(tmp_path / "c" / "filtered_feature_bc_matrix", parts["C"])
    zipped = zip_folder(tmp_path / "c", tmp_path / "c.zip")
    parts["D"].write_h5ad(tmp_path / "d.h5ad")
    files = [SampleFile(str(r_file), "A", "a.rds"), SampleFile(str(csv), "B", "b.csv"),
             SampleFile(str(zipped), "C", "c.zip"), SampleFile(str(tmp_path / "d.h5ad"), "D", "d.h5ad")]
    combined, summary = load_samples(files)
    assert list(combined.obs["sample"].value_counts().sort_index()) == [80, 80, 80, 80]
    assert combined.n_vars == 299  # the R file's 300 genes, less the one Seurat renamed ("_" -> "-")
    for name, part in parts.items():
        cells = [f"{name}:{c}" for c in part.obs_names]
        assert (combined[cells].X != part[:, combined.var_names].X).nnz == 0
    assert summary.n_genes_not_in_all_samples > 0
    shown = summary.file_format.split(" + ")
    assert any(f.startswith("R object (.rds)") for f in shown) and {"Text table (.csv)", "AnnData (.h5ad)"} <= set(shown)


def _plain(path, genes_in, seed):
    rng = np.random.default_rng(seed)
    frame = pd.DataFrame(rng.poisson(2, size=(30, 12)), index=[f"g{i}" for i in range(30)],
                         columns=[f"c{seed}_{i}" for i in range(12)])
    (frame if genes_in == "rows" else frame.T).to_csv(path)
    return frame


def test_layout_is_asked_per_file(tmp_path):
    """Two tables whose names don't show the layout, written different ways round: B is turned to share
    A's gene names; A (the reference) is still asked."""
    a = _plain(tmp_path / "a.csv", "rows", 1)
    b = _plain(tmp_path / "b.csv", "columns", 2)
    run = AnalysisRun(None, DEFAULT_PARAMS, require_metadata=True,
                      sample_files=[SampleFile(str(tmp_path / "a.csv"), "A"), SampleFile(str(tmp_path / "b.csv"), "B")])
    run.load()
    table = run.stage_result("load").summary["table"]["by_sample"]
    assert table["A"]["detected"] is None
    assert table["B"]["detected"] == "columns" and "match the other samples" in table["B"]["reason"]
    with pytest.raises(PipelineError, match="table for A"):
        run.confirm_metadata("other", values="raw", genes_in={"B": "columns"})
    run.confirm_metadata("other", values="raw", genes_in={"A": "rows", "B": "columns"})
    loaded = run.result("load")
    assert loaded.n_obs == 24 and loaded.n_vars == 30
    np.testing.assert_array_equal(loaded[[f"B:c2_{i}" for i in range(12)]].X.toarray(), b.T.to_numpy())
    np.testing.assert_array_equal(loaded[[f"A:c1_{i}" for i in range(12)]].X.toarray(), a.T.to_numpy())
    assert run.record()["input"]["metadata"]["genes_in"] == {"A": "rows", "B": "columns"}


def _lognorm(adata):
    x = adata.copy()
    sc.pp.normalize_total(x)
    sc.pp.log1p(x)
    return x


def test_normalized_samples_skip_quality_control(demo, tmp_path):
    parts = [demo[:160].copy(), demo[160:].copy()]
    for i, part in enumerate(parts):
        sc.pp.filter_genes(part, min_cells=0)
        _lognorm(part).write_h5ad(tmp_path / f"n{i}.h5ad")
    run = AnalysisRun(None, DEFAULT_PARAMS, sample_files=[SampleFile(str(tmp_path / "n0.h5ad"), "N0"),
                                                          SampleFile(str(tmp_path / "n1.h5ad"), "N1")])
    run.load()
    assert run.values_choice["values"] == iv.NORM and run.values_choice["logged"] is True
    run.preprocess()  # Quality Control's two steps run first, skipped
    assert run.stage_result("filter").summary["skipped"] == "normalized"
    assert run.stage_result("preprocess").summary["hvg_per_sample"]  # genes still picked within each sample
    import sys
    from tests.conftest import PROJECT_ROOT
    sys.path.insert(0, str(PROJECT_ROOT / "app"))
    import payloads
    qc = payloads.qc_payload(run)
    assert qc["normalized"] and qc["genes"]["samples"] == ["N0", "N1"]
    assert set(qc["genes"]["median_by_sample"]) == {"N0", "N1"}


def test_raw_and_normalized_samples_are_refused(demo, tmp_path):
    demo[:160].write_h5ad(tmp_path / "raw.h5ad")
    _lognorm(demo[160:]).write_h5ad(tmp_path / "norm.h5ad")
    with pytest.raises(InputValidationError, match="different kinds of values.*raw: raw counts; norm: log-normalized"):
        load_samples([SampleFile(str(tmp_path / "raw.h5ad"), "raw"), SampleFile(str(tmp_path / "norm.h5ad"), "norm")])
