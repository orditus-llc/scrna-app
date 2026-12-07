"""Tests for "Download all" (app/bundle.py, 2026-12-04): the zip holds the .h5ad, the run report, a README and
every table as CSV, with the same values the run stored; tables appear only for steps that are up to date."""

from __future__ import annotations

import io
import sys
import zipfile
from dataclasses import replace

import anndata as ad
import pandas as pd
import pytest

from scrna_analysis.params import DEFAULT_PARAMS
from scrna_analysis.pipeline import AnalysisRun
from tests.conftest import PROJECT_ROOT

sys.path.insert(0, str(PROJECT_ROOT / "app"))
import bundle  # noqa: E402
import payloads  # noqa: E402

pytestmark = pytest.mark.filterwarnings("ignore::Warning")


@pytest.fixture(scope="module")
def run(raw_data_path):
    r = AnalysisRun(raw_data_path, DEFAULT_PARAMS, metadata={"species": "human", "tissue": "blood",
                                                             "values": {"values": "raw", "where": "X"}})
    for stage in ("load", "compute_qc_metrics", "apply_filter", "preprocess", "reduce_dimensions", "cluster",
                  "find_markers", "annotate"):
        getattr(r, stage)()
    cluster = r.stage_result("annotate").details["final"]["cluster"].iloc[0]
    r.review_cluster(cluster, "rename", label="My cells", note="checked")
    return r


def test_the_zip_holds_everything(run, tmp_path):
    data = bundle.zip_bytes(run, "Demo")
    z = zipfile.ZipFile(io.BytesIO(data))
    names = z.namelist()
    folder = bundle.zip_name(run).removesuffix(".zip")
    assert all(n.startswith(folder + "/") for n in names)
    files = {n.split("/", 1)[1]: n for n in names}
    for expected in ("pbmc3k_analyzed.h5ad", "pbmc3k_run-report.html", "README.txt", "tables/cells.csv",
                     "tables/marker_genes.csv", "tables/top_genes_per_pc.csv", "tables/cell_types.csv",
                     "tables/cell_type_candidates.csv", "tables/settings.csv", "tables/run_log.csv"):
        assert expected in files, expected
    assert "tables/cell_shares.csv" not in files  # no Compare Conditions for a single dataset
    # the .h5ad reads back and matches the cells table
    (tmp_path / "x.h5ad").write_bytes(z.read(files["pbmc3k_analyzed.h5ad"]))
    h5 = ad.read_h5ad(tmp_path / "x.h5ad")
    cells = pd.read_csv(io.BytesIO(z.read(files["tables/cells.csv"])), encoding="utf-8-sig")
    assert list(cells["barcode"]) == list(h5.obs_names)
    assert list(cells["cell_type_predicted"].astype(str)) == list(h5.obs["cell_type_predicted"].astype(str))
    assert "My cells" in set(cells["cell_type_reviewed"])
    types = pd.read_csv(io.BytesIO(z.read(files["tables/cell_types.csv"])), encoding="utf-8-sig", dtype={"cluster": str})
    final = run.stage_result("annotate").details["final"]
    assert list(types["suggested_cell_type"]) == list(final["final_label"])
    assert types.set_index("cluster").loc[str(final["cluster"].iloc[0]), "your_label"] == "My cells"
    readme = z.read(files["README.txt"]).decode()
    assert "cells.csv" in readme and "Charts aren't included" in readme


def test_tables_follow_the_steps_that_ran(raw_data_path):
    r = AnalysisRun(raw_data_path, DEFAULT_PARAMS)
    for stage in ("load", "compute_qc_metrics", "apply_filter", "preprocess"):
        getattr(r, stage)()
    assert set(bundle.tables(r)) == {"cells.csv", "settings.csv", "run_log.csv"}
    assert payloads.export_payload(r)["zip_name"] == "pbmc3k_all.zip"
