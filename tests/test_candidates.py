"""Tests for scrna_analysis/candidates.py ("Compare the candidates", 2026-12-02): which candidates are
compared, their published defining genes, the share of cells expressing each gene, the ✓ rule (among the
cluster's top marker genes) and the "favors" rule. Known answers on hand-made data, then the demo.
"""

from __future__ import annotations

import sys

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scanpy as sc

from scrna_analysis import candidates as cand
from scrna_analysis import marker_sources
from scrna_analysis.census_markers import read_cell_ontology
from scrna_analysis.params import DEFAULT_PARAMS
from scrna_analysis.pipeline import AnalysisRun
from tests.conftest import PROJECT_ROOT

sys.path.insert(0, str(PROJECT_ROOT / "app"))
import payloads  # noqa: E402

pytestmark = pytest.mark.filterwarnings("ignore::Warning")
B, PLASMA, T = "CL:0000236", "CL:0000786", "CL:0000084"


@pytest.fixture(scope="module")
def ontology():
    return read_cell_ontology()


def literature(rows):
    o = read_cell_ontology()
    return pd.DataFrame([{"source": marker_sources.CELLGUIDE, "species": "human", "ontology_id": t,
                          "cell_type": o[t]["name"], "tissue": ti, "gene": g, "support": 1, "source_name": ""}
                         for t, ti, g in rows], columns=marker_sources.MARKER_COLUMNS)


def toy():
    """40 cells: cluster "0" (20 cells) expresses GB1, GB2 (B genes) in every cell and GP1 (a plasma gene) in 2."""
    genes = ["GB1", "GB2", "GP1", "GP2", "OTHER", "RPL5"]
    x = np.zeros((40, len(genes)), dtype=np.float32)
    x[:20, 0] = 3; x[:20, 1] = 2; x[:2, 2] = 1; x[20:, 4] = 2; x[:, 5] = 1
    adata = ad.AnnData(x, obs=pd.DataFrame({"leiden": pd.Categorical(["0"] * 20 + ["1"] * 20)},
                                           index=[f"c{i}" for i in range(40)]), var=pd.DataFrame(index=genes))
    adata.raw = adata.copy()
    sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon", use_raw=True, pts=True)
    return adata


def test_known_answers(ontology):
    lit = literature([(B, "all tissues", "GB1"), (B, "all tissues", "GB2"), (B, "lung", "GB2"),
                      (B, "all tissues", "RPL5"), (PLASMA, "all tissues", "GP1"), (PLASMA, "all tissues", "GP2"),
                      (PLASMA, "all tissues", "GB1"), (PLASMA, "all tissues", "MISSING")])
    cands = [cand.Candidate("B cells", B, "B cell", "CellTypist"), cand.Candidate("plasma cell", PLASMA, "plasma cell", "marker check")]
    out = cand.compare(toy(), "0", "leiden", cands, lit, "blood", ontology, None, top_n=2, use_raw=True,
                       excluded_genes=r"^RP[LS]\d+$")
    b, p = out["candidates"]
    assert [g["gene"] for g in b["genes"]] == ["GB2", "GB1"]  # GB2 listed for 2 tissues first; RPL5 left out
    assert b["genes"][1]["shared"] is True and b["genes"][0]["shared"] is False  # GB1 is also a plasma gene
    assert b["genes"][0]["frac_in_cluster"] == 1.0 and b["genes"][0]["frac_in_rest"] == 0.0
    assert b["n_in_top"] == 2 and p["n_in_top"] == 1 and p["n_not_in_data"] == 1
    gp1 = next(g for g in p["genes"] if g["gene"] == "GP1")
    assert gp1["frac_in_cluster"] == pytest.approx(0.1) and gp1["in_top"] is False
    assert out["favored"] is None  # 2 vs 1: not the 2-gene margin
    tops = {g["gene"]: g["listed_by"] for g in out["top_genes"]}
    assert tops["GB1"] == ["B cells", "plasma cell"] and tops["GB2"] == ["B cells"]


def test_favored_rule(ontology):
    row = lambda name, term, k, n: {"name": name, "term": term, "n_in_top": k, "n_shown": n}
    assert cand.favored([row("B", B, 4, 6), row("P", PLASMA, 0, 6)], ontology) == ("B", ["P"])
    assert cand.favored([row("B", B, 3, 6), row("P", PLASMA, 2, 6)], ontology) == (None, [])  # margin < 2
    assert cand.favored([row("B", B, 2, 6), row("P", PLASMA, 0, 6)], ontology) == (None, [])  # under half high
    naive = "CL:0000788"  # naive B cell: a kind of B cell, so not weighed against it
    assert cand.favored([row("naive", naive, 4, 6), row("B", B, 3, 6), row("P", PLASMA, 0, 6)], ontology) == ("naive", ["P"])
    assert cand.favored([row("naive", naive, 4, 6), row("B", B, 3, 6)], ontology) == (None, [])  # no unrelated rival


def test_nearest_broader_list_and_candidates(ontology):
    lit = literature([(PLASMA, "all tissues", "GP1")])
    genes, via, _ = cand.published_genes(lit, "CL:0000985", "blood", ontology)  # IgG plasma cell
    assert genes == ["GP1"] and via == "plasma cell"
    assert cand.published_genes(None, B, "blood", ontology) == ([], "", {})
    cluster_row = {"status": "ambiguous", "best_candidate": "immature B cell", "second_candidate": "IgG plasma cell"}
    final_row = {"celltypist_label": "B cells", "celltypist_broad_type": "B cell"}
    got = cand.candidates_for(cluster_row, final_row, {}, ontology)
    assert [(c.name, c.source, c.cell_type) for c in got] == [
        ("immature B cell", "marker check", "immature B cell"), ("IgG plasma cell", "marker check runner-up", "IgG plasma cell"),
        ("B cells", "CellTypist", "B cell")]
    vague = cand.candidates_for({"status": "too_few_markers", "best_candidate": None}, {"celltypist_label": "Mono-mac",
                                                                                        "celltypist_broad_type": "none"}, {}, ontology)
    assert vague == []


def test_demo_page_data(raw_data_path):
    run = AnalysisRun(raw_data_path, DEFAULT_PARAMS, metadata={"species": "human", "tissue": "blood",
                                                               "values": {"values": "raw", "where": "X"}})
    for stage in ("load", "compute_qc_metrics", "apply_filter", "preprocess", "reduce_dimensions", "cluster",
                  "find_markers", "annotate"):
        getattr(run, stage)()
    result = run.stage_result("annotate")
    compare = payloads.annotation_payload(run)["results"]["compare"]
    final = {str(r["cluster"]): r for r in payloads.final_rows(result.details["final"])}
    clusters = {str(r["cluster"]): r for r in result.details["summary"].clusters.to_dict("records")}
    for cluster, f in final.items():  # shown exactly where the checks don't settle the cluster
        expected = (f["review_group"] in payloads.COMPARE_GROUPS or clusters[cluster]["status"] in payloads.COMPARE_STATUSES)
        assert (cluster in compare) == expected
    assert compare  # the demo has such clusters
    top_n = run.params.annotation.test.top_n_genes
    marker_rows = result.adata.uns["rank_genes_groups"]["names"]
    for cluster, c in compare.items():
        ranked = list(pd.DataFrame(marker_rows)[cluster])[:top_n]
        for candidate in c["candidates"]:
            assert len(candidate["genes"]) <= cand.GENES_PER_CANDIDATE
            for g in candidate["genes"]:
                assert g["in_top"] == (g["gene"] in ranked)  # ✓ = among the top marker genes
                assert 0 <= g["frac_in_cluster"] <= 1
        assert [g["gene"] for g in c["top_genes"]] == ranked[:cand.TOP_GENES_SHOWN]
    # A cluster whose genes clearly favor one candidate names the unrelated ones it beats.
    favored = [c for c in compare.values() if c["favored"]]
    assert all(c["favored_over"] for c in favored)
