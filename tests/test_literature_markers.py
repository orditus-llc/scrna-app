"""Tests for using the literature marker lists in Cell Type Annotation (merged marker table, step 3,
2026-12-02): the setting (off by default, so earlier results are unchanged), the merged reference in the
run and its record, literature-only tissues, a chosen source that isn't downloaded, and the page data.
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace

import pandas as pd
import pytest

from scrna_analysis import annotation, marker_sources
from scrna_analysis.params import DEFAULT_PARAMS
from scrna_analysis.pipeline import AnalysisRun
from tests.conftest import PROJECT_ROOT

sys.path.insert(0, str(PROJECT_ROOT / "app"))
import payloads  # noqa: E402
import report  # noqa: E402

pytestmark = pytest.mark.filterwarnings("ignore::Warning")


@pytest.fixture(scope="module")
def run(raw_data_path):
    """The demo up to Marker Genes with the default settings, human blood."""
    r = AnalysisRun(raw_data_path, DEFAULT_PARAMS, metadata={"species": "human", "tissue": "blood",
                                                             "values": {"values": "raw", "where": "X"}})
    for stage in ("load", "compute_qc_metrics", "apply_filter", "preprocess", "reduce_dimensions", "cluster",
                  "find_markers"):
        getattr(r, stage)()
    r.original_annotation = r.params.annotation  # each test puts these settings back when it's done
    return r


def with_literature(run, keys, tissue=None):
    a = run.params.annotation
    return replace(a, markers=replace(a.markers, literature=tuple(keys)),
                   census=replace(a.census, tissue=tissue or a.census.tissue))


def test_the_reference_is_fixed_and_census_alone_is_still_possible(run):
    """Since 2026-12-02 the marker check's reference is Census + CellGuide (cleaned, genes only) with the
    shared-type rule, fixed. Census alone (as before) is still what an empty `literature` gives."""
    m, t = DEFAULT_PARAMS.annotation.markers, DEFAULT_PARAMS.annotation.test
    assert m.literature == ("cellguide", "cellmarker") and m.cellmarker_min_papers == 3
    assert m.clean_literature and m.literature_genes_only and t.shared_type_on_tie
    a = run.original_annotation
    result = run.annotate(replace(a, markers=replace(a.markers, literature=())))
    db = result.summary["database"]
    assert db["name"] == "CELLxGENE Census" and "sources" not in db and "merge" not in db
    assert result.details["merged"] is None
    run.annotate(a)
    assert run.stage_result("annotate").summary["database"]["merge"]["added_from_literature"] == []  # genes only


def test_census_merged_with_cellguide(run):
    result = run.annotate(with_literature(run, ["cellguide"]))
    db = result.summary["database"]
    assert db["name"] == f"{marker_sources.CENSUS} + {marker_sources.CELLGUIDE}"
    assert [s["name"] for s in db["sources"]] == [marker_sources.CENSUS, marker_sources.CELLGUIDE]
    assert db["sources"][1]["table_sha256"] and db["literature_only"] is False
    assert db["merge"]["via_broader_type"]["IgG plasma cell"] == "plasma cell"
    tested = result.details["match"].sets
    assert {"MZB1", "XBP1"} <= set(tested["IgG plasma cell"])  # the literature's plasma cell genes are tested
    record = run.record()
    assert record["params"]["annotation"]["markers"]["literature"] == ["cellguide"]
    assert json.loads(result.adata.uns[annotation.RECORD_KEY])["reference"]["name"] == db["name"]
    text = report.methods_text(run)
    assert "CellGuide canonical markers (snapshot" in text and "CZ CELLxGENE Discover Census" in text

    page = payloads.annotation_payload(run)
    assert [s["key"] for s in page["literature"]] == ["cellguide", "cellmarker"]
    assert page["settings"]["current"]["literature"] == ["cellguide"]
    shown = page["results"]["gene_sources"]
    assert shown and all(v["sources"] for genes in shown.values() for v in genes.values())
    for row in result.details["summary"].clusters.itertuples():  # every matching marker of a best candidate has sources
        if row.overlap:
            assert set(str(row.matching_markers).split(", ")) <= set(shown[row.best_candidate])
    run.annotate(run.original_annotation)  # back to the default for the other tests


def test_literature_only_for_a_tissue_without_a_census_table(run, tmp_path):
    # An empty Census folder, so "no table for this tissue" holds however many tables are installed
    # (lung was the example until its table was built on 2026-12-04).
    saved = run.census_dir
    run.census_dir = tmp_path
    try:
        result = run.annotate(with_literature(run, ["cellguide"], tissue="lung"))
        db = result.summary["database"]
        assert db["literature_only"] is True and db["name"] == marker_sources.CELLGUIDE
        assert result.summary["n_cell_types_tested"] > 0 and not result.summary["no_reference"]
        no_lit = run.annotate(with_literature(run, [], tissue="lung"))
        assert no_lit.summary["no_reference"]  # without the literature lists, as before: no marker check
    finally:
        run.census_dir = saved
    run.annotate(run.original_annotation)


def test_a_literature_list_that_isnt_installed_is_left_out_with_a_note(run, tmp_path):
    saved = run.cellguide_dir
    run.cellguide_dir = tmp_path  # no CellGuide download here
    try:
        result = run.annotate(run.original_annotation)
    finally:
        run.cellguide_dir = saved
    sources = [x["name"] for x in result.summary["database"].get("sources", [result.summary["database"]])]
    assert sources[0] == "CELLxGENE Census" and marker_sources.CELLGUIDE not in sources  # the others still used
    assert any("CellGuide canonical markers isn't installed here" in n for n in result.summary["notes"])
    run.annotate(run.original_annotation)

def test_browser_values_cant_change_the_reference(run):
    current = replace(run.params, annotation=run.original_annotation)
    base = {"top_n_genes": 100, "max_adj_p": 0.05, "min_overlap": 3, "ambiguity_fold": 10}
    (a,) = payloads.annotation_params_from_browser(
        {**base, "literature": "", "clean_literature": False, "literature_genes_only": False}, current)
    assert a.markers == current.annotation.markers  # fixed: the page can't change the references
    (a,) = payloads.annotation_params_from_browser({**base, "shared_type_on_tie": False}, current)
    assert a.test.shared_type_on_tie is False  # a check: still the user's to change
    with pytest.raises(payloads.InputError, match="CellTypist"):
        payloads.annotation_params_from_browser({**base, "celltypist_model": "nope.pkl"}, current)


# --- Step 4's fixes (2026-12-02) ---------------------------------------------------------------------

def test_shared_type_of_a_tie():
    from scrna_analysis.census_markers import read_cell_ontology
    from scrna_analysis.pipeline import _shared_type
    o = read_cell_ontology()
    term = {v["name"]: k for k, v in o.items()}
    cd4 = _shared_type(o, [term["CD4-positive, alpha-beta memory T cell"], term["CD4-positive helper T cell"]])
    assert o[cd4]["name"] == "CD4-positive, alpha-beta T cell"
    # B cell vs plasma cell share only "lymphocyte of B lineage", above both broad types: no answer.
    assert _shared_type(o, [term["immature B cell"], term["IgG plasma cell"]]) is None
    assert _shared_type(o, [term["B cell"], term["naive B cell"]]) == term["B cell"]  # one above the other
    assert _shared_type(o, [term["B cell"], None]) is None and _shared_type(o, []) is None


def test_shared_type_rule_in_the_test(run):
    """With the rule on, a tie the rule can settle gets the shared type (status "shared_type", counted as
    an answer by the consensus); any other cluster is exactly as without it."""
    a = run.params.annotation
    base = run.annotate(replace(a, markers=replace(a.markers, literature=("cellguide",))))
    on = run.annotate(replace(a, markers=replace(a.markers, literature=("cellguide",)),
                              test=replace(a.test, shared_type_on_tie=True)))
    before = base.details["summary"].clusters.set_index("cluster")
    after = on.details["summary"].clusters.set_index("cluster")
    final = on.details["final"].set_index("cluster")
    changed = after.index[after["status"] != before["status"]]
    for cluster in changed:
        assert before.loc[cluster, "status"] == "ambiguous" and after.loc[cluster, "status"] == "shared_type"
        assert after.loc[cluster, "tied_with"] and final.loc[cluster, "marker_label"] == after.loc[cluster, "predicted_label"]
    unchanged = after.index.difference(changed)
    assert (after.loc[unchanged, "predicted_label"] == before.loc[unchanged, "predicted_label"]).all()
    assert json.loads(on.adata.uns[annotation.RECORD_KEY])["settings"]["shared_type_on_tie"] is True
    assert "closest broader Cell Ontology type" in report.methods_text(run)
    run.annotate(run.original_annotation)


def test_clean_literature_and_genes_only():
    from scrna_analysis import census_markers as cm
    from scrna_analysis.params import CensusMarkerParams
    census = cm.load_marker_table(cm.table_path("mouse", "brain", CensusMarkerParams.release))
    cellguide = marker_sources.read_cellguide()
    merged, s = marker_sources.merge_markers("mouse", "brain", census, [cellguide])
    clean, s_clean = marker_sources.merge_markers("mouse", "brain", census, [cellguide],
                                                  excluded_genes=CensusMarkerParams().excluded_genes)
    literature_only = clean["sources"] == marker_sources.CELLGUIDE
    assert not clean.loc[literature_only, "gene"].str.fullmatch(CensusMarkerParams().excluded_genes, case=False).any()
    assert s_clean["literature_genes_excluded"] > 0 and s["literature_genes_excluded"] == 0
    genes_only, s_only = marker_sources.merge_markers("mouse", "brain", census, [cellguide], add_cell_types=False)
    assert set(genes_only["cell_type"]) == set(census[0]) and s_only["added_from_literature"] == []
    assert "B cell" in set(merged["cell_type"]) and "B cell" not in set(genes_only["cell_type"])
    # Without a Census table the literature still brings its cell types (there are no others).
    lit_only, _ = marker_sources.merge_markers("human", "lung", None, [cellguide], add_cell_types=False)
    assert len(lit_only) > 0


def test_cellmarker_genes_need_three_papers():
    """CellMarker rows are kept only with enough supporting papers; other sources are untouched."""
    rows = pd.DataFrame({"source": marker_sources.CELLMARKER, "species": "human", "ontology_id": "CL:0000236",
                         "cell_type": "B cell", "tissue": "blood", "gene": ["A", "B", "C"], "support": [1, 3, 5],
                         "source_name": "B cell"}, columns=marker_sources.MARKER_COLUMNS)
    kept, info = marker_sources.min_support(rows, {"source": marker_sources.CELLMARKER}, 3)
    assert list(kept["gene"]) == ["B", "C"] and info["min_papers"] == 3 and info["rows_before"] == 3
    other, _ = marker_sources.min_support(rows, {"source": marker_sources.CELLGUIDE}, 3)
    assert len(other) == 3


def test_cellmarker_in_the_reference_when_saved(run):
    """Where CellMarker's files are saved, it is part of the reference with its 3-paper rule recorded."""
    if not marker_sources.cellmarker_files(run.cellmarker_dir):
        pytest.skip("CellMarker 2.0 isn't downloaded (data/markers/cellmarker/).")
    db = run.annotate(run.original_annotation).summary["database"]
    cellmarker = next(s for s in db["sources"] if s["name"] == marker_sources.CELLMARKER)
    assert cellmarker["min_papers"] == 3 and len(cellmarker["files"]) >= 1
    assert "genes reported by at least 3 papers" in report.methods_text(run)
