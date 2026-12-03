"""Tests for scrna_analysis/marker_sources.py: reading the literature marker sources (CellGuide's
canonical markers, CellMarker 2.0) into one layout, with every cell type as a Cell Ontology ID.

Hand-made files with each source's own columns give known answers (what is kept, left out and how each
name is matched); the real CellGuide download is checked against the files as published. The real
CellMarker file can only be downloaded in a browser, so its test runs only when the analyst has saved it.
"""

from __future__ import annotations

import json

import pandas as pd
import pytest

from scrna_analysis import marker_sources as ms
from scrna_analysis.census_markers import read_cell_ontology

CELLMARKER_HEADER = ["species", "tissue_class", "tissue_type", "uberonongology_id", "cancer_type", "cell_type",
                     "cell_name", "cellontology_id", "marker", "Symbol", "GeneID", "PMID"]


def cellmarker_rows():
    """Rows in CellMarker 2.0's layout: (species, tissue_class, cell_type, cell_name, cellontology_id, Symbol, PMID)."""
    rows = [
        ("Human", "Blood", "Normal cell", "B cell", "CL_0000236", "MS4A1", "1"),
        ("Human", "Blood", "Normal cell", "B cell", "CL_0000236", "MS4A1", "2"),   # second paper: support 2
        ("Human", "Blood", "Normal cell", "B cell", "CL_0000236", "MS4A1", "2"),   # same paper again: still 2
        ("Human", "Blood", "Normal cell", "Plasma cells", "", "MZB1", "3"),          # no ID: matched by name
        ("Human", "Blood", "Normal cell", "Plasmacyte", "", "XBP1", "4"),            # exact synonym of plasma cell
        ("Human", "Blood", "Cancer cell", "B cell", "CL_0000236", "CD19", "5"),     # cancer: left out
        ("Human", "Blood", "Normal cell", "Fancy cell", "", "ABC1", "6"),            # matches nothing: reported
        ("Human", "Blood", "Normal cell", "Fancy cell", "", "ABC2", "6"),
        ("Human", "Blood", "Normal cell", "B cell", "CL_0000236", "", "7"),         # no gene symbol: left out
        ("Rat", "Blood", "Normal cell", "B cell", "CL_0000236", "Ms4a1", "8"),      # other species: left out
        ("Mouse", "Brain", "Normal cell", "Astrocyte", "CL:0000127", "Gfap", "9"),
        ("Human", "Blood", "Normal cell", "B cell", "CL_9999999", "CD79A", "10"),   # unknown ID: matched by name
    ]
    return pd.DataFrame([{"species": s, "tissue_class": t, "tissue_type": t, "uberonongology_id": "",
                          "cancer_type": "Normal", "cell_type": c, "cell_name": n, "cellontology_id": i,
                          "marker": g, "Symbol": g, "GeneID": "", "PMID": p}
                         for s, t, c, n, i, g, p in rows], columns=CELLMARKER_HEADER)


def test_names_are_matched_to_cell_ontology_terms():
    names = ms.ontology_names()
    ontology = read_cell_ontology()
    assert ms.term_for_name("B cells", names) == "CL:0000236"
    assert ms.term_for_name("B", names) == "CL:0000236"  # "B" + " cell"
    assert ms.term_for_name("Plasmacyte", names) == "CL:0000786"  # an exact synonym of plasma cell
    assert ms.term_for_name("Fancy cell", names) is None
    assert ontology["CL:0000786"]["name"] == "plasma cell"
    assert ms.normalize_term("CL_0000236") == ms.normalize_term(" cl:0000236 ") == "CL:0000236"
    assert ms.normalize_term("CL_0000236, CL_0000084") is None and ms.normalize_term(float("nan")) is None
    assert ms.normalize_term("UBERON_0000178") is None


@pytest.mark.parametrize("suffix", [".xlsx", ".csv"])
def test_cellmarker_file_known_answers(tmp_path, suffix):
    path = tmp_path / f"Cell_marker_Test{suffix}"
    sheet = cellmarker_rows()
    sheet.to_excel(path, index=False) if suffix == ".xlsx" else sheet.to_csv(path, index=False)
    table, info = ms.read_cellmarker(path)
    report = info["report"]
    assert list(table.columns) == ms.MARKER_COLUMNS and (table["source"] == ms.CELLMARKER).all()
    assert report["rows_read"] == 12
    assert report["left_out"] == {"not_normal_cells": 1, "other_species": 1, "no_gene_symbol": 1}
    assert report["mapped"] == {"by_ontology_id": 4, "by_name": 3, "not_mapped": 2}
    assert report["not_mapped_names"] == [{"name": "Fancy cell", "rows": 2}]
    rows = {(r.species, r.cell_type, r.tissue, r.gene): r for r in table.itertuples()}
    assert set(rows) == {("human", "B cell", "blood", "MS4A1"), ("human", "B cell", "blood", "CD79A"),
                         ("human", "plasma cell", "blood", "MZB1"), ("human", "plasma cell", "blood", "XBP1"),
                         ("mouse", "astrocyte", "brain", "Gfap")}
    assert rows[("human", "B cell", "blood", "MS4A1")].support == 2  # two different papers
    assert rows[("human", "plasma cell", "blood", "MZB1")].source_name == "Plasma cells"
    assert info["report"]["sha256"] and CELLMARKER_HEADER  # the file's fingerprint is recorded


def test_cellmarker_refusals(tmp_path):
    other = tmp_path / "markers.xlsx"
    pd.DataFrame({"gene": ["CD3E"], "cell": ["T cell"]}).to_excel(other, index=False)
    with pytest.raises(ms.MarkerSourceError, match="doesn't look like a CellMarker 2.0 download: no column species"):
        ms.read_cellmarker(other)
    cancer = tmp_path / "cancer.csv"
    cellmarker_rows().assign(cell_type="Cancer cell").to_csv(cancer, index=False)
    with pytest.raises(ms.MarkerSourceError, match="no rows about normal human or mouse cells"):
        ms.read_cellmarker(cancer)
    damaged = tmp_path / "damaged.xlsx"
    damaged.write_bytes(b"not a spreadsheet")
    with pytest.raises(ms.MarkerSourceError, match="couldn't be read as a table"):
        ms.read_cellmarker(damaged)
    with pytest.raises(ms.MarkerSourceError, match="expected .xlsx"):
        ms.read_cellmarker(tmp_path / "markers.pdf")
    (tmp_path / "folder").mkdir()
    (tmp_path / "folder" / "b.xlsx").write_bytes(b""), (tmp_path / "folder" / "a.csv").write_bytes(b"")
    (tmp_path / "folder" / "notes.txt").write_bytes(b"")
    assert [p.name for p in ms.cellmarker_files(tmp_path / "folder")] == ["a.csv", "b.xlsx"]
    assert ms.cellmarker_files(tmp_path / "missing") == []


def test_cellguide_saved_and_read_back(tmp_path):
    raw = pd.DataFrame([
        ("CL:0000236", "B cell", "All Tissues", "MS4A1", "", ""), ("CL:0000236", "B cell", "lung", "CD79A", "", ""),
        ("CL:0000786", "plasma cell", "All Tissues", "MZB1", "", ""), ("CL:0000786", "plasma cell", "All Tissues", "", "", ""),
        ("CL:9999999", "future cell", "All Tissues", "NEW1", "", "")], columns=ms.CELLGUIDE_COLUMNS)
    path = ms.cellguide_path("123", tmp_path)
    saved = ms.save_cellguide(raw, {"source": ms.CELLGUIDE, "snapshot": "123"}, path)
    assert saved["n_rows"] == 5 and saved["n_cell_types"] == 3
    assert ms.latest_cellguide(tmp_path) == path
    table, info = ms.read_cellguide(path)
    assert info["report"] == {"rows_read": 5, "terms_not_in_ontology": ["CL:9999999"]}
    assert set(zip(table["cell_type"], table["tissue"], table["gene"])) == {
        ("B cell", "all tissues", "MS4A1"), ("B cell", "lung", "CD79A"), ("plasma cell", "all tissues", "MZB1")}
    assert (table["species"] == "human").all() and (table["support"] == 1).all()
    with open(path, "ab") as handle:  # a changed file is refused
        handle.write(b"\n")
    with pytest.raises(ms.MarkerSourceError, match="has changed since it was downloaded"):
        ms.read_cellguide(path)
    with pytest.raises(ms.MarkerSourceError, match="Run scripts/download_cellguide_markers.py"):
        ms.read_cellguide(tmp_path / "nothing.tsv.gz")


@pytest.fixture(scope="module")
def cellguide_file():
    path = ms.latest_cellguide()
    if path is None:
        pytest.fail("Missing CellGuide's canonical markers. Run scripts/download_cellguide_markers.py.")
    return path


def test_real_cellguide_download(cellguide_file):
    """Every published row is kept, with its Cell Ontology ID and the ontology's name for it."""
    table, info = ms.read_cellguide(cellguide_file)
    raw = pd.read_csv(cellguide_file, sep="\t", dtype=str, keep_default_na=False)
    provenance = json.loads(cellguide_file.with_name("canonical_markers.json").read_text())
    assert info["report"]["terms_not_in_ontology"] == []
    assert len(table) == len(raw.drop_duplicates(["ontology_id", "tissue", "gene"])) == provenance["n_rows"]
    assert table["ontology_id"].nunique() == provenance["n_cell_types"]
    ontology = read_cell_ontology()
    assert (table["cell_type"] == table["ontology_id"].map(lambda t: ontology[t]["name"])).all()
    assert (table["tissue"] == table["tissue"].str.lower()).all() and ms.ALL_TISSUES in set(table["tissue"])


def test_real_cellmarker_download():
    """Runs once the analyst has saved CellMarker 2.0's Excel file(s) in data/markers/cellmarker/ (the
    site refuses scripted downloads, so there is no download script)."""
    files = ms.cellmarker_files()
    if not files:
        pytest.skip("CellMarker 2.0 isn't downloaded (save Cell_marker_Human.xlsx / Cell_marker_Mouse.xlsx from "
                    "the CellMarker download page into data/markers/cellmarker/).")
    for path in files:
        table, info = ms.read_cellmarker(path)
        report = info["report"]
        assert len(table) > 0 and set(table["species"]) <= {"human", "mouse"}
        mapped = report["mapped"]
        assert mapped["by_ontology_id"] + mapped["by_name"] == report["kept_rows"]
        assert report["rows_read"] == sum(report["left_out"].values()) + report["kept_rows"] + mapped["not_mapped"]


# --- Merging (step 2) ------------------------------------------------------------------------------

def literature(rows, source=ms.CELLGUIDE):
    """Hand-made literature rows: (species, ontology_id, tissue, gene)."""
    ontology = read_cell_ontology()
    table = pd.DataFrame([{"source": source, "species": s, "ontology_id": t, "cell_type": ontology[t]["name"],
                           "tissue": ti, "gene": g, "support": 1, "source_name": ""} for s, t, ti, g in rows],
                         columns=ms.MARKER_COLUMNS)
    return table, {"source": source, "table_sha256": "x"}


def census_table(sets_by_term):
    """A loaded Census table: ({cell type: genes}, provenance with the cell types' IDs)."""
    ontology = read_cell_ontology()
    sets = {ontology[t]["name"]: tuple(genes) for t, genes in sets_by_term.items()}
    return sets, {"census_version": "test", "cell_types": [{"cell_type": ontology[t]["name"], "ontology_id": t}
                                                           for t in sets_by_term]}


B, NAIVE_B, PLASMA, IGG_PLASMA, T, LIVER = "CL:0000236", "CL:0000788", "CL:0000786", "CL:0000985", "CL:0000084", "CL:0000182"


def test_merge_known_answers():
    census = census_table({NAIVE_B: ["Ms4a1", "Cd79a"], IGG_PLASMA: ["Jchain", "Mzb1"]})
    cellguide = literature([("human", B, ms.ALL_TISSUES, "MS4A1"), ("human", B, ms.ALL_TISSUES, "PAX5"),
                            ("human", PLASMA, ms.ALL_TISSUES, "XBP1"), ("human", PLASMA, ms.ALL_TISSUES, "MZB1"),
                            ("human", T, "blood", "CD3E"),          # listed for blood: brings T cell in
                            ("human", LIVER, ms.ALL_TISSUES, "ALB"),  # all tissues only: no new cell type
                            ("human", T, "lung", "CD2")])            # another tissue: not used
    cellmarker = literature([("mouse", NAIVE_B, "Peripheral blood", "Ighd"), ("human", NAIVE_B, "Blood", "TCL1A")],
                            source=ms.CELLMARKER)
    merged, summary = ms.merge_markers("mouse", "blood", census, [cellguide, cellmarker])
    sets = ms.marker_sets(merged)
    ontology = read_cell_ontology()
    naive, igg, t = (ontology[x]["name"] for x in (NAIVE_B, IGG_PLASMA, T))
    assert set(sets) == {naive, igg, t}
    # Census genes first in their order; naive B cell has its own CellMarker list (mouse, "peripheral blood" =
    # blood), so it does NOT take B cell's CellGuide list; the human CellMarker row is another species: left out.
    assert sets[naive] == ("Ms4a1", "Cd79a", "Ighd")
    # IgG plasma cell has no list of its own: takes plasma cell's (closest broader listed type); MZB1 joins Mzb1.
    assert sets[igg] == ("Jchain", "Mzb1", "XBP1")
    row = merged[(merged["cell_type"] == igg) & (merged["gene"] == "Mzb1")].iloc[0]
    assert row["sources"] == f"{ms.CENSUS}; {ms.CELLGUIDE}" and row["n_sources"] == 2 and row["via"] == "plasma cell"
    assert sets[t] == ("CD3E",)
    assert summary["added_from_literature"] == [t] and summary["from_census"] == 2
    assert summary["used_across_species"] == [ms.CELLGUIDE]  # human lists used for mouse
    assert summary["via_broader_type"] == {igg: "plasma cell"}
    assert summary["contributed"][ms.CELLMARKER] == {"genes": 1, "only_this_source": 1, "cell_types": 1}


def test_merge_without_census_and_without_literature():
    cellguide = literature([("human", T, "lung", "CD3E"), ("human", T, ms.ALL_TISSUES, "CD2")])
    merged, summary = ms.merge_markers("human", "lung", None, [cellguide])
    assert ms.marker_sets(merged) == {"T cell": ("CD2", "CD3E")} and summary["from_census"] == 0
    census = census_table({NAIVE_B: ["MS4A1"]})
    merged, summary = ms.merge_markers("human", "blood", census, [])
    assert ms.marker_sets(merged) == {"naive B cell": ("MS4A1",)} and list(summary["contributed"]) == [ms.CENSUS]


@pytest.mark.parametrize("species, tissue", [("human", "blood"), ("mouse", "brain")])
def test_real_merge_keeps_every_source(cellguide_file, species, tissue):
    from scrna_analysis import census_markers as cm
    census = cm.load_marker_table(cm.table_path(species, tissue, cm.CensusMarkerParams.release))
    cellguide = ms.read_cellguide(cellguide_file)
    merged, summary = ms.merge_markers(species, tissue, census, [cellguide])
    sets = ms.marker_sets(merged)
    for cell_type, genes in census[0].items():  # every Census gene kept, first and in Census's order
        assert sets[cell_type][:len(genes)] == genes
    # Every CellGuide gene of a tested cell type (this tissue or all tissues) is in that cell type's list.
    names = {r.ontology_id: r.cell_type for r in merged.itertuples()}
    rows = cellguide[0][cellguide[0]["tissue"].isin([tissue, ms.ALL_TISSUES]) & cellguide[0]["ontology_id"].isin(names)]
    keys = set(zip(merged["ontology_id"], merged["gene"].str.upper()))
    assert all((r.ontology_id, r.gene.upper()) in keys for r in rows.itertuples())
    assert (merged["n_sources"] == merged["sources"].str.split("; ").map(len)).all()
    assert not merged["cell_type"].str.startswith("obsolete").any()
    assert merged.duplicated(["ontology_id"] + ["gene"]).sum() == 0
    if species == "human":  # Census's "IgG plasma cell" gets the literature's plasma cell genes
        assert {"MZB1", "XBP1", "PRDM1", "SDC1"} <= set(sets["IgG plasma cell"])
        assert summary["via_broader_type"]["IgG plasma cell"] == "plasma cell"
    else:
        assert summary["used_across_species"] == [ms.CELLGUIDE]
