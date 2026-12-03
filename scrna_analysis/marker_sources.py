"""Marker genes from published, literature-based sources, read into one layout so they can be
merged with the Census marker tables (built from data) into one table per species and tissue.

Two sources:

- **CellGuide canonical markers** (CZ CELLxGENE Discover; lists from the HuBMAP ASCT+B tables):
  a few well-known genes per cell type, some for all tissues and some for one tissue. Already
  labeled with Cell Ontology IDs. Human gene symbols only. Downloaded by
  `scripts/download_cellguide_markers.py`.
- **CellMarker 2.0** (Hu et al. 2023): markers collected from papers, human and mouse. Its server
  refuses scripted downloads, so the analyst downloads the Excel file once in a browser into
  `data/markers/cellmarker/`. Only rows about normal cells are kept (it also lists cancer cells).
  Its cell types carry Cell Ontology IDs only partly; the others are matched by name (the term's
  name or an exact synonym), and rows that match nothing are reported, never guessed.

Every source becomes rows of `MARKER_COLUMNS`: source, species, ontology_id, cell_type (the Cell
Ontology's name), tissue (lower case; `ALL_TISSUES` for markers that apply everywhere), gene,
support (how many entries back the gene: papers for CellMarker) and source_name (the source's own
cell type name). Nothing here decides which genes a cell type gets; that is the merge (next step).
"""

from __future__ import annotations

import gzip
import hashlib
import json
import re
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from scrna_analysis.census_markers import ONTOLOGY_FILE, read_cell_ontology

MARKERS_DIR = Path(__file__).resolve().parent.parent / "data" / "markers"
CELLGUIDE_DIR = MARKERS_DIR / "cellguide"
CELLMARKER_DIR = MARKERS_DIR / "cellmarker"

CELLGUIDE = "CellGuide canonical markers"
CELLMARKER = "CellMarker 2.0"
CITATIONS = {
    CELLGUIDE: ("CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling "
                "of aggregated data. Nucleic Acids Research 53(D1):D886 (2025); canonical markers from the HuBMAP "
                "ASCT+B tables (Börner et al., Nature Cell Biology 2021)."),
    CELLMARKER: ("Hu C, et al. CellMarker 2.0: an updated database of manually curated cell markers in human/mouse "
                 "and web tools based on scRNA-seq data. Nucleic Acids Research 51(D1):D870 (2023)."),
}

MARKER_COLUMNS = ["source", "species", "ontology_id", "cell_type", "tissue", "gene", "support", "source_name"]
CELLGUIDE_COLUMNS = ["ontology_id", "cell_type", "tissue", "gene", "gene_name", "publication"]
ALL_TISSUES = "all tissues"
CELLGUIDE_ALL_TISSUES = "All Tissues"

# CellMarker 2.0's columns (headers compared in lower case). Its "cell_type" column says "Normal cell"
# or "Cancer cell"; the cell type itself is "cell_name".
CELLMARKER_REQUIRED = ("species", "cell_type", "cell_name", "tissue_class", "symbol")
CELLMARKER_NORMAL = "normal cell"
CELLMARKER_SPECIES = {"human": "human", "mouse": "mouse"}
CELLMARKER_FILES = (".xlsx", ".csv", ".tsv")


class MarkerSourceError(ValueError):
    """A marker source can't be read. The message says why."""


# --- Cell type names -> Cell Ontology IDs --------------------------------------------------------

def tidy(text: str) -> str:
    """Lower case, underscores and hyphens as spaces, plural words made singular."""
    text = re.sub(r"[_\s]+", " ", str(text).strip().lower())
    words = [w[:-1] if len(w) > 3 and w.endswith("s") and not w.endswith("ss") else w for w in text.split(" ")]
    return " ".join(words)


def ontology_names(path: str | Path = ONTOLOGY_FILE) -> dict[str, str]:
    """Tidied term name or exact synonym -> Cell Ontology ID (only names that point to one term)."""
    names: dict[str, set[str]] = {}
    term = None
    for line in Path(path).read_text().splitlines():
        if line == "[Term]":
            term = None
        elif line.startswith("id: CL:"):
            term = line[4:].strip()
        elif term and line.startswith("name: "):
            names.setdefault(tidy(line[6:]), set()).add(term)
        elif term and line.startswith("synonym: ") and " EXACT" in line:
            names.setdefault(tidy(line.split('"')[1]), set()).add(term)
    return {name: next(iter(ids)) for name, ids in names.items() if len(ids) == 1}


def term_for_name(name: str, names: dict[str, str]) -> str | None:
    """The Cell Ontology ID whose name or exact synonym is `name` ("B cells", "B" + " cell"), or None."""
    key = tidy(name)
    for candidate in (key, f"{key} cell"):
        if candidate in names:
            return names[candidate]
    return None


def normalize_term(value) -> str | None:
    """"CL_0000236" / "CL:0000236" / " cl:0000236 " -> "CL:0000236"; anything else (empty, several IDs,
    other ontologies) -> None."""
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return None
    match = re.fullmatch(r"\s*CL[_:](\d{7})\s*", str(value), flags=re.IGNORECASE)
    return f"CL:{match.group(1)}" if match else None


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# --- CellGuide canonical markers ------------------------------------------------------------------

def cellguide_path(snapshot: str, folder: str | Path = CELLGUIDE_DIR) -> Path:
    return Path(folder) / str(snapshot) / "canonical_markers.tsv.gz"


def latest_cellguide(folder: str | Path = CELLGUIDE_DIR) -> Path | None:
    """The saved table of the newest snapshot (snapshot IDs grow over time), or None."""
    found = sorted((p for p in Path(folder).glob("*/canonical_markers.tsv.gz")),
                   key=lambda p: (len(p.parent.name), p.parent.name))
    return found[-1] if found else None


def save_cellguide(table: pd.DataFrame, provenance: dict, path: str | Path) -> dict:
    """Save the downloaded table (columns `CELLGUIDE_COLUMNS`) and its provenance next to it."""
    missing = [c for c in CELLGUIDE_COLUMNS if c not in table]
    if missing:
        raise MarkerSourceError(f"The CellGuide table is missing the columns {', '.join(missing)}.")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", newline="") as handle:
        table[CELLGUIDE_COLUMNS].to_csv(handle, sep="\t", index=False)
    provenance = {**provenance, "saved_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                  "table_file": path.name, "table_sha256": _sha256(path), "n_rows": int(len(table)),
                  "n_cell_types": int(table["ontology_id"].nunique())}
    path.with_name(path.name.replace(".tsv.gz", ".json")).write_text(json.dumps(provenance, indent=1))
    return provenance


def read_cellguide(path: str | Path | None = None, ontology_path: str | Path = ONTOLOGY_FILE) -> tuple[pd.DataFrame, dict]:
    """The saved CellGuide table in the common layout, and its provenance (with what was left out).
    The table's fingerprint is checked against the provenance, so a changed file is refused."""
    path = Path(path) if path else latest_cellguide()
    if path is None or not path.is_file():
        raise MarkerSourceError("CellGuide's canonical markers aren't downloaded. Run scripts/download_cellguide_markers.py.")
    provenance = json.loads(path.with_name(path.name.replace(".tsv.gz", ".json")).read_text())
    if _sha256(path) != provenance.get("table_sha256"):
        raise MarkerSourceError(f"{path.name} has changed since it was downloaded; download it again.")
    raw = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    ontology = read_cell_ontology(ontology_path)
    known = raw["ontology_id"].isin(list(ontology))
    report = {"rows_read": int(len(raw)), "terms_not_in_ontology": sorted(set(raw["ontology_id"][~known]))}
    raw = raw[known & (raw["gene"].str.strip() != "")]
    tissue = raw["tissue"].str.strip()
    out = pd.DataFrame({
        "source": CELLGUIDE, "species": "human", "ontology_id": raw["ontology_id"],
        "cell_type": raw["ontology_id"].map(lambda t: ontology[t]["name"]),
        "tissue": tissue.where(tissue != CELLGUIDE_ALL_TISSUES, ALL_TISSUES).str.lower(),
        "gene": raw["gene"].str.strip(), "source_name": raw["cell_type"]})
    table = _collapse(out, support=None)
    return table, {**provenance, "report": report}


# --- CellMarker 2.0 ---------------------------------------------------------------------------------

def cellmarker_files(folder: str | Path = CELLMARKER_DIR) -> list[Path]:
    """The CellMarker files the analyst saved (Excel, or a CSV/TSV copy), in name order."""
    folder = Path(folder)
    return sorted(p for p in folder.glob("*") if p.suffix.lower() in CELLMARKER_FILES) if folder.is_dir() else []


def _read_sheet(path: Path) -> pd.DataFrame:
    suffix = path.suffix.lower()
    if suffix not in CELLMARKER_FILES:
        raise MarkerSourceError(f"{path.name} isn't a CellMarker download (expected .xlsx, or a .csv/.tsv copy).")
    try:
        if suffix == ".xlsx":
            return pd.read_excel(path, dtype=str)
        return pd.read_csv(path, sep="," if suffix == ".csv" else "\t", dtype=str)
    except Exception as error:  # damaged or not a table
        raise MarkerSourceError(f"{path.name} couldn't be read as a table ({error}).") from None


def read_cellmarker(path: str | Path, ontology_path: str | Path = ONTOLOGY_FILE) -> tuple[pd.DataFrame, dict]:
    """A CellMarker 2.0 download in the common layout, and a report of what was kept and left out:
    rows about cancer cells, rows without an official gene symbol, other species, and cell types that
    match no Cell Ontology term (listed by name with their number of rows, for review)."""
    path = Path(path)
    sheet = _read_sheet(path)
    sheet.columns = [str(c).strip().lower() for c in sheet.columns]
    missing = [c for c in CELLMARKER_REQUIRED if c not in sheet]
    if missing:
        raise MarkerSourceError(f"{path.name} doesn't look like a CellMarker 2.0 download: no column "
                                f"{', '.join(missing)}.")
    clean = {c: sheet[c].fillna("").astype(str).str.strip() for c in sheet.columns}
    report: dict = {"file": path.name, "sha256": _sha256(path), "rows_read": int(len(sheet))}

    normal = clean["cell_type"].str.lower() == CELLMARKER_NORMAL
    species = clean["species"].str.lower().map(CELLMARKER_SPECIES)
    has_gene = clean["symbol"] != ""
    report["left_out"] = {"not_normal_cells": int((~normal).sum()),
                          "other_species": int((normal & species.isna()).sum()),
                          "no_gene_symbol": int((normal & species.notna() & ~has_gene).sum())}
    keep = normal & species.notna() & has_gene
    if not keep.any():
        raise MarkerSourceError(f"{path.name} has no rows about normal human or mouse cells with a gene symbol.")

    ontology = read_cell_ontology(ontology_path)
    names = ontology_names(ontology_path)
    given = clean.get("cellontology_id", pd.Series("", index=sheet.index)).map(normalize_term)
    given = given.where(given.isin(list(ontology)))
    by_name = {n: term_for_name(n, names) for n in clean["cell_name"][keep & given.isna()].unique()}
    term = given.fillna(clean["cell_name"].map(by_name))
    mapped = keep & term.notna()
    unmapped = Counter(clean["cell_name"][keep & term.isna()])
    report["mapped"] = {"by_ontology_id": int((keep & given.notna()).sum()),
                        "by_name": int((mapped & given.isna()).sum()),
                        "not_mapped": int(sum(unmapped.values()))}
    report["not_mapped_names"] = [{"name": n, "rows": k} for n, k in unmapped.most_common()]

    papers = clean.get("pmid")
    out = pd.DataFrame({
        "source": CELLMARKER, "species": species[mapped], "ontology_id": term[mapped],
        "cell_type": term[mapped].map(lambda t: ontology[t]["name"]),
        "tissue": clean["tissue_class"][mapped].str.lower(), "gene": clean["symbol"][mapped],
        "source_name": clean["cell_name"][mapped],
        "paper": papers[mapped] if papers is not None else pd.Series(range(int(mapped.sum())), index=term[mapped].index)})
    table = _collapse(out, support="paper")
    report["kept_rows"] = int(mapped.sum())
    return table, {"source": CELLMARKER, "citation": CITATIONS[CELLMARKER],
                   "read_at": datetime.now(timezone.utc).isoformat(timespec="seconds"), "report": report}


def _collapse(rows: pd.DataFrame, support: str | None) -> pd.DataFrame:
    """One row per source, species, cell type, tissue and gene. `support` counts the distinct values of
    that column (papers); without it, the rows. Several source names for one term are joined."""
    keys = ["source", "species", "ontology_id", "cell_type", "tissue", "gene"]
    if rows.empty:
        return pd.DataFrame(columns=MARKER_COLUMNS)
    grouped = rows.groupby(keys, sort=True)
    table = grouped.agg(
        support=(support, "nunique") if support else ("gene", "size"),
        source_name=("source_name", lambda s: "; ".join(sorted(set(s))))).reset_index()
    table["support"] = table["support"].astype(int)
    return table[MARKER_COLUMNS]


# --- Merging the sources into one table per species and tissue -------------------------------------
#
# The app's own rules (2026-12-01):
# - The cell types are those Census found in the tissue's cells, plus cell types a literature source lists
#   for that tissue specifically. Markers listed for "all tissues" only add genes to those cell types; they
#   never bring in a cell type of their own (otherwise every tissue would test hundreds of unrelated types).
# - A cell type's genes = its Census genes (best first) + every literature gene for it, from any source.
#   A cell type without a literature list of its own takes the list of its closest broader type that has one
#   (Census's "IgG plasma cell" takes "plasma cell"'s), recorded in `via`.
# - Literature listed for another species is used only for the sources in `CROSS_SPECIES` (CellGuide lists
#   human genes only); genes are compared ignoring case, so a human GFAP joins a mouse Gfap.
# - Obsolete Cell Ontology terms are left out (reported).

CENSUS = "CELLxGENE Census"
CROSS_SPECIES = (CELLGUIDE,)
TISSUE_ALIASES = {"peripheral blood": "blood"}  # source tissue name -> Census tissue (app's own mapping)
MERGED_COLUMNS = ["ontology_id", "cell_type", "gene", "sources", "n_sources", "census_rank", "via"]


def census_rows(sets: dict[str, tuple[str, ...]], provenance: dict) -> pd.DataFrame:
    """A loaded Census marker table (`census_markers.load_marker_table`) as rows with each gene's rank."""
    terms = {t["cell_type"]: t["ontology_id"] for t in provenance.get("cell_types", [])}
    rows = [{"ontology_id": terms[cell_type], "cell_type": cell_type, "gene": gene, "census_rank": rank}
            for cell_type, genes in sets.items() if cell_type in terms for rank, gene in enumerate(genes, start=1)]
    return pd.DataFrame(rows, columns=["ontology_id", "cell_type", "gene", "census_rank"])


def _tissue_of(name: str) -> str:
    name = str(name).strip().lower()
    return TISSUE_ALIASES.get(name, name)


def _nearest_listed(ontology: dict[str, dict], term: str, listed: set[str]) -> list[str]:
    """The closest broader terms of `term` that have a literature list (all of them at the shortest distance)."""
    level, seen = set(ontology.get(term, {}).get("parents", ())), set()
    while level:
        found = sorted(level & listed)
        if found:
            return found
        seen |= level
        level = {p for t in level for p in ontology.get(t, {}).get("parents", ())} - seen
    return []


def merge_markers(species: str, tissue: str, census: tuple[dict, dict] | None,
                  literature: list[tuple[pd.DataFrame, dict]],
                  ontology_path: str | Path = ONTOLOGY_FILE, ontology: dict[str, dict] | None = None,
                  excluded_genes: str | None = None, add_cell_types: bool = True) -> tuple[pd.DataFrame, dict]:
    """One marker table for a species and Census tissue (rules above). Returns the rows
    (`MERGED_COLUMNS`: one per cell type and gene, with the sources that list it) and a summary of what
    each source contributed. `census` is a loaded Census table or None (no table for this tissue);
    `literature` holds read sources (`read_cellguide`, `read_cellmarker`). `add_cell_types` False: where
    Census has a table, literature lists only add genes to its cell types. `excluded_genes`: a regular
    expression (full name, case ignored) of genes left out of the literature lists, as the Census lists
    leave them out when built (`CensusMarkerParams.excluded_genes`)."""
    ontology = ontology if ontology is not None else read_cell_ontology(ontology_path)
    tissue = tissue.strip().lower()
    base = census_rows(*census) if census else pd.DataFrame(columns=["ontology_id", "cell_type", "gene", "census_rank"])

    lit = pd.concat([t for t, _ in literature], ignore_index=True) if literature else pd.DataFrame(columns=MARKER_COLUMNS)
    same_species = (lit["species"] == species) | lit["source"].isin(CROSS_SPECIES)
    lit_tissue = lit["tissue"].map(_tissue_of)
    lit = lit[same_species & ((lit_tissue == tissue) | (lit_tissue == ALL_TISSUES))].assign(tissue=lit_tissue)
    obsolete = sorted({t for t in set(lit["ontology_id"]) | set(base["ontology_id"])
                       if str(ontology.get(t, {}).get("name") or "").startswith("obsolete")})
    lit = lit[~lit["ontology_id"].isin(obsolete)]
    n_excluded = 0
    if excluded_genes:
        dropped = lit["gene"].astype(str).str.fullmatch(excluded_genes, case=False)
        n_excluded = int(dropped.sum())
        lit = lit[~dropped]
    base = base[~base["ontology_id"].isin(obsolete)]

    # Which cell types are tested: Census's, plus those a literature source lists for this tissue.
    names = dict(zip(base["ontology_id"], base["cell_type"]))
    added = {}
    for row in lit[(lit["tissue"] == tissue) & (add_cell_types or not names)].itertuples():
        if row.ontology_id not in names and row.ontology_id not in added:
            added[row.ontology_id] = row.cell_type
    types = {**names, **added}

    # Each cell type's literature genes: its own, else its closest broader listed type's.
    listed = set(lit["ontology_id"])
    pieces = []
    for term in types:
        sources_of = [term] if term in listed else _nearest_listed(ontology, term, listed)
        for via in sources_of:
            part = lit[lit["ontology_id"] == via]
            pieces.append(pd.DataFrame({"ontology_id": term, "gene": part["gene"].values, "source": part["source"].values,
                                        "via": "" if via == term else ontology[via]["name"]}))
    from_lit = pd.concat(pieces, ignore_index=True) if pieces else pd.DataFrame(columns=["ontology_id", "gene", "source", "via"])
    from_census = base.assign(source=CENSUS, via="")[["ontology_id", "gene", "source", "via", "census_rank"]]
    rows = pd.concat([from_census, from_lit.assign(census_rank=pd.NA)], ignore_index=True)
    rows["key"] = rows["gene"].str.upper()
    # The spelling shown: Census's (the species' own) when it has the gene, else the first source's.
    rows = rows.sort_values(["ontology_id", "key", "census_rank"], na_position="last", kind="stable")
    merged = rows.groupby(["ontology_id", "key"], sort=False).agg(
        gene=("gene", "first"), sources=("source", lambda s: "; ".join(sorted(set(s), key=_source_order))),
        census_rank=("census_rank", "min"), via=("via", lambda s: "; ".join(sorted({v for v in s if v})))).reset_index()
    merged["n_sources"] = merged["sources"].str.count("; ") + 1
    merged["cell_type"] = merged["ontology_id"].map(types)
    merged["census_rank"] = pd.to_numeric(merged["census_rank"]).astype("Int64")
    merged = merged.sort_values(["cell_type", "census_rank", "n_sources", "gene"],
                                ascending=[True, True, False, True], na_position="last", kind="stable")
    merged = merged[MERGED_COLUMNS].reset_index(drop=True)

    contributed = {}
    for source in [CENSUS] + sorted(set(lit["source"]), key=_source_order):
        has = merged["sources"].str.split("; ").map(lambda s: source in s)
        contributed[source] = {"genes": int(has.sum()), "only_this_source": int((has & (merged["n_sources"] == 1)).sum()),
                               "cell_types": int(merged.loc[has, "ontology_id"].nunique())}
    summary = {
        "species": species, "tissue": tissue, "n_cell_types": int(merged["ontology_id"].nunique()),
        "n_rows": int(len(merged)), "from_census": len(names),
        "added_from_literature": sorted(added.values()), "obsolete_left_out": obsolete,
        "literature_genes_excluded": n_excluded,
        "via_broader_type": {types[t]: v for t, v in merged[merged["via"] != ""].groupby("ontology_id")["via"].first().items()},
        "used_across_species": sorted({s for s in lit["source"].unique()
                                       if (lit.loc[lit["source"] == s, "species"] != species).any()}),
        "contributed": contributed,
        "sources": ([{"name": CENSUS, **{k: census[1].get(k) for k in ("census_version", "table_file", "table_sha256")}}]
                    if census else [])
                   + [{"name": p.get("source"), **{k: p[k] for k in ("snapshot", "table_sha256", "files", "citation", "min_papers")
                                                   if k in p}}
                      for _, p in literature],
    }
    return merged, summary


def _source_order(name: str) -> tuple[int, str]:
    order = {CENSUS: 0, CELLGUIDE: 1, CELLMARKER: 2}
    return order.get(name, 9), name


def marker_sets(merged: pd.DataFrame) -> dict[str, tuple[str, ...]]:
    """Cell type -> genes (Census's best first, then literature genes listed by more sources first),
    the form the over-representation test takes."""
    return {cell_type: tuple(group["gene"]) for cell_type, group in merged.groupby("cell_type", sort=True)}


# --- Loading the chosen literature sources (for Cell Type Annotation) -------------------------------

LITERATURE = {"cellguide": CELLGUIDE, "cellmarker": CELLMARKER}  # setting value -> source name


def literature_status(cellguide_dir: str | Path = CELLGUIDE_DIR,
                      cellmarker_dir: str | Path = CELLMARKER_DIR) -> list[dict]:
    """The literature sources the page offers: key, name, whether it's downloaded, what is there."""
    guide = latest_cellguide(cellguide_dir)
    files = cellmarker_files(cellmarker_dir)
    return [
        {"key": "cellguide", "name": CELLGUIDE, "available": guide is not None,
         "detail": f"snapshot {guide.parent.name}" if guide else "not downloaded (scripts/download_cellguide_markers.py)",
         "citation": CITATIONS[CELLGUIDE]},
        {"key": "cellmarker", "name": CELLMARKER, "available": bool(files),
         "detail": ", ".join(p.name for p in files) if files else "not downloaded (save it from the CellMarker website)",
         "citation": CITATIONS[CELLMARKER]},
    ]


_LOADED: dict[tuple, tuple[pd.DataFrame, dict]] = {}  # (source, files and their sizes/times) -> read source


def _fingerprint(paths: list[Path]) -> tuple:
    return tuple((str(p), p.stat().st_size, p.stat().st_mtime_ns) for p in paths)


def min_support(table: pd.DataFrame, provenance: dict, min_papers: int) -> tuple[pd.DataFrame, dict]:
    """A CellMarker table keeping only genes reported by at least `min_papers` papers for the cell type and
    tissue (`support`); other sources unchanged. The rule is recorded in the provenance."""
    if provenance.get("source") != CELLMARKER or min_papers <= 1:
        return table, provenance
    kept = table[table["support"] >= min_papers]
    return kept, {**provenance, "min_papers": min_papers, "rows_kept": int(len(kept)), "rows_before": int(len(table))}


def load_literature(keys, cellguide_dir: str | Path = CELLGUIDE_DIR, cellmarker_dir: str | Path = CELLMARKER_DIR,
                    ontology_path: str | Path = ONTOLOGY_FILE) -> list[tuple[pd.DataFrame, dict]]:
    """The chosen sources, read (kept in memory until their files change; CellMarker's Excel files take a
    few seconds to read). A chosen source that isn't downloaded is refused, never skipped silently."""
    out = []
    for key in keys:
        if key not in LITERATURE:
            raise MarkerSourceError(f"Unknown marker source {key!r}.")
        if key == "cellguide":
            path = latest_cellguide(cellguide_dir)
            if path is None:
                raise MarkerSourceError("CellGuide's canonical markers aren't downloaded. Run "
                                        "scripts/download_cellguide_markers.py, or untick CellGuide.")
            paths = [path]
        else:
            paths = cellmarker_files(cellmarker_dir)
            if not paths:
                raise MarkerSourceError("CellMarker 2.0 isn't downloaded. Save its Excel files from the CellMarker "
                                        "website into data/markers/cellmarker/, or untick CellMarker.")
        cache_key = (key, str(ontology_path), _fingerprint(paths))
        if cache_key not in _LOADED:
            if key == "cellguide":
                _LOADED[cache_key] = read_cellguide(paths[0], ontology_path)
            else:
                parts = [read_cellmarker(p, ontology_path) for p in paths]
                table = pd.concat([t for t, _ in parts], ignore_index=True)
                info = {"source": CELLMARKER, "citation": CITATIONS[CELLMARKER],
                        "files": [{"file": i["report"]["file"], "sha256": i["report"]["sha256"]} for _, i in parts],
                        "reports": [i["report"] for _, i in parts]}
                _LOADED[cache_key] = (table, info)
        out.append(_LOADED[cache_key])
    return out
