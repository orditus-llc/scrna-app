"""Compare the candidates: for a cluster the two checks don't settle, the cell types it could be,
each with its well-known defining genes and how those genes look in this cluster, next to the
cluster's own top marker genes. Evidence for the analyst's review only: nothing here changes a label.

Candidates (at most `MAX_CANDIDATES`): the marker check's best match and its runner-up, and
CellTypist's answer as its broad cell type ("B cells" -> B cell). Each candidate has a Cell Ontology
term, so its defining genes can be looked up.

Defining genes: the published (CellGuide canonical) marker genes for the candidate's cell type, for
this tissue or all tissues; a cell type without a list of its own uses its closest broader type's (as
the merged marker table does, `marker_sources.merge_markers`). Ribosomal and mitochondrial genes are
left out. Order: genes listed for more tissues first (the most widely used), then genes no other
candidate lists, then by name; genes another candidate also lists are marked `shared`. Only genes in the
data are shown.

A gene is "high in this cluster" when it is among the cluster's top marker genes (the same top-N list
the marker check tests, `EnrichmentParams.top_n_genes`). A candidate is "favored" when it has at least
`FAVOR_MARGIN` more such genes than every candidate it isn't related to in the Cell Ontology, and at least
half of its genes shown (the app's own rule, 2026-12-02; wording only). Related candidates (immature B cell
and B cell) aren't weighed against each other: they are the same answer at different levels of detail.
"""

from __future__ import annotations

from dataclasses import dataclass

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from scrna_analysis import broad_types, census_markers, marker_sources
from scrna_analysis.markers import marker_table

MAX_CANDIDATES = 3
GENES_PER_CANDIDATE = 6  # analyst, 2026-12-02
TOP_GENES_SHOWN = 10  # the cluster's own top marker genes shown beside them
FAVOR_MARGIN = 2  # the app's own rule (see module docstring)


@dataclass(frozen=True)
class Candidate:
    name: str  # as the check names it ("IgG plasma cell", "B cells")
    term: str | None  # Cell Ontology ID (None: can't be looked up)
    cell_type: str | None  # the ontology's name for `term` ("B cell")
    source: str  # "marker check", "marker check runner-up", "CellTypist"


def candidates_for(cluster_row: dict, final_row: dict, terms: dict[str, str],
                   ontology: dict[str, dict]) -> list[Candidate]:
    """The cell types a cluster could be: the marker check's best match and runner-up (or, for a tie named by
    its shared type, that type and the best), and CellTypist's answer as its broad type. Duplicates dropped."""
    by_name = {v["name"]: k for k, v in ontology.items()}
    out: list[Candidate] = []

    def add(name, source, term=None):
        if not name:
            return
        term = term or terms.get(name) or by_name.get(name)
        if any((term and c.term == term) or c.name == name for c in out):
            return
        out.append(Candidate(name, term, ontology[term]["name"] if term in ontology else None, source))

    if cluster_row.get("status") == "shared_type":
        add(cluster_row.get("predicted_label"), "marker check")
    add(cluster_row.get("best_candidate"), "marker check" if cluster_row.get("status") != "shared_type"
        else "marker check (tied)")
    add(cluster_row.get("second_candidate"), "marker check runner-up")
    label, broad = final_row.get("celltypist_label"), final_row.get("celltypist_broad_type")
    if label and broad in broad_types.BROAD_TYPES:
        term = broad_types.BROAD_TYPES[broad][0]
        if not any(c.term == term for c in out):
            out.append(Candidate(label, term, ontology[term]["name"] if term in ontology else broad, "CellTypist"))
    return out[:MAX_CANDIDATES]


def published_genes(literature: pd.DataFrame | None, term: str | None, tissue: str,
                    ontology: dict[str, dict], excluded_genes: str | None = None) -> tuple[list[str], str, dict[str, int]]:
    """A cell type's published defining genes for this tissue (or all tissues), its closest broader listed
    type's when it has none: (genes, the type they are listed for ("" = its own), gene -> number of tissues
    listing it for that type). Empty when there's no list."""
    if literature is None or term is None or literature.empty:
        return [], "", {}
    lit = literature
    if excluded_genes:
        lit = lit[~lit["gene"].astype(str).str.fullmatch(excluded_genes, case=False)]
    here = lit[lit["tissue"].isin([tissue.lower(), marker_sources.ALL_TISSUES])]
    listed = set(here["ontology_id"])
    use = [term] if term in listed else marker_sources._nearest_listed(ontology, term, listed)
    if not use:
        return [], "", {}
    rows = here[here["ontology_id"].isin(use)]
    widely = lit[lit["ontology_id"].isin(use)].groupby("gene")["tissue"].nunique().to_dict()
    via = "" if use == [term] else ", ".join(ontology[t]["name"] for t in use)
    return sorted(set(rows["gene"])), via, widely


def _fractions(adata: ad.AnnData, genes: list[str], in_cluster: np.ndarray, use_raw: bool) -> tuple[np.ndarray, np.ndarray]:
    """Share of the cluster's cells and of the other cells with the gene detected (value above 0)."""
    source = adata.raw if use_raw and adata.raw is not None else adata
    x = source[:, genes].X if genes else None
    if x is None:
        return np.array([]), np.array([])
    detected = (x > 0)
    detected = detected.toarray() if sparse.issparse(detected) else np.asarray(detected)
    return detected[in_cluster].mean(axis=0), detected[~in_cluster].mean(axis=0)


def compare(adata: ad.AnnData, cluster: str, groupby: str, candidates: list[Candidate],
            literature: pd.DataFrame | None, tissue: str, ontology: dict[str, dict],
            marker_sets: dict[str, tuple[str, ...]] | None, top_n: int, use_raw: bool,
            excluded_genes: str | None = None, n_genes: int = GENES_PER_CANDIDATE) -> dict:
    """The comparison for one cluster (module docstring), as plain data for the page."""
    source = adata.raw if use_raw and adata.raw is not None else adata
    in_data = {g.upper(): g for g in source.var_names}
    ranked = marker_table(adata, group=cluster)
    rank_of = dict(zip(ranked["gene"], ranked["rank"]))
    lfc_of = dict(zip(ranked["gene"], ranked["logfoldchange"]))
    top = set(ranked.loc[ranked["rank"] <= top_n, "gene"])
    in_cluster = (adata.obs[groupby].astype(str) == str(cluster)).to_numpy()

    lists = {}
    for c in candidates:
        genes, via, widely = published_genes(literature, c.term, tissue, ontology, excluded_genes)
        lists[c.name] = ([in_data[g.upper()] for g in genes if g.upper() in in_data], via, widely,
                         sum(1 for g in genes if g.upper() not in in_data))

    shown: dict[str, list[str]] = {}
    for c in candidates:
        genes, _, widely, _ = lists[c.name]
        others = {g for o, (gs, *_rest) in lists.items() if o != c.name for g in gs}
        shown[c.name] = sorted(genes, key=lambda g: (-widely.get(g, widely.get(g.upper(), 0)), g in others, g))[:n_genes]

    top_cluster = list(ranked.loc[ranked["rank"] <= TOP_GENES_SHOWN, "gene"])
    needed = sorted({g for gs in shown.values() for g in gs} | set(top_cluster))
    frac_in, frac_out = _fractions(adata, needed, in_cluster, use_raw)
    frac = {g: (float(a), float(b)) for g, a, b in zip(needed, frac_in, frac_out)}

    def gene_row(g: str) -> dict:
        lfc = lfc_of.get(g)
        return {"gene": g, "frac_in_cluster": frac[g][0], "frac_in_rest": frac[g][1],
                "log_fold_change": None if lfc is None or pd.isna(lfc) else float(lfc),
                "rank": int(rank_of[g]) if g in rank_of else None, "in_top": g in top}

    rows = []
    for c in candidates:
        genes, via, _, missing = lists[c.name]
        others = {g for o, (gs, *_rest) in lists.items() if o != c.name for g in gs}
        listed = [{**gene_row(g), "shared": g in others} for g in shown[c.name]]
        rows.append({"name": c.name, "term": c.term, "cell_type": c.cell_type, "source": c.source, "via": via,
                     "genes": listed, "n_in_top": sum(r["in_top"] for r in listed), "n_shown": len(listed),
                     "n_not_in_data": missing})
    # Which candidates list each of the cluster's own top genes (published list or the marker check's list).
    full = {c.name: {g.upper() for g in lists[c.name][0]}
            | {g.upper() for g in (marker_sets or {}).get(c.name, ())} for c in candidates}
    own = [{**gene_row(g), "listed_by": [c.name for c in candidates if g.upper() in full[c.name]]} for g in top_cluster]
    best, over = favored(rows, ontology)
    return {"cluster": str(cluster), "candidates": rows, "top_genes": own, "top_n": top_n,
            "favored": best, "favored_over": over}


def favored(rows: list[dict], ontology: dict[str, dict]) -> tuple[str | None, list[str]]:
    """The candidate the genes favor and the unrelated candidates it is favored over (module docstring), or
    (None, []) when they don't clearly favor one."""
    scored = [r for r in rows if r["n_shown"]]

    def related(a: dict, b: dict) -> bool:
        return bool(a["term"] and b["term"]) and census_markers.related(ontology, a["term"], b["term"])

    for best in sorted(scored, key=lambda r: -r["n_in_top"]):
        rivals = [r for r in scored if r is not best and not related(best, r)]
        if (rivals and best["n_in_top"] * 2 >= best["n_shown"]
                and all(best["n_in_top"] >= r["n_in_top"] + FAVOR_MARGIN for r in rivals)):
            return best["name"], [r["name"] for r in rivals]
        break  # only the candidate with the most genes high can be favored
    return None, []
