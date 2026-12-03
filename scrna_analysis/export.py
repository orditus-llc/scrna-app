"""The analyzed data as one AnnData file (.h5ad) that other tools can open.

One object with everything computed so far, laid out for reuse (Scanpy, CELLxGENE, Galaxy):

- cells: those kept after QC; genes: all genes kept after QC (not only the highly variable ones)
- `X`: log-normalized values (what Scanpy kept in `adata.raw`); `layers["counts"]`: raw counts
  of the same cells and genes (the Filter checkpoint). For already-normalized input (the answer to
  "What's in the file?"), `X` holds the supplied values (log-transformed here if they weren't) and
  there is no counts layer; `uns["orditus"]["export"]["input_values"]` says so.
- `var["highly_variable"]` and the dispersion columns; `obs`: QC metrics, the clusters, the
  predicted cell types, and the analyst's reviewed labels in their own column
- `obsm` (PCA, UMAP), `obsp` (neighbor graph) and Scanpy's own `uns` entries (marker genes,
  PCA variance, settings of each tool)
- `varm["PCs"]`: each gene's weight on each principal component (0 for genes that weren't highly
  variable, as Scanpy saves it); `uns["<column>_colors"]`: the app's colors for the clusters, cell
  types, your labels, samples and conditions, in Scanpy's convention, so `sc.pl.umap` shows them
- `uns["orditus"]`: the full record (settings, seeds, versions, history, review) plus what the
  export contains, as JSON text

Steps that aren't up to date are left out. Nothing is computed here: every value comes from the
run's checkpoints, so the file holds exactly what the app showed.
"""

from __future__ import annotations

import json
from datetime import datetime, timezone
from typing import TYPE_CHECKING

import anndata as ad
import numpy as np

import pandas as pd

from scrna_analysis import colors, consensus, review
from scrna_analysis.clustering import _label_sort_key

if TYPE_CHECKING:  # only for type hints (pipeline imports nothing from here)
    from scrna_analysis.pipeline import AnalysisRun

# The later stages in order; the export is built from the latest one that is up to date.
EXPORT_STAGES = ("preprocess", "reduce_dimensions", "cluster", "markers", "annotate")
# Scanpy's own records kept in `uns` (whichever exist).
SCANPY_UNS_KEYS = ("log1p", "hvg", "pca", "neighbors", "umap", "leiden", "rank_genes_groups",
                   "cell_type_prediction")


class ExportError(ValueError):
    """The analysis can't be exported yet. The message says why."""


def _included(run: AnalysisRun) -> list[str]:
    """The stages whose results go into the file: from Preprocessing, up to date, without gaps."""
    status = run.status()
    if status["preprocess"] != "done":
        raise ExportError("Run Preprocessing first: the file holds the normalized data.")
    included = []
    for stage in EXPORT_STAGES:
        if status[stage] != "done":
            break
        included.append(stage)
    return included


def contents(run: AnalysisRun) -> list[dict[str, str]]:
    """What the exported file holds, in words, read from the same checkpoints `analyzed_anndata` uses
    but without building the file (it would copy large matrices). A test keeps the two the same.
    One entry per part: {part, name (where in the AnnData), what}."""
    included = _included(run)
    base = run.result(included[-1])
    n_cells, n_genes = base.n_obs, base.raw.n_vars
    values = ("the supplied normalized values" if run.normalized_input else "log-normalized values")
    obs = list(base.obs.columns) + ([review.REVIEWED_KEY] if run.review and "cluster" in included else [])
    out = [{"part": "Main matrix", "name": "X", "what": f"{values[:1].upper() + values[1:]}, {n_cells:,} cells × {n_genes:,} genes"}]
    if not run.normalized_input:
        out.append({"part": "Layer", "name": "layers['counts']", "what": "raw counts of the same cells and genes"})
    out.append({"part": "Cell columns", "name": "obs", "what": ", ".join(obs)})
    out.append({"part": "Gene columns", "name": "var", "what": ", ".join(base.raw.var.columns) or "gene names only"})
    if base.obsm:
        out.append({"part": "Cell coordinates", "name": "obsm", "what": ", ".join(
            f"{k} ({np.asarray(v).shape[1]} dimensions)" for k, v in base.obsm.items())})
    if base.obsp:
        out.append({"part": "Neighbor graph", "name": "obsp", "what": ", ".join(base.obsp.keys())})
    if "reduce_dimensions" in included:
        out.append({"part": "Gene weights", "name": "varm['PCs']", "what": (
            f"each gene's weight on each of the {base.varm['PCs'].shape[1]} principal components "
            "(0 for genes that weren't highly variable)")})
    colored = _colored_columns(run, included, obs)
    if colored:
        out.append({"part": "Colors", "name": "uns", "what": ", ".join(f"{c}_colors" for c in colored)})
    results = [k for k in SCANPY_UNS_KEYS if k in base.uns]
    out.append({"part": "Results and record", "name": "uns", "what": ", ".join(results + [
        "orditus (settings, seeds, package versions, run log" + (", your review)" if run.review else ")")])})
    return out


def _colored_columns(run: AnalysisRun, included: list[str], obs: list[str]) -> list[str]:
    """The cell columns that get the app's colors (in this order), as `add_colors` colors them."""
    wanted = []
    if "cluster" in included and "leiden" in obs:
        wanted.append("leiden")
        if "annotate" in included and "cell_type_predicted" in obs:
            wanted.append("cell_type_predicted")
        if run.review and review.REVIEWED_KEY in obs:
            wanted.append(review.REVIEWED_KEY)
    wanted += [c for c in ("sample", "condition") if c in obs]
    return wanted


def analyzed_anndata(run: AnalysisRun) -> ad.AnnData:
    """The analysis so far as one AnnData (module docstring). Needs Preprocessing to be up to
    date (the file holds normalized values). Doesn't change the run."""
    included = _included(run)
    base = run.result(included[-1])
    raw_counts = not run.normalized_input  # normalized input: there are no raw counts to include
    counts = run.result("filter")
    if list(base.raw.var_names) != list(counts.var_names) or list(base.obs_names) != list(counts.obs_names):
        raise ExportError("The normalized data and the raw counts don't line up; re-run the steps from Filtering.")

    out = ad.AnnData(X=base.raw.X.copy(), obs=base.obs.copy(), var=base.raw.var.copy())
    if raw_counts:
        out.layers["counts"] = counts.X.copy()
    for key, value in base.obsm.items():
        out.obsm[key] = np.asarray(value).copy()
    for key, value in base.obsp.items():
        out.obsp[key] = value.copy()
    for key in SCANPY_UNS_KEYS:
        if key in base.uns:
            out.uns[key] = base.uns[key]

    reviewed = run.review if "cluster" in included else {}
    if reviewed:
        out.obs[review.REVIEWED_KEY] = run.reviewed_labels()
    if "reduce_dimensions" in included:
        out.varm["PCs"] = gene_weights(base, out.var_names)
    colored = add_colors(out, run, included)

    out.uns["orditus"] = json.dumps({
        **run.record(),
        "export": {
            "exported_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "steps_included": included,
            "X": ("the supplied normalized values (log-transformed"
                  + (" here" if (run.values_choice or {}).get("logged") is False else ", as supplied")
                  + "), all genes; Quality Control was skipped" if not raw_counts
                  else "log-normalized values, all genes kept after QC"),
            # What was analyzed: {values: "raw" | "normalized", where in the uploaded file, kind, logged}.
            "input_values": run.values_choice,
            "layers": ({"counts": "raw counts of the same cells and genes"} if raw_counts else {}),
            "obs_columns": {"clusters": "leiden" if "cluster" in included else None,
                            # The final label per cluster (both checks combined, or "Unknown"), and the marker
                            # check's own label.
                            "predicted_cell_types": "cell_type_predicted" if "annotate" in included else None,
                            "marker_check": "cell_type_marker_check" if "cell_type_marker_check" in out.obs else None,
                            "reviewed_labels": review.REVIEWED_KEY if reviewed else None,
                            # Several samples only: which sample and condition each cell came from, and
                            # how mixed its neighbors are across batches (0-1).
                            "sample": "sample" if "sample" in out.obs else None,
                            "condition": "condition" if "condition" in out.obs else None,
                            "sample_mixing": "sample_mixing" if "sample_mixing" in out.obs else None,
                            # CellTypist's second opinion: its cluster's majority answer, and the cell's own.
                            "celltypist_majority": "celltypist_majority" if "celltypist_majority" in out.obs else None,
                            "celltypist_cell": "celltypist_cell" if "celltypist_cell" in out.obs else None},
            "obsm": {"X_pca_harmony": "Harmony-corrected PCA, used for the neighbor graph, clusters and UMAP"
                     if "X_pca_harmony" in out.obsm else None},
            "varm": {"PCs": "each gene's weight on each principal component (0 = not a highly variable gene)"
                     if "PCs" in out.varm else None},
            # uns entries holding the app's colors, one per colored cell column (Scanpy's convention).
            "colors": [f"{c}_colors" for c in colored],
        },
    })
    return out


def gene_weights(base: ad.AnnData, genes: pd.Index) -> np.ndarray:
    """PCA gene weights (genes × PCs) for every exported gene: the weights of the highly variable genes
    PCA was run on, 0 for the others (Scanpy's convention when PCA uses only the highly variable genes)."""
    weights = np.zeros((len(genes), base.varm["PCs"].shape[1]), dtype=np.float32)
    position = genes.get_indexer(base.var_names)
    if (position < 0).any():
        raise ExportError("The PCA genes aren't all in the exported genes; re-run the steps from Preprocessing.")
    weights[position] = np.asarray(base.varm["PCs"], dtype=np.float32)
    return weights


def add_colors(out: ad.AnnData, run: AnalysisRun, included: list[str]) -> list[str]:
    """Scanpy's `uns["<column>_colors"]` with the app's colors (`colors.py`); returns the columns colored.
    Clusters: rainbow in cluster order; cell types and your labels: their first cluster's color (Unknown /
    Not reviewed grey); samples: rainbow in load order; conditions: rainbow in name order (as the page)."""
    done = []

    def put(column: str, by_name: dict[str, str]) -> None:
        if column not in out.obs:
            return
        if not isinstance(out.obs[column].dtype, pd.CategoricalDtype):
            out.obs[column] = out.obs[column].astype(str).astype("category")
        out.uns[f"{column}_colors"] = colors.colors_for_categories(out.obs[column].cat.categories, by_name)
        done.append(column)

    if "cluster" in included and "leiden" in out.obs:
        order = sorted(out.obs["leiden"].astype(str).unique(), key=_label_sort_key)
        cluster_colors = colors.group_colors(order)
        put("leiden", cluster_colors)
        if "annotate" in included:
            final = run.stage_result("annotate").details["final"]
            predicted = dict(zip(final["cluster"].astype(str), final["final_label"]))
            put("cell_type_predicted", colors.label_colors(predicted, order, cluster_colors, [consensus.UNKNOWN]))
        if run.review:
            mine = {c: r.label for c, r in run.review.items()}
            put(review.REVIEWED_KEY, colors.label_colors(mine, order, cluster_colors, [review.NOT_REVIEWED]))
    if "sample" in out.obs:
        put("sample", colors.group_colors(out.obs["sample"].astype("category").cat.categories))
    if "condition" in out.obs:
        put("condition", colors.group_colors(sorted(out.obs["condition"].astype(str).unique())))
    return done
