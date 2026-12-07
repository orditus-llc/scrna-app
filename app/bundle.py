""""Download all": the analysis in one .zip (analyst, 2026-12-04; option a: no charts, which the browser draws
and each chart downloads on its own).

Inside: the analyzed .h5ad (`export.analyzed_anndata`), the run report (`report.run_report_html`), a README
saying what each file is, and every table as CSV, for the steps that are up to date:

- cells.csv: one row per cell kept after QC (barcode, sample/condition, QC values, cluster, suggested cell type,
  your label, UMAP position)
- marker_genes.csv: each cluster's top marker genes (Marker Genes' ranking)
- top_genes_per_pc.csv: the genes with the largest weights on the first principal components
- sample_mixing.csv: per cluster, how mixed its cells' neighbors are across samples (several samples)
- cell_types.csv: per cluster, the suggestion, its confidence, both checks' answers and your review
- cell_type_candidates.csv: every cluster × cell type tested by the marker check
- cell_shares.csv and gene_changes.csv: Compare Conditions (several samples with conditions)
- settings.csv and run_log.csv

Nothing is computed here: every value comes from the run's stored results, like the page shows them. CSVs are
written with a byte-order mark so Excel opens them with the right characters.
"""

from __future__ import annotations

import io
import tempfile
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

import payloads
import report
from scrna_analysis import dim_reduction as reduction_tools
from scrna_analysis import export as export_tools
from scrna_analysis import markers as marker_tools
from scrna_analysis import review as review_tools
from scrna_analysis.pipeline import AnalysisRun

MARKER_GENES_PER_CLUSTER = 100  # as many as the marker check compares by default
PCS = payloads.PCS_SHOWN
GENES_PER_PC_SIDE = payloads.TOP_GENES_PER_SIDE


def h5ad_bytes(run: AnalysisRun) -> bytes:
    """The analyzed AnnData as .h5ad (gzip-compressed), as the separate download writes it."""
    data = export_tools.analyzed_anndata(run)
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "analyzed.h5ad"
        data.write_h5ad(path, compression="gzip")
        return path.read_bytes()


def _csv(table: pd.DataFrame) -> bytes:
    return table.to_csv(index=False).encode("utf-8-sig")


def tables(run: AnalysisRun) -> dict[str, pd.DataFrame]:
    """Every table for the steps that are up to date (file name -> table)."""
    status = run.status()
    out: dict[str, pd.DataFrame] = {}
    latest = next((s for s in ("annotate", "markers", "cluster", "reduce_dimensions", "preprocess")
                   if status[s] == "done"), None)
    if latest:
        adata = run.result(latest)
        obs = adata.obs
        cells = pd.DataFrame({"barcode": obs.index.astype(str)})
        for column in ("sample", "condition", "n_genes_by_counts", "total_counts", "pct_counts_mt", "leiden",
                       "cell_type_predicted", "cell_type_marker_check", "celltypist_majority", "sample_mixing"):
            if column in obs:
                cells[column] = obs[column].to_numpy()
        if status["cluster"] == "done" and run.review:
            cells[review_tools.REVIEWED_KEY] = list(run.reviewed_labels())  # in the cells' order, as in the .h5ad
        if "X_umap" in adata.obsm:
            cells["umap_1"], cells["umap_2"] = adata.obsm["X_umap"][:, 0], adata.obsm["X_umap"][:, 1]
        out["cells.csv"] = cells

    if status["reduce_dimensions"] == "done":
        rows = []
        for pc in reduction_tools.top_genes_per_pc(run.result("reduce_dimensions"), GENES_PER_PC_SIDE, PCS):
            for side in ("positive", "negative"):
                rows += [{"pc": pc["pc"], "side": side, "rank": i + 1, "gene": g["gene"], "weight": g["weight"]}
                         for i, g in enumerate(pc[side])]
        out["top_genes_per_pc.csv"] = pd.DataFrame(rows)

    if status["cluster"] == "done":
        mixing = run.stage_result("cluster").summary.get("mixing")
        if mixing:
            out["sample_mixing.csv"] = pd.DataFrame(mixing)

    if status["markers"] == "done":
        out["marker_genes.csv"] = marker_tools.marker_table(run.result("markers"), n_top=MARKER_GENES_PER_CLUSTER)

    if status["annotate"] == "done":
        details = run.stage_result("annotate").details
        final = payloads.final_rows(details["final"], details["summary"].clusters)
        marker = details["summary"].clusters.set_index("cluster")
        rows = []
        for f in final:
            cluster = str(f["cluster"])
            m = marker.loc[cluster] if cluster in marker.index else None
            r = run.review.get(cluster)
            rows.append({
                "cluster": cluster, "n_cells": f["n_cells"],
                "suggested_cell_type": f["final_label"], "confidence": f["confidence_text"],
                "agreement": f["agreement_text"], "reason": f["reason"],
                "marker_check_label": m["predicted_label"] if m is not None else None,
                "marker_check_status": payloads.STATUS_WORDS.get(m["status"], m["status"]) if m is not None else None,
                "marker_check_best_candidate": m["best_candidate"] if m is not None else None,
                "marker_check_adjusted_p": m["adj_p"] if m is not None else None,
                "celltypist_label": f["celltypist_label"], "celltypist_share": f["celltypist_share"],
                "your_label": r.label if r else None, "your_review": r.decision if r else None,
                "your_note": r.note if r else None, "reviewed_at": r.reviewed_at if r else None})
        out["cell_types.csv"] = pd.DataFrame(rows)
        tests = details["summary"].tests
        if not tests.empty:
            out["cell_type_candidates.csv"] = tests.sort_values(["cluster", "adj_p", "cell_type"]).reset_index(drop=True)

    if run.comparison is not None and run.comparison_status() == "done":
        summary = run.comparison["summary"]
        out["cell_shares.csv"] = summary.composition.reset_index(drop=True)
        genes = [t.results.assign(group=g)[["group", *t.results.columns]]
                 for g, t in summary.expression.items() if t.results is not None]
        if genes:
            out["gene_changes.csv"] = pd.concat(genes, ignore_index=True)

    settings = [{"step": g["step"], "setting": i["label"], "value": i["value"], "default": i["default"],
                 "changed": i["changed"]} for g in payloads.settings_full(run) for i in g["items"]]
    settings += [{"step": "Quality Control", "setting": f"{column} ({r['sample']})", "value": v, "default": dv,
                  "changed": v != dv}
                 for g in payloads.settings_full(run) for r in g.get("per_sample", [])
                 for column, v, dv in zip(g["per_sample_columns"], r["values"], r["defaults"])]
    if settings:
        out["settings.csv"] = pd.DataFrame(settings)
    out["run_log.csv"] = pd.DataFrame(payloads.run_log(run))
    return out


README_LINES = {
    "cells.csv": "one row per cell kept after Quality Control: sample, QC values, cluster, suggested cell type, "
                 "your label and UMAP position",
    "top_genes_per_pc.csv": f"the {GENES_PER_PC_SIDE} genes with the largest positive and negative weights on each of "
                            f"the first {PCS} principal components",
    "sample_mixing.csv": "per cluster: how mixed its cells' neighbors are across samples (0 = own sample only, 1 = mixed)",
    "marker_genes.csv": f"each cluster's top {MARKER_GENES_PER_CLUSTER} marker genes (Marker Genes' ranking; p-values are "
                        "for ranking only, because the clusters were defined from the same cells)",
    "cell_types.csv": "per cluster: the suggested cell type, its confidence, both checks' answers and your review",
    "cell_type_candidates.csv": "every cluster × cell type the marker check tested (matching markers, adjusted p-value)",
    "cell_shares.csv": "Compare Conditions: each group's share of the cells per condition, and the test",
    "gene_changes.csv": "Compare Conditions: every gene's change per group (pseudobulk, DESeq2)",
    "settings.csv": "every setting that can change the results, with its default",
    "run_log.csv": "every step run, in order, with its time",
}


def zip_bytes(run: AnalysisRun, label: str | None) -> bytes:
    """The whole analysis as one .zip (module docstring)."""
    stem = zip_name(run).removesuffix(".zip")  # the folder inside the zip, e.g. "pbmc3k_all"
    made = tables(run)
    files: dict[str, bytes] = {}
    files[payloads.export_file_name(run.file_name, "analyzed", "h5ad")] = h5ad_bytes(run)
    files[payloads.export_file_name(run.file_name, "run report", "html")] = report.run_report_html(run, label).encode("utf-8")
    for name, table in made.items():
        files[f"tables/{name}"] = _csv(table)
    readme = [f"{label or run.file_name or 'Analysis'}: everything from this analysis",
              f"Downloaded {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M')} UTC", "",
              f"{next(iter(files))}: the analyzed data (open with Scanpy: sc.read_h5ad)",
              f"{list(files)[1]}: the run report (open in a web browser): methods, settings, cell types, run log",
              "", "tables/ (CSV; open in Excel or any spreadsheet):"]
    readme += [f"  {name}: {README_LINES.get(name, '')}" for name in made]
    readme += ["", "Charts aren't included: each chart has its own Download button (PNG or SVG) in the app."]
    files["README.txt"] = "\n".join(readme).encode("utf-8")

    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for name, data in files.items():
            # the .h5ad is already compressed inside; storing it avoids a second, slow compression
            z.writestr(f"{stem}/{name}", data,
                       compress_type=zipfile.ZIP_STORED if name.endswith(".h5ad") else zipfile.ZIP_DEFLATED)
    return buffer.getvalue()


def zip_name(run: AnalysisRun) -> str:
    return payloads.export_file_name(run.file_name, "all", "zip")
