"""CellTypist: a second, independent opinion on each cluster's cell type. 

CellTypist (Domínguez Conde et al. 2022, Science; Xu et al. 2023, Cell) is a classifier (logistic
regression) trained on labeled reference cells. It looks at every gene of every cell and predicts a
cell type per cell; each cluster then takes the majority vote (CellTypist's own `majority_voting`
with the app's clusters as the over-clustering, so no clustering is added).

- **Models:** ready-made ones published by CellTypist, downloaded by
  `scripts/download_celltypist_models.py` into `data/markers/celltypist/` with their version and
  SHA-256 (`models.json`). Never bundled: the models state no licence.
- **Its own normalization:** CellTypist's models expect each cell normalized to 10,000 counts and
  log1p-transformed, so it gets its own copy made from the raw counts (the app normalizes to the
  median by default).
- **Suggested model:** from the species, Census tissue and stage (`SUGGESTED_MODELS`, the app's own
  mapping of healthy reference atlases; analyst 2026-11-12, extended 2026-11-16). The user can choose
  any other model for the species (all of CellTypist's published human and mouse models that have a
  broad-type table; disease-study models listed separately) or none.
- **Step A:** the answer is shown next to the marker check. Nothing is combined or overruled yet:
  rolling both answers up to broad types and the agree / "Unknown" rule wait for the supervisor.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

MODEL_DIR = Path(__file__).resolve().parent.parent / "data" / "markers" / "celltypist"
LISTING = "models.json"  # written by the download script: version, date, source, SHA-256 per model
TARGET_SUM = 1e4  # CellTypist's models expect counts per cell normalized to 10,000, then log1p
LOW_GENE_MATCH = 0.5  # the app's own rule: warn when fewer than half of the model's genes are in the data
PREDICTION_KEY = "celltypist_majority"  # obs: each cell's cluster's CellTypist answer
CELL_KEY = "celltypist_cell"  # obs: CellTypist's answer for the cell itself
CITATION = ("CellTypist: Domínguez Conde et al. 2022, Science 376, eabl5197; "
            "Xu et al. 2023, Cell 186, 5876–5891")

# (species, Census tissue) -> the suggested model. The app's own mapping: only healthy reference atlases
# that clearly cover the tissue (analyst, 2026-11-16: disease models are offered but never suggested);
# everything else gets no suggestion.
SUGGESTED_MODELS: dict[tuple[str, str], str] = {
    ("human", "blood"): "Immune_All_Low.pkl",
    ("human", "bone marrow"): "Immune_All_Low.pkl",
    ("human", "spleen"): "Immune_All_Low.pkl",
    ("human", "lymph node"): "Immune_All_Low.pkl",
    ("human", "immune system"): "Immune_All_Low.pkl",
    ("human", "lung"): "Human_Lung_Atlas.pkl",
    ("human", "respiratory system"): "Human_Lung_Atlas.pkl",
    ("human", "liver"): "Healthy_Human_Liver.pkl",
    ("human", "heart"): "Healthy_Adult_Heart.pkl",
    ("human", "breast"): "Cells_Adult_Breast.pkl",
    ("human", "skin of body"): "Adult_Human_Skin.pkl",
    ("human", "brain"): "Adult_Human_MTG.pkl",  # cortex (middle temporal gyrus), the broadest adult brain model
    ("human", "cortex"): "Adult_Human_MTG.pkl",
    ("human", "small intestine"): "Cells_Intestinal_Tract.pkl",
    ("human", "large intestine"): "Cells_Intestinal_Tract.pkl",
    ("human", "colon"): "Cells_Intestinal_Tract.pkl",
    ("human", "intestine"): "Cells_Intestinal_Tract.pkl",
    ("human", "uterus"): "Human_Endometrium_Atlas.pkl",
    ("human", "vasculature"): "Adult_Human_Vascular.pkl",
    ("human", "placenta"): "Human_Placenta_Decidua.pkl",
    ("mouse", "brain"): "Mouse_Whole_Brain.pkl",  # most mouse brain data is adult (analyst's choice)
    ("mouse", "liver"): "Healthy_Mouse_Liver.pkl",
    ("mouse", "small intestine"): "Adult_Mouse_Gut.pkl",
    ("mouse", "large intestine"): "Adult_Mouse_Gut.pkl",
    ("mouse", "colon"): "Adult_Mouse_Gut.pkl",
}
# The same for samples from embryos or fetuses (the metadata's optional stage "developing"; analyst,
# 2026-11-13). Tissues not listed here fall back to SUGGESTED_MODELS.
SUGGESTED_MODELS_DEVELOPING: dict[tuple[str, str], str] = {
    ("human", "brain"): "Developing_Human_Brain.pkl",
    ("human", "lung"): "Cells_Fetal_Lung.pkl",
    ("human", "skin of body"): "Fetal_Human_Skin.pkl",
    ("human", "pancreas"): "Fetal_Human_Pancreas.pkl",
    ("human", "adrenal gland"): "Fetal_Human_AdrenalGlands.pkl",
    ("human", "eye"): "Fetal_Human_Retina.pkl",
    ("human", "yolk sac"): "Human_Embryonic_YolkSac.pkl",
    ("human", "embryo"): "Pan_Fetal_Human.pkl",
    ("human", "ovary"): "Developing_Human_Gonads.pkl",
    ("mouse", "brain"): "Developing_Mouse_Brain.pkl",
}
STAGES = ("adult", "developing")  # the metadata's optional developmental stage
# Models from disease studies: offered in the list, never suggested (analyst, 2026-11-16).
DISEASE_MODELS = frozenset({
    "Adult_COVID19_PBMC.pkl", "Autopsy_COVID19_Lung.pkl", "COVID19_HumanChallenge_Blood.pkl",
    "COVID19_Immune_Landscape.pkl", "Healthy_COVID19_PBMC.pkl", "Human_Colorectal_Cancer.pkl",
    "Human_IPF_Lung.pkl", "Human_PF_Lung.pkl", "Lethal_COVID19_Lung.pkl", "PaediatricAdult_COVID19_Airway.pkl",
    "PaediatricAdult_COVID19_PBMC.pkl", "Thymus_Allograft_PBMC.pkl",
})
# Models for species the app can't type cells for yet: kept downloaded, never offered (analyst, 2026-11-16).
OTHER_SPECIES_MODELS = frozenset({
    "Adult_CynomolgusMacaque_Hippocampus.pkl", "Adult_Pig_Hippocampus.pkl", "Adult_RhesusMacaque_Hippocampus.pkl",
})
# Groups of the model list, in the order shown.
GROUP_SUGGESTED, GROUP_OTHER, GROUP_DISEASE = "Suggested for this sample", "Other models", "From disease studies"


class CellTypistError(ValueError):
    """CellTypist can't run with these settings. The message says why."""


def suggest_model(species: str | None, tissue: str | None, stage: str | None = None) -> str | None:
    """The suggested model for a species, Census tissue and (optional) developmental stage, or None."""
    key = ((species or "").lower(), (tissue or "").lower())
    if stage == "developing" and key in SUGGESTED_MODELS_DEVELOPING:
        return SUGGESTED_MODELS_DEVELOPING[key]
    return SUGGESTED_MODELS.get(key)


def model_species(name: str) -> str:
    """The species a model was trained on, from its name ("Mouse" in the name = mouse; the monkey and
    pig models = "other"; the rest are human)."""
    if name in OTHER_SPECIES_MODELS:
        return "other"
    return "mouse" if "mouse" in name.lower() else "human"


def model_choices(species: str | None, folder: str | Path = MODEL_DIR, tissue: str | None = None,
                  stage: str | None = None) -> list[dict]:
    """The models offered for a species: the one suggested for this tissue and stage first, then the
    other healthy-tissue models, then the models from disease studies (each alphabetically). A model is
    offered when it is one the app suggests or is downloaded, and it has a broad-type table (without
    one its answer can't be compared with the marker check). Each with its group, its description
    from the download and whether it is downloaded."""
    from scrna_analysis import broad_types  # here, to keep this module light to import

    species = (species or "").lower()
    suggested = suggest_model(species, tissue, stage)
    known = {m for (sp, _), m in (*SUGGESTED_MODELS.items(), *SUGGESTED_MODELS_DEVELOPING.items()) if sp == species}
    downloaded = {p.name for p in Path(folder).glob("*.pkl")}
    names = sorted(n for n in known | downloaded
                   if model_species(n) == species and broad_types.table_path(n).is_file())
    listing = read_listing(folder)

    def group(n: str) -> str:
        return GROUP_SUGGESTED if n == suggested else GROUP_DISEASE if n in DISEASE_MODELS else GROUP_OTHER

    order = {GROUP_SUGGESTED: 0, GROUP_OTHER: 1, GROUP_DISEASE: 2}
    names.sort(key=lambda n: (order[group(n)], n.lower()))
    return [{"model": n, "group": group(n), "details": (listing.get(n) or {}).get("details"),
             "version": (listing.get(n) or {}).get("version"), "downloaded": n in downloaded} for n in names]


def read_listing(folder: str | Path = MODEL_DIR) -> dict:
    path = Path(folder) / LISTING
    return json.loads(path.read_text()) if path.is_file() else {}


@lru_cache(maxsize=4)
def _load(path: str):
    from celltypist import models
    return models.Model.load(path)


def load_model(name: str, folder: str | Path = MODEL_DIR):
    """The model and its record (name, version, date, SHA-256 checked against the download)."""
    path = Path(folder) / name
    if not path.is_file():
        raise CellTypistError(f"The CellTypist model {name} isn't downloaded. Run scripts/download_celltypist_models.py "
                              "(or choose another model).")
    entry = read_listing(folder).get(name, {})
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    if entry.get("sha256") and entry["sha256"] != sha:
        raise CellTypistError(f"{name} doesn't match its recorded fingerprint; download it again.")
    record = {"name": "CellTypist", "model": name, "version": entry.get("version"), "date": entry.get("date"),
              "source": entry.get("source"), "sha256": sha, "citation": CITATION}
    return _load(str(path)), record


@dataclass(frozen=True)
class CellTypistSummary:
    model: dict  # name, model, version, date, source, sha256, citation
    n_model_genes: int
    n_genes_matched: int
    clusters: pd.DataFrame  # cluster, n_cells, label, share, mean_probability, runner_up, runner_up_share
    notes: tuple[str, ...] = field(default_factory=tuple)

    @property
    def gene_match(self) -> float:
        return self.n_genes_matched / self.n_model_genes if self.n_model_genes else 0.0


def normalized_for_celltypist(counts: ad.AnnData) -> ad.AnnData:
    """A copy of raw counts normalized to 10,000 per cell and log1p-transformed (what the models expect)."""
    x = ad.AnnData(X=counts.X.copy(), obs=pd.DataFrame(index=counts.obs_names), var=pd.DataFrame(index=counts.var_names))
    sc.pp.normalize_total(x, target_sum=TARGET_SUM)
    sc.pp.log1p(x)
    return x


def prepared_from_normalized(values: ad.AnnData, logged: bool,
                             target_total: float | None) -> tuple[ad.AnnData, str | None]:
    """Already-normalized values brought to what the models expect (10,000 per cell, log1p), and a
    note when that can't be done exactly.

    With a known per-cell total the conversion is exact: undo the log if there is one, rescale each
    value by 10,000 / total, log1p. Without one (cells add up to different totals, e.g. genes were
    removed after normalizing), not-logged values are normalized again over the genes present, and
    logged values are used as they are; both give a note."""
    x = ad.AnnData(X=values.X.copy(), obs=pd.DataFrame(index=values.obs_names), var=pd.DataFrame(index=values.var_names))
    x.X = x.X.astype(np.float64)
    if target_total:
        if logged:
            x.X = x.X.expm1() if hasattr(x.X, "expm1") else np.expm1(x.X)
        x.X = x.X * (TARGET_SUM / target_total)
        sc.pp.log1p(x)
        return x, None
    if not logged:
        sc.pp.normalize_total(x, target_sum=TARGET_SUM)
        sc.pp.log1p(x)
        return x, ("Your normalized values don't add up to the same total in every cell, so they were normalized again "
                   "to 10,000 per cell for CellTypist; its answers may differ slightly from those on raw counts.")
    return x, ("CellTypist's models expect values normalized to 10,000 per cell and log-transformed; how your values "
               "were normalized can't be told from them, so they were used as they are and its answers are less reliable.")


def predict(counts: ad.AnnData, clusters: pd.Series, model_name: str,
            folder: str | Path = MODEL_DIR, normalized: dict | None = None) -> tuple[pd.DataFrame, CellTypistSummary]:
    """CellTypist's answer per cell and per cluster (majority vote over the given clusters).

    `counts`: raw counts of the clustered cells (all genes kept after QC); `clusters`: each cell's
    cluster, same cells in the same order. For already-normalized input, `counts` holds those values
    and `normalized` = {"logged": bool, "target_total": float | None} (see `prepared_from_normalized`). Returns a per-cell table (cell label, the cluster's
    majority label) and the per-cluster summary: the majority label, its share of the cluster's cells,
    the mean probability CellTypist gave that label in the cluster, and the runner-up."""
    import logging

    import celltypist

    logging.getLogger("celltypist").setLevel(logging.WARNING)  # its progress messages aren't needed
    if list(counts.obs_names) != list(clusters.index.astype(str)):
        raise CellTypistError("The raw counts and the clusters don't line up; re-run the steps from Filtering.")
    model, record = load_model(model_name, folder)
    prep_note = None
    if normalized is None:
        data = normalized_for_celltypist(counts)
    else:
        data, prep_note = prepared_from_normalized(counts, normalized["logged"], normalized.get("target_total"))
    features = np.asarray(model.features)
    matched = int(np.isin(features, data.var_names).sum())
    if matched == 0:
        raise CellTypistError(f"None of the genes of the CellTypist model {model_name} are in this dataset (check the "
                              "species and how genes are named), so it can't be used.")
    groups = clusters.astype(str).to_numpy()
    out = celltypist.annotate(data, model=model, majority_voting=True, over_clustering=groups)
    labels = out.predicted_labels
    probabilities = out.probability_matrix
    per_cell = pd.DataFrame({CELL_KEY: labels["predicted_labels"].astype(str).to_numpy(),
                             PREDICTION_KEY: labels["majority_voting"].astype(str).to_numpy()}, index=counts.obs_names)

    rows = []
    order = (list(clusters.cat.categories) if isinstance(clusters.dtype, pd.CategoricalDtype)
             else list(pd.unique(groups)))
    for cluster in [str(c) for c in order if (groups == str(c)).any()]:
        in_cluster = groups == cluster
        shares = per_cell.loc[in_cluster, CELL_KEY].value_counts(normalize=True)
        label = per_cell.loc[in_cluster, PREDICTION_KEY].iloc[0]
        runner = [lab for lab in shares.index if lab != label]
        rows.append({"cluster": str(cluster), "n_cells": int(in_cluster.sum()), "label": label,
                     "share": float(shares.get(label, 0.0)),
                     "mean_probability": float(probabilities.loc[in_cluster, label].mean()),
                     "runner_up": runner[0] if runner else None,
                     "runner_up_share": float(shares[runner[0]]) if runner else None})
    notes = [prep_note] if prep_note else []
    share = matched / len(features)
    if share < LOW_GENE_MATCH:
        notes.append(f"Only {matched:,} of the model's {len(features):,} genes ({100 * share:.0f}%) are in this dataset, "
                     "so CellTypist's answers are less reliable. Check the species and how genes are named.")
    summary = CellTypistSummary(model=record, n_model_genes=len(features), n_genes_matched=matched,
                                clusters=pd.DataFrame(rows), notes=tuple(notes))
    return per_cell, summary
