"""Compare Conditions: what changed between two conditions, with every sample counted once
(several samples with conditions; analyst + supervisor, 2026-11-16).

Two questions, two tests:

1. **Did the share of a group of cells change?** (composition). Each sample's share of each group,
   logit-transformed with a pseudo-count of 0.5 (as in propeller, Phipson et al. 2022, Bioinformatics),
   then a linear model per group with the condition as the tested effect, plus the pairing (e.g.
   donor) and an "Adjust for" column (e.g. batch) when chosen. As in propeller, the condition effect
   is tested with limma's robust empirical Bayes moderated t-statistic (`moderated_t`, Smyth 2004;
   Phipson et al. 2016), which borrows strength across groups; `composition_test(moderated=False)`
   gives the ordinary t-test. p-values are BH-adjusted across groups.
2. **Did a group's genes change?** (pseudobulk differential expression). For each group, the raw
   counts of its cells are summed per sample (one "pseudobulk" profile per sample), then tested with
   PyDESeq2 (Muzellec et al. 2023, the Python version of DESeq2, Love et al. 2014), design
   `~ pair + covariate + condition` (pair and covariate only when chosen). Comparing samples instead of cells is the
   current best practice (Squair et al. 2021; Heumos et al. 2023): cells from one sample aren't
   independent, so cell-level tests give misleadingly small p-values.

Both need replicates: at least 2 samples per condition (2 complete pairs when paired). A group's
pseudobulk test uses only the samples with at least `min_cells` of its cells; a group without enough
samples is skipped with the reason. Nothing here knows about any particular dataset.
"""

from __future__ import annotations

import logging
import os
from dataclasses import dataclass, field

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse, stats

from scrna_analysis import moderated_t
from scrna_analysis.params import ConditionParams

MIN_SAMPLES_PER_CONDITION = 2  # sample-to-sample variation can't be estimated from fewer
PSEUDO_COUNT = 0.5  # propeller's pseudo-count before the logit transform
MAX_GROUP_VALUES = 200  # a pairing or group column with more values than this isn't offered

# Statuses of a group's pseudobulk test.
TESTED = "tested"
TOO_FEW_SAMPLES = "too_few_samples"
NEEDS_RAW_COUNTS = "needs_raw_counts"  # the input was normalized values: the gene test can't run
NEEDS_RAW_COUNTS_TEXT = ("The gene test needs raw counts, and this analysis uses normalized values "
                         "(as confirmed on Data Overview).")


class ConditionError(ValueError):
    """The comparison can't run with this data or these settings. The message says why."""


@dataclass(frozen=True)
class Design:
    """The samples compared: one row per sample with its condition ("reference"/"test") and pair."""

    samples: pd.DataFrame  # index sample; columns condition (original name), side ("reference"/"test"), pair
    reference: str
    test: str
    paired_by: str | None
    excluded: tuple[str, ...] = ()  # samples of other conditions (or incomplete pairs), left out
    adjust_for: str | None = None  # a per-sample column (e.g. batch) in both tests' model ("covariate")

    @property
    def paired(self) -> bool:
        return self.paired_by is not None


@dataclass(frozen=True)
class GroupTest:
    """One group's pseudobulk test."""

    group: str
    status: str  # TESTED, TOO_FEW_SAMPLES or NEEDS_RAW_COUNTS
    samples_used: tuple[str, ...]
    samples_left_out: tuple[str, ...]  # too few of this group's cells
    n_genes_tested: int = 0
    results: pd.DataFrame | None = None  # gene, base_mean, log2_fold_change, lfc_se, stat, p, adj_p
    reason: str | None = None


@dataclass(frozen=True)
class ComparisonSummary:
    design: Design
    composition: pd.DataFrame
    expression: dict[str, GroupTest] = field(default_factory=dict)


# --- The design --------------------------------------------------------------------------------------

def sample_conditions(obs: pd.DataFrame, sample_key: str, condition_key: str,
                      paired_by: str | None = None, adjust_for: str | None = None) -> pd.DataFrame:
    """One row per sample: its condition (and its pair, if `paired_by`; its covariate, if
    `adjust_for`). Raises when a sample has several values of any of them."""
    for column in (sample_key, condition_key, paired_by, adjust_for):
        if column is not None and column not in obs:
            raise ConditionError(f"There is no '{column}' column in the data.")
    if adjust_for is not None and adjust_for in (condition_key, paired_by, sample_key):
        raise ConditionError("Adjust for a column other than the condition, the samples or the pairing.")
    cols = [condition_key] + ([paired_by] if paired_by else []) + ([adjust_for] if adjust_for else [])
    per = obs[[sample_key] + cols].astype(str).drop_duplicates()
    many = per[sample_key].value_counts()
    if (many > 1).any():
        name = many.index[many > 1][0]
        what = next(c for c in cols if per[per[sample_key] == name][c].nunique() > 1)
        label = {condition_key: "condition", paired_by: "subject"}.get(what, f"'{what}' value")
        raise ConditionError(f"Sample {name} has cells with more than one {label}, so it can't be compared.")
    out = per.set_index(sample_key).rename(columns={condition_key: "condition"})
    if paired_by:
        out = out.rename(columns={paired_by: "pair"})
    if adjust_for:
        out = out.rename(columns={adjust_for: "covariate"})
    return out.sort_index()


def adjust_choices(obs: pd.DataFrame, sample_key: str, condition_key: str) -> list[str]:
    """Columns that can be adjusted for (e.g. batch): one value per sample, 2 or more values, fewer
    values than samples (otherwise every sample is its own level), and not the condition itself."""
    out = []
    n_samples = obs[sample_key].astype(str).nunique()
    for column in obs.columns:
        if column in (sample_key, condition_key):
            continue
        values = obs[column]
        if not (isinstance(values.dtype, pd.CategoricalDtype) or values.dtype == object) or values.isna().any():
            continue
        per = obs[[sample_key, condition_key, column]].astype(str).drop_duplicates()
        if per[sample_key].duplicated().any():
            continue  # not one value per sample
        levels = per[column].nunique()
        if not 2 <= levels < n_samples or levels > MAX_GROUP_VALUES:
            continue
        if per.groupby(column)[condition_key].nunique().max() == 1 and \
                per.groupby(condition_key)[column].nunique().max() == 1:
            continue  # the same as the condition
        out.append(str(column))
    return out


def pairing_choices(obs: pd.DataFrame, sample_key: str, condition_key: str) -> list[str]:
    """Columns that can pair samples: one value per sample, and at least two values that each have
    samples under two or more conditions (e.g. a donor column)."""
    out = []
    for column in obs.columns:
        if column in (sample_key, condition_key):
            continue
        values = obs[column]
        if not (isinstance(values.dtype, pd.CategoricalDtype) or values.dtype == object) or values.isna().any():
            continue
        if values.astype(str).nunique() > MAX_GROUP_VALUES:
            continue
        per = obs[[sample_key, condition_key, column]].astype(str).drop_duplicates()
        if per[sample_key].duplicated().any():
            continue  # not one value per sample
        if per[column].nunique() == per[sample_key].nunique():
            continue  # one value per sample: pairs nothing
        conditions_per_value = per.groupby(column)[condition_key].nunique()
        if (conditions_per_value >= 2).sum() >= MIN_SAMPLES_PER_CONDITION:
            out.append(str(column))
    return out


def make_design(samples: pd.DataFrame, reference: str | None, test: str | None,
                paired_by: str | None = None, adjust_for: str | None = None) -> Design:
    """Choose the samples to compare. Samples of other conditions are left out; when paired, only
    subjects with a sample in both conditions are kept. Raises with the reason when there aren't
    enough samples."""
    conditions = sorted(samples["condition"].unique())
    if reference is None or test is None:
        raise ConditionError("Choose the two conditions to compare.")
    for name in (reference, test):
        if name not in conditions:
            raise ConditionError(f"There is no condition '{name}'. The conditions are: {', '.join(conditions)}.")
    if reference == test:
        raise ConditionError("Choose two different conditions to compare.")
    chosen = samples[samples["condition"].isin([reference, test])].copy()
    excluded = [s for s in samples.index if s not in chosen.index]
    if paired_by:
        if "pair" not in chosen:
            raise ConditionError("The samples have no subject column to pair them.")
        both = chosen.groupby("pair")["condition"].nunique()
        complete = set(both.index[both == 2])
        per_side = chosen[chosen["pair"].isin(complete)].groupby(["pair", "condition"]).size()
        if (per_side > 1).any():
            subject = per_side.index[per_side > 1][0][0]
            raise ConditionError(f"Subject {subject} has more than one sample in the same condition, so samples "
                                 "can't be paired one to one. Compare without pairing.")
        excluded += [s for s in chosen.index if chosen.loc[s, "pair"] not in complete]
        chosen = chosen[chosen["pair"].isin(complete)]
        if len(complete) < MIN_SAMPLES_PER_CONDITION:
            raise ConditionError(f"Only {len(complete)} subject{'s' if len(complete) != 1 else ''} "
                                 f"{'have' if len(complete) != 1 else 'has'} a sample in both {reference} and {test}; "
                                 f"pairing needs at least {MIN_SAMPLES_PER_CONDITION}. Compare without pairing.")
    counts = chosen["condition"].value_counts()
    for name in (reference, test):
        if counts.get(name, 0) < MIN_SAMPLES_PER_CONDITION:
            raise ConditionError(f"{name} has {counts.get(name, 0)} sample{'s' if counts.get(name, 0) != 1 else ''}; "
                                 f"comparing conditions needs at least {MIN_SAMPLES_PER_CONDITION} samples in each "
                                 "(replicates), so sample-to-sample variation can be measured.")
    chosen["side"] = np.where(chosen["condition"] == reference, "reference", "test")
    design = Design(samples=chosen, reference=reference, test=test, paired_by=paired_by,
                    excluded=tuple(sorted(excluded)), adjust_for=adjust_for)
    if adjust_for is not None:
        if "covariate" not in chosen or chosen["covariate"].nunique() < 2:
            raise ConditionError(f"The compared samples all have the same {adjust_for}, so there is nothing to adjust "
                                 "for. Compare without adjusting.")
        problem = _model_problem(model_matrix(design, list(chosen.index)))
        if problem:
            raise ConditionError(f"{adjust_for.capitalize()} can't be told apart from the condition"
                                 f"{' or the pairing' if design.paired else ''} in these samples ({problem}), so the "
                                 f"change can't be estimated. Compare without adjusting for {adjust_for}.")
    return design


def model_matrix(design: Design, samples: list[str]) -> pd.DataFrame:
    """The linear model of both tests for these samples: intercept, condition (test = 1), one column
    per pair after the first (paired), one per covariate level after the first (adjusted)."""
    d = design.samples.loc[samples]
    x = pd.DataFrame({"intercept": 1.0, "condition": (d["side"] == "test").astype(float)}, index=samples)
    for column, prefix in (("pair", "pair"), ("covariate", "cov")):
        if column in d and (column == "covariate" or design.paired):
            levels = sorted(d[column].unique())
            for level in levels[1:]:
                x[f"{prefix}:{level}"] = (d[column] == level).astype(float)
    return x


def _model_problem(x: pd.DataFrame) -> str | None:
    """Why the model can't be fitted (None when it can): a column that the others explain, or no
    samples left over to measure the variation."""
    if np.linalg.matrix_rank(x.to_numpy()) < x.shape[1]:
        return "each level holds only one condition"
    if x.shape[0] <= x.shape[1]:
        return "too few samples for the number of levels"
    return None


def natural_key(name: str) -> tuple:
    """Sort key putting "2" before "10" (cluster numbers), names that aren't numbers after them."""
    return (0, int(name), "") if str(name).isdigit() else (1, 0, str(name))


# --- 1. Composition -----------------------------------------------------------------------------------

def cell_counts(obs: pd.DataFrame, sample_key: str, group_key: str, design: Design) -> pd.DataFrame:
    """Cells of each group (columns) in each compared sample (rows), zeros included."""
    kept = obs[obs[sample_key].astype(str).isin(design.samples.index)]
    groups = (list(obs[group_key].cat.categories) if isinstance(obs[group_key].dtype, pd.CategoricalDtype)
              else sorted(obs[group_key].astype(str).unique(), key=natural_key))
    table = pd.crosstab(kept[sample_key].astype(str), kept[group_key].astype(str))
    return table.reindex(index=design.samples.index, columns=[str(g) for g in groups], fill_value=0)


def logit_shares(counts: pd.DataFrame) -> pd.DataFrame:
    """Each sample's share of each group with propeller's pseudo-count, logit-transformed."""
    pseudo = counts + PSEUDO_COUNT
    shares = pseudo.div(pseudo.sum(axis=1), axis=0)
    return np.log(shares / (1 - shares))


def condition_effect(y: pd.DataFrame, x: pd.DataFrame) -> pd.DataFrame:
    """Ordinary least squares of every column of `y` (samples × groups) on the model `x`: the condition
    coefficient, its standard error, t statistic, residual degrees of freedom and two-sided p-value.
    With only intercept + condition this is the two-sample t-test (equal variances); with pairs, the
    paired t-test; with a covariate, the condition effect adjusted for it."""
    X, Y = x.to_numpy(), y.loc[x.index].to_numpy(dtype=float)
    xtx_inv = np.linalg.inv(X.T @ X)
    beta = xtx_inv @ X.T @ Y
    resid = Y - X @ beta
    df = X.shape[0] - X.shape[1]
    sigma2 = (resid ** 2).sum(axis=0) / df
    col = list(x.columns).index("condition")
    se = np.sqrt(sigma2 * xtx_inv[col, col])
    with np.errstate(divide="ignore", invalid="ignore"):
        t = beta[col] / se
    p = 2 * stats.t.sf(np.abs(t), df)
    return pd.DataFrame({"effect": beta[col], "se": se, "t": t, "df": df, "p": p, "sigma2": sigma2}, index=y.columns)


def composition_test(counts: pd.DataFrame, design: Design, moderated: bool = True) -> pd.DataFrame:
    """Per group: mean share in each condition, the change, t statistic, p-value and BH-adjusted
    p-value (across groups). Groups with no cells in the compared samples are left out. The test is the
    condition coefficient of a linear model of the logit shares (`condition_effect`), adjusted for the
    pairing and the covariate when the design has them. `moderated` (default, as propeller does): limma's
    robust empirical Bayes moderated t (`moderated_t`), which borrows strength across groups; False gives
    the ordinary t-tests."""
    counts = counts.loc[:, counts.sum(axis=0) > 0]
    shares = counts.div(counts.sum(axis=1), axis=0)
    transformed = logit_shares(counts)
    side = design.samples["side"]
    ref, test = side.index[side == "reference"], side.index[side == "test"]
    x = model_matrix(design, list(design.samples.index))
    fit = condition_effect(transformed, x)
    if moderated:
        col = list(x.columns).index("condition")
        stdev = float(np.sqrt(np.linalg.inv(x.to_numpy().T @ x.to_numpy())[col, col]))
        m = moderated_t.moderated_t(fit["effect"].to_numpy(), stdev, fit["sigma2"].to_numpy(),
                                    int(fit["df"].iloc[0]), robust=True)
        fit = fit.assign(t=m.t, p=m.p, df=m.df_total)
    rows = []
    for group in counts.columns:
        mean_ref, mean_test = float(shares.loc[ref, group].mean()), float(shares.loc[test, group].mean())
        rows.append({"group": group, "mean_share_reference": mean_ref, "mean_share_test": mean_test,
                     "log2_ratio": float(np.log2((mean_test + 1e-12) / (mean_ref + 1e-12))),
                     "t": float(fit.loc[group, "t"]), "p": float(fit.loc[group, "p"]), "df": float(fit.loc[group, "df"]),
                     "cells_reference": int(counts.loc[ref, group].sum()), "cells_test": int(counts.loc[test, group].sum())})
    out = pd.DataFrame(rows)
    p = out["p"].to_numpy()
    ok = ~np.isnan(p)
    adj = np.full(len(p), np.nan)
    if ok.any():
        adj[ok] = stats.false_discovery_control(p[ok], method="bh")
    out["adj_p"] = adj
    return out


# --- 2. Pseudobulk expression ---------------------------------------------------------------------------

def pseudobulk(counts: ad.AnnData, groups: pd.Series, samples: pd.Series, group: str,
               keep_samples: list[str]) -> tuple[pd.DataFrame, pd.Series]:
    """Raw counts of one group's cells summed per sample (samples × genes), and its cells per sample.
    `groups` and `samples` give each cell's group and sample, in `counts`' cell order."""
    if list(groups.index.astype(str)) != list(counts.obs_names) or list(samples.index.astype(str)) != list(counts.obs_names):
        raise ConditionError("The counts and the groups don't line up; re-run the steps from Filtering.")
    in_group = (groups.astype(str) == group).to_numpy()
    sample_of = samples.astype(str).to_numpy()
    rows, n_cells = [], {}
    for s in keep_samples:
        mask = in_group & (sample_of == s)
        n_cells[s] = int(mask.sum())
        x = counts.X[mask]
        rows.append(np.asarray(x.sum(axis=0)).ravel() if mask.any() else np.zeros(counts.n_vars))
    table = pd.DataFrame(np.vstack(rows) if rows else np.zeros((0, counts.n_vars)), index=keep_samples,
                         columns=counts.var_names.astype(str))
    return table.round().astype(np.int64), pd.Series(n_cells, dtype=int)


def pseudobulk_all(counts: ad.AnnData, groups: pd.Series, samples: pd.Series, group_names: list[str],
                   sample_names: list[str]) -> dict[str, tuple[pd.DataFrame, pd.Series]]:
    """`pseudobulk` for every group at once: group -> (counts summed per sample, cells per sample). One
    sparse matrix product over all cells instead of one pass per group and sample (2026-12-03; same
    numbers: counts are whole numbers, summed exactly in float64 and rounded as before)."""
    if list(groups.index.astype(str)) != list(counts.obs_names) or list(samples.index.astype(str)) != list(counts.obs_names):
        raise ConditionError("The counts and the groups don't line up; re-run the steps from Filtering.")
    g_index = {g: i for i, g in enumerate(group_names)}
    s_index = {s: i for i, s in enumerate(sample_names)}
    g_of = groups.astype(str).map(g_index).to_numpy()
    s_of = samples.astype(str).map(s_index).to_numpy()
    use = ~(pd.isna(g_of) | pd.isna(s_of))
    cells = np.flatnonzero(use)
    combo = g_of[use].astype(int) * len(sample_names) + s_of[use].astype(int)
    n_combos = len(group_names) * len(sample_names)
    indicator = sparse.csr_matrix((np.ones(len(cells)), (combo, cells)), shape=(n_combos, counts.n_obs))
    x = counts.X if sparse.issparse(counts.X) else sparse.csr_matrix(counts.X)
    sums = indicator @ x.astype(np.float64)
    sums = sums.toarray() if sparse.issparse(sums) else np.asarray(sums)
    n_cells = np.bincount(combo, minlength=n_combos)
    genes = counts.var_names.astype(str)
    out = {}
    for g, i in g_index.items():
        rows = slice(i * len(sample_names), (i + 1) * len(sample_names))
        table = pd.DataFrame(sums[rows], index=sample_names, columns=genes)
        out[g] = (table.round().astype(np.int64), pd.Series(n_cells[rows], index=sample_names, dtype=int))
    return out


def _codes(design: Design, samples: list[str]) -> pd.DataFrame:
    """The design table for PyDESeq2 with safe level names (condition A = reference, B = test; pairs
    p0, p1, …), so any condition or subject name works in its formula."""
    d = design.samples.loc[samples]
    meta = pd.DataFrame({"condition": np.where(d["side"] == "reference", "A", "B")}, index=samples)
    if design.paired:
        pairs = sorted(d["pair"].unique())
        meta["pair"] = d["pair"].map({p: f"p{i}" for i, p in enumerate(pairs)}).to_numpy()
    if design.adjust_for is not None:
        levels = sorted(d["covariate"].unique())
        meta["covariate"] = d["covariate"].map({v: f"c{i}" for i, v in enumerate(levels)}).to_numpy()
    return meta


def design_formula(design: Design) -> str:
    """The pseudobulk model, e.g. "~pair + covariate + condition" (the condition last: the tested effect)."""
    terms = (["pair"] if design.paired else []) + (["covariate"] if design.adjust_for else []) + ["condition"]
    return "~" + " + ".join(terms)


def expression_test(counts: ad.AnnData, groups: pd.Series, samples: pd.Series, group: str, design: Design,
                    params: ConditionParams) -> GroupTest:
    """One group's pseudobulk test (PyDESeq2). Samples with fewer than `params.min_cells` of the
    group's cells are left out (and, when paired, their partner too); too few samples -> skipped.
    (`compare_conditions` does the same for all groups at once, in parallel.)"""
    names = list(design.samples.index)
    table, n_cells = pseudobulk_all(counts, groups, samples, [group], names)[group]
    prepared = _prepare_group(group, table, n_cells, design, params)
    if isinstance(prepared, GroupTest):
        return prepared
    return _finish_group(prepared, _run_deseq(*prepared["job"]))


def _prepare_group(group: str, table: pd.DataFrame, n_cells: pd.Series, design: Design,
                   params: ConditionParams) -> GroupTest | dict:
    """Which samples one group's test uses, and its DESeq2 job; or the reason it can't be tested."""
    names = list(design.samples.index)
    keep = [s for s in names if n_cells[s] >= params.min_cells]
    if design.paired:
        pair = design.samples["pair"]
        sides = design.samples.loc[keep].groupby("pair")["side"].nunique()
        whole = set(sides.index[sides == 2])
        keep = [s for s in keep if pair[s] in whole]
    left_out = tuple(s for s in names if s not in keep)
    side = design.samples.loc[keep, "side"].value_counts()
    enough = (min(side.get("reference", 0), side.get("test", 0)) >= MIN_SAMPLES_PER_CONDITION)
    if not enough:
        unit = "complete pairs" if design.paired else "samples in each condition"
        have = (len(keep) // 2) if design.paired else min(side.get("reference", 0), side.get("test", 0))
        return GroupTest(group=group, status=TOO_FEW_SAMPLES, samples_used=tuple(keep), samples_left_out=left_out,
                         reason=(f"Only {have} {unit} with at least {params.min_cells} cells of this group; the test "
                                 f"needs {MIN_SAMPLES_PER_CONDITION}."))
    if design.adjust_for is not None:  # the samples left can make the covariate and the condition inseparable
        problem = _model_problem(model_matrix(design, keep))
        if problem:
            return GroupTest(group=group, status=TOO_FEW_SAMPLES, samples_used=tuple(keep), samples_left_out=left_out,
                             reason=(f"With the samples that have at least {params.min_cells} cells of this group, "
                                     f"{design.adjust_for} can't be told apart from the condition ({problem})."))
    table = table.loc[keep]
    table = table.loc[:, table.sum(axis=0) >= params.min_gene_counts]
    if table.shape[1] == 0:
        return GroupTest(group=group, status=TOO_FEW_SAMPLES, samples_used=tuple(keep), samples_left_out=left_out,
                         reason=f"No gene has at least {params.min_gene_counts} counts in this group's samples.")
    return {"group": group, "keep": tuple(keep), "left_out": left_out, "n_genes": int(table.shape[1]),
            "job": (table, _codes(design, keep), design_formula(design), params.max_adj_p)}


def _run_deseq(table: pd.DataFrame, meta: pd.DataFrame, formula: str, alpha: float) -> pd.DataFrame:
    """PyDESeq2 on one group's pseudobulk table (samples × genes): the condition's effect (B vs A) per gene.
    A plain function of its inputs, so groups can run in separate processes."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    logging.getLogger("pydeseq2").setLevel(logging.WARNING)
    dds = DeseqDataSet(counts=table, metadata=meta, design=formula, quiet=True, n_cpus=1)
    dds.deseq2()
    res = DeseqStats(dds, contrast=["condition", "B", "A"], alpha=alpha, quiet=True, n_cpus=1)
    res.summary()
    df = res.results_df.rename(columns={"baseMean": "base_mean", "log2FoldChange": "log2_fold_change",
                                        "lfcSE": "lfc_se", "pvalue": "p", "padj": "adj_p"})
    df = df.rename_axis("gene").reset_index()[["gene", "base_mean", "log2_fold_change", "lfc_se", "stat", "p", "adj_p"]]
    return df.sort_values(["p", "gene"], na_position="last", kind="mergesort").reset_index(drop=True)


def _finish_group(prepared: dict, results: pd.DataFrame) -> GroupTest:
    return GroupTest(group=prepared["group"], status=TESTED, samples_used=prepared["keep"],
                     samples_left_out=prepared["left_out"], n_genes_tested=prepared["n_genes"], results=results)


# Groups' DESeq2 tests run side by side in this many worker processes (the app's own rule, 2026-12-03: each
# group is independent; 4 = the performance cores of the development Mac). Results don't depend on it.
DESEQ_WORKERS = min(4, os.cpu_count() or 1)


def _run_all(jobs: list[tuple], workers: int) -> list[pd.DataFrame]:
    if workers <= 1 or len(jobs) <= 1:
        return [_run_deseq(*job) for job in jobs]
    from joblib import Parallel, delayed

    return Parallel(n_jobs=min(workers, len(jobs)), backend="loky")(delayed(_run_deseq)(*job) for job in jobs)


# --- Both --------------------------------------------------------------------------------------------------

def compare_conditions(counts: ad.AnnData, obs: pd.DataFrame, sample_key: str, condition_key: str,
                       params: ConditionParams, groups_to_test: list[str] | None = None,
                       raw_counts: bool = True, workers: int = DESEQ_WORKERS) -> ComparisonSummary:
    """Both tests. `counts`: raw counts of the analyzed cells (all genes kept after QC); `obs`: the
    same cells with the sample, condition, group and (if paired) subject columns. `groups_to_test`:
    the groups for the expression test (None = all). `raw_counts=False` (normalized input): only the
    cell shares are compared; each group's gene test gets status NEEDS_RAW_COUNTS with the reason."""
    if params.group_by not in obs:
        raise ConditionError(f"There is no '{params.group_by}' column to group the cells by.")
    if params.min_cells < 1 or params.min_gene_counts < 0 or not 0 < params.max_adj_p < 1:
        raise ConditionError("Check the settings: min cells at least 1, min gene counts at least 0, and the adjusted "
                             "p-value between 0 and 1.")
    obs = obs.loc[counts.obs_names]
    samples = sample_conditions(obs, sample_key, condition_key, params.paired_by, params.adjust_for)
    design = make_design(samples, params.reference, params.test, params.paired_by, params.adjust_for)
    composition = composition_test(cell_counts(obs, sample_key, params.group_by, design), design)
    all_groups = list(composition["group"])
    chosen = all_groups if groups_to_test is None else [g for g in all_groups if g in set(groups_to_test)]
    if not raw_counts:
        expression = {g: GroupTest(group=g, status=NEEDS_RAW_COUNTS, samples_used=(), samples_left_out=(),
                                   reason=NEEDS_RAW_COUNTS_TEXT) for g in chosen}
        return ComparisonSummary(design=design, composition=composition, expression=expression)
    sums = pseudobulk_all(counts, obs[params.group_by], obs[sample_key], chosen, list(design.samples.index))
    prepared = {g: _prepare_group(g, *sums[g], design, params) for g in chosen}
    to_run = [g for g in chosen if isinstance(prepared[g], dict)]
    results = dict(zip(to_run, _run_all([prepared[g]["job"] for g in to_run], workers)))
    expression = {g: _finish_group(prepared[g], results[g]) if g in results else prepared[g] for g in chosen}
    return ComparisonSummary(design=design, composition=composition, expression=expression)


# --- For the record ---------------------------------------------------------------------------------------

def significant_counts(result: pd.DataFrame | None, max_adj_p: float) -> tuple[int, int]:
    """Genes significantly up and down (adjusted p-value below `max_adj_p`)."""
    if result is None:
        return 0, 0
    sig = result[result["adj_p"] < max_adj_p]
    return int((sig["log2_fold_change"] > 0).sum()), int((sig["log2_fold_change"] < 0).sum())


def short_summary(summary: ComparisonSummary, max_adj_p: float) -> dict:
    """A few numbers for the run log."""
    d = summary.design
    tested = [t for t in summary.expression.values() if t.status == TESTED]
    return {"reference": d.reference, "test": d.test, "paired_by": d.paired_by, "adjust_for": d.adjust_for,
            "n_samples": {d.reference: int((d.samples["side"] == "reference").sum()),
                          d.test: int((d.samples["side"] == "test").sum())},
            "n_groups": int(len(summary.composition)),
            "n_groups_changed": int((summary.composition["adj_p"] < max_adj_p).sum()),
            "n_groups_tested": len(tested), "n_groups_skipped": len(summary.expression) - len(tested),
            "n_genes_changed": int(sum(sum(significant_counts(t.results, max_adj_p)) for t in tested))}


def record_summary(summary: ComparisonSummary, max_adj_p: float) -> dict:
    """The comparison for the record: the design, the composition table and, per group, what was
    tested and how many genes changed (the full gene tables are downloaded from the page)."""
    from scrna_analysis.pipeline import records
    d = summary.design
    samples = d.samples.reset_index().rename(columns={d.samples.index.name or "index": "sample"})
    return {
        "design": {"reference": d.reference, "test": d.test, "paired_by": d.paired_by,
                   "samples": records(samples), "excluded": list(d.excluded)},
        "composition": records(summary.composition),
        "expression": {g: {"status": t.status, "reason": t.reason, "samples_used": list(t.samples_used),
                           "samples_left_out": list(t.samples_left_out), "n_genes_tested": t.n_genes_tested,
                           "n_up": significant_counts(t.results, max_adj_p)[0],
                           "n_down": significant_counts(t.results, max_adj_p)[1]}
                       for g, t in summary.expression.items()},
    }
