"""Donor and batch per uploaded sample, and adjusting Compare Conditions for a per-sample column such
as batch (multiple samples, step 2, 2026-11-30). Known answers: the linear model equals statsmodels'
OLS, adjusting removes a batch effect that otherwise looks like a condition effect, and a batch that
can't be told apart from the condition is refused."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm
from scipy import sparse

from scrna_analysis import conditions as cond
from scrna_analysis import integration
from scrna_analysis.load_data import InputValidationError, SampleFile, load_dataset, load_samples
from scrna_analysis.params import ConditionParams


# --- Donor and batch on loading -----------------------------------------------------------------------

@pytest.fixture(scope="module")
def parts(raw_data_path, tmp_path_factory):
    adata, _ = load_dataset(raw_data_path)
    folder = tmp_path_factory.mktemp("parts")
    paths = []
    for i in range(4):
        path = folder / f"s{i}.h5ad"
        adata[i * 60:(i + 1) * 60].copy().write_h5ad(path)
        paths.append(str(path))
    return paths


def test_donor_and_batch_become_cell_columns(parts):
    files = [SampleFile(p, f"S{i}", condition=["ctrl", "stim"][i % 2], donor=f"d{i // 2}", batch=f"b{i % 2}")
             for i, p in enumerate(parts)]
    combined, summary = load_samples(files)
    per_sample = combined.obs.drop_duplicates("sample").set_index("sample")
    assert list(per_sample["donor"]) == ["d0", "d0", "d1", "d1"]
    assert list(per_sample["batch"]) == ["b0", "b1", "b0", "b1"]
    assert summary.samples[1]["donor"] == "d0" and summary.samples[1]["batch"] == "b1"
    # They feed what already exists: pairing by donor, Harmony by batch.
    assert "donor" in cond.pairing_choices(combined.obs, "sample", "condition")
    assert "batch" in integration.batch_column_choices(combined)


def test_details_are_all_or_none(parts):
    files = [SampleFile(p, f"S{i}", donor="d0" if i == 0 else None) for i, p in enumerate(parts)]
    with pytest.raises(InputValidationError, match="Give a donor for every sample or for none; missing for S1, S2, S3"):
        load_samples(files)
    combined, _ = load_samples([SampleFile(p, f"S{i}") for i, p in enumerate(parts)])
    assert "donor" not in combined.obs and "batch" not in combined.obs


# --- Adjusting for a per-sample column ----------------------------------------------------------------

def _samples(batches: list[str]) -> pd.DataFrame:
    conds = ["ctrl", "stim"] * (len(batches) // 2)
    return pd.DataFrame({"condition": conds, "covariate": batches},
                        index=[f"s{i}" for i in range(len(batches))])


def test_linear_model_equals_statsmodels():
    rng = np.random.default_rng(3)
    samples = _samples(["b0", "b0", "b1", "b1", "b1", "b0", "b2", "b2"])
    design = cond.make_design(samples, "ctrl", "stim", adjust_for="batch")
    y = pd.DataFrame(rng.normal(size=(8, 3)), index=samples.index, columns=["G1", "G2", "G3"])
    x = cond.model_matrix(design, list(samples.index))
    fit = cond.condition_effect(y, x)
    for group in y.columns:
        ols = sm.OLS(y[group].to_numpy(), x.to_numpy()).fit()
        i = list(x.columns).index("condition")
        assert fit.loc[group, "t"] == pytest.approx(ols.tvalues[i], rel=1e-10)
        assert fit.loc[group, "p"] == pytest.approx(ols.pvalues[i], rel=1e-8)


def _cells(samples: pd.DataFrame, share_g1: dict[str, float], n=200) -> pd.DataFrame:
    """Cells per sample with group G1's share set per sample, the rest G2."""
    rows = []
    for name in samples.index:
        g1 = int(round(share_g1[name] * n))
        rows += [{"sample": name, "condition": samples.loc[name, "condition"], "batch": samples.loc[name, "covariate"],
                  "group": "G1"}] * g1 + [{"sample": name, "condition": samples.loc[name, "condition"],
                                            "batch": samples.loc[name, "covariate"], "group": "G2"}] * (n - g1)
    obs = pd.DataFrame(rows)
    obs.index = [f"c{i}" for i in range(len(obs))]
    return obs


def test_adjusting_removes_a_batch_effect():
    """G1 is more common in batch b1, which holds 5 of the 6 stimulated samples (and 1 of the 6 controls);
    the condition itself changes nothing. Without adjusting the shift looks like a condition effect;
    adjusted it doesn't."""
    # samples alternate ctrl, stim: controls in b0 except one, stimulated in b1 except one
    samples = _samples(["b0", "b1", "b0", "b1", "b0", "b1", "b0", "b1", "b0", "b0", "b1", "b1"])
    rng = np.random.default_rng(1)
    share = {s: (0.40 if samples.loc[s, "covariate"] == "b1" else 0.10) + rng.normal(0, 0.01) for s in samples.index}
    obs = _cells(samples, share)
    x = ad.AnnData(sparse.csr_matrix((len(obs), 1), dtype=np.float32), obs=obs)
    params = ConditionParams(group_by="group", reference="ctrl", test="stim")
    plain = cond.compare_conditions(x, obs, "sample", "condition", params, groups_to_test=[]).composition
    adjusted = cond.compare_conditions(x, obs, "sample", "condition", ConditionParams(
        group_by="group", reference="ctrl", test="stim", adjust_for="batch"), groups_to_test=[]).composition
    g = lambda t: t.set_index("group").loc["G1"]
    assert g(plain)["p"] < 0.05 and g(adjusted)["p"] > 0.2


def test_batch_that_mirrors_the_condition_is_refused():
    samples = _samples(["b0", "b1", "b0", "b1"])  # every ctrl in b0, every stim in b1
    with pytest.raises(cond.ConditionError, match="can't be told apart from the condition"):
        cond.make_design(samples, "ctrl", "stim", adjust_for="batch")


def test_adjust_choices():
    obs = pd.DataFrame({"sample": [f"s{i}" for i in range(6)], "condition": ["c", "s"] * 3,
                        "batch": ["b0", "b0", "b1", "b1", "b0", "b1"], "copy": ["c", "s"] * 3,
                        "own": [f"o{i}" for i in range(6)]})
    assert cond.adjust_choices(obs, "sample", "condition") == ["batch"]  # not a copy of the condition, not one per sample


def test_pseudobulk_with_batch_in_the_model():
    """A planted 4× change in G1 is still found with batch in the DESeq2 model."""
    from tests.test_conditions import synthetic
    a = synthetic(n_cells=30)
    batch_of = {"s0_ctrl": "b0", "s0_treated": "b0", "s1_ctrl": "b1", "s1_treated": "b1", "s2_ctrl": "b0",
                "s2_treated": "b1"}
    a.obs["batch"] = a.obs["sample"].map(batch_of)
    params = ConditionParams(group_by="group", reference="ctrl", test="treated", adjust_for="batch")
    summary = cond.compare_conditions(a, a.obs, "sample", "condition", params, groups_to_test=["G1"])
    assert cond.design_formula(summary.design) == "~covariate + condition"
    g1 = summary.expression["G1"].results.set_index("gene")
    assert g1.index[0] == "g0" and g1.loc["g0", "adj_p"] < 1e-6
