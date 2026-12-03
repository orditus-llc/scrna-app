"""The moderated t (limma's eBayes, ported in scrna_analysis/moderated_t.py) against limma and
propeller themselves (multiple samples step 5, 2026-11-30). The answers in tests/fixtures/limma/ were
made by scripts/make_limma_answers.R with limma 4.0.0 and speckle 1.14.0; they are never retyped."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scrna_analysis import conditions as cond
from scrna_analysis import moderated_t as mt

FILES = Path(__file__).parent / "fixtures" / "limma"


def _ours(name: str, robust: bool) -> tuple[pd.DataFrame, pd.DataFrame]:
    y = pd.read_csv(FILES / f"{name}_y.csv", index_col=0)
    x = pd.read_csv(FILES / f"{name}_design.csv", index_col=0)
    x.index = y.index  # R saved the design's rows as numbers; they are the same samples in the same order
    fit = cond.condition_effect(y, x)
    stdev = float(np.sqrt(np.linalg.inv(x.to_numpy().T @ x.to_numpy())[list(x.columns).index("condition")] [list(x.columns).index("condition")]))
    m = mt.moderated_t(fit["effect"].to_numpy(), stdev, fit["sigma2"].to_numpy(), int(fit["df"].iloc[0]), robust=robust)
    ours = pd.DataFrame({"coef": fit["effect"].to_numpy(), "t": m.t, "p": m.p, "df_total": m.df_total,
                         "df_prior": m.df_prior, "var_post": m.var_post, "var_prior": m.var_prior}, index=y.columns)
    limma = pd.read_csv(FILES / f"{name}_limma.csv")
    limma = limma[limma["robust"] == robust].set_index("group")
    return ours, limma


@pytest.mark.parametrize("name", ["unpaired", "paired", "batch", "outlier"])
@pytest.mark.parametrize("robust", [False, True])
def test_matches_limma(name, robust):
    ours, limma = _ours(name, robust)
    for column in ("coef", "t", "p", "df_total", "df_prior", "var_post", "var_prior"):
        np.testing.assert_allclose(ours[column].to_numpy(), limma.loc[ours.index, column].to_numpy(),
                                   rtol=1e-6, atol=1e-10, err_msg=f"{name}, robust={robust}: {column}")


def test_robust_fit_treats_the_outlier_group():
    """The robust fit gives the high-variance group fewer prior df than the others."""
    ours, _ = _ours("outlier", robust=True)
    assert ours.loc["G7", "df_prior"] < ours.drop("G7")["df_prior"].min()


def test_composition_test_equals_propeller():
    """The whole cell-share test on cells, against propeller(transform = "logit", robust = TRUE)."""
    cells = pd.read_csv(FILES / "propeller_cells.csv")
    cells.index = [f"c{i}" for i in range(len(cells))]
    expected = pd.read_csv(FILES / "propeller_result.csv").set_index("group")
    samples = cond.sample_conditions(cells, "sample", "group")
    design = cond.make_design(samples, "ctrl", "stim")
    result = cond.composition_test(cond.cell_counts(cells, "sample", "cluster", design), design).set_index("group")
    # propeller's contrast is ctrl - stim (its first level minus the second); the app reports stim - ctrl.
    np.testing.assert_allclose(result.loc[expected.index, "t"], -expected["t"], rtol=1e-6)
    np.testing.assert_allclose(result.loc[expected.index, "p"], expected["p"], rtol=1e-6)
    np.testing.assert_allclose(result.loc[expected.index, "adj_p"], expected["fdr"], rtol=1e-6)
