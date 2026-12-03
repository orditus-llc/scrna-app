"""Moderated t-statistics: limma's empirical Bayes variance moderation (`eBayes`), ported to Python.

Used by Compare Conditions' cell-share test, as propeller does (Phipson et al. 2022, R package speckle:
logit shares -> limma `lmFit` -> `eBayes(robust = TRUE)`). With only a few samples, each group's
variance is poorly estimated; empirical Bayes moderation borrows strength across groups by shrinking
every group's variance towards a common prior, which gives more stable t-statistics and more degrees
of freedom (Smyth 2004, Statistical Applications in Genetics and Molecular Biology 3:3). The robust
version (Phipson et al. 2016, Annals of Applied Statistics 10:946) protects against groups whose
variance is unusually large or small.

This is a line-by-line port of limma 4.0.0's `fitFDist`, `fitFDistRobustly`, `squeezeVar`,
`.squeezeVar`, `trigammaInverse` and the t-statistic part of `.ebayes` (without covariate / trend,
as propeller calls it). Checked against limma itself (tests/fixtures/limma/, made by
scripts/make_limma_answers.R).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import optimize, special, stats

WINSOR_TAIL_P = (0.05, 0.1)  # limma's default for robust fitting


@dataclass(frozen=True)
class Moderated:
    t: np.ndarray
    p: np.ndarray
    df_total: np.ndarray
    df_prior: np.ndarray  # per group (robust: shrunk for outliers), 0 when nothing was moderated
    var_prior: float
    var_post: np.ndarray


def _logmdigamma(x):
    return np.log(x) - special.digamma(x)


def trigamma_inverse(x: float) -> float:
    """y with trigamma(y) = x (limma's Newton iteration)."""
    if x > 1e7:
        return 1 / np.sqrt(x)
    if x < 1e-6:
        return 1 / x
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        dif = tri * (1 - tri / x) / special.polygamma(2, y)
        y = y + dif
        if -dif / y < 1e-8:
            break
    return float(y)


def fit_f_dist(x: np.ndarray, df1: float) -> tuple[float, float]:
    """limma's fitFDist without a covariate: the scale (prior variance) and df2 (prior df) of a
    scaled F distribution fitted to the variances `x` by the method of moments on log(x)."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n == 0:
        return np.nan, np.nan
    if n == 1:
        return float(x[0]), 0.0
    ok = np.isfinite(x) & (x > -1e-15)
    x = x[ok]
    nok = len(x)
    if nok == 1:
        return float(x[0]), 0.0
    x = np.maximum(x, 0)
    m = np.median(x)
    if m == 0:
        m = 1.0
    x = np.maximum(x, 1e-5 * m)
    e = np.log(x) + _logmdigamma(df1 / 2)
    emean = e.mean()
    evar = ((e - emean) ** 2).sum() / (nok - 1)
    evar = evar - special.polygamma(1, df1 / 2)
    if evar > 0:
        df2 = 2 * trigamma_inverse(evar)
        s20 = np.exp(emean - _logmdigamma(df2 / 2))
    else:
        df2 = np.inf
        s20 = x.mean()  # limma: without a covariate, the mean of the (offset) variances
    return float(s20), float(df2)


def _gauss_uniform(n: int = 128) -> tuple[np.ndarray, np.ndarray]:
    """Gauss quadrature for the uniform distribution on [0, 1] (limma's gauss.quad.prob)."""
    nodes, weights = np.polynomial.legendre.leggauss(n)
    return (nodes + 1) / 2, weights / 2


def _trimmed_mean(z: np.ndarray, trim: float) -> float:
    """R's mean(x, trim): drop floor(n * trim) values from each end."""
    z = np.sort(z)
    k = int(np.floor(len(z) * trim))
    return float(z[k:len(z) - k].mean()) if k > 0 else float(z.mean())


def fit_f_dist_robustly(x: np.ndarray, df1: float, winsor_tail_p=WINSOR_TAIL_P) -> tuple[float, float, np.ndarray]:
    """limma's fitFDistRobustly without a covariate (equal df1): scale, df2 and the per-group shrunk df2."""
    x = np.asarray(x, dtype=float).copy()
    n = len(x)
    if n < 2:
        return np.nan, np.nan, np.full(n, np.nan)
    if n == 2:
        s20, df2 = fit_f_dist(x, df1)
        return s20, df2, np.full(n, df2)
    m = np.median(x)
    if m <= 0:
        raise ValueError("Variances are mostly <= 0")
    x[x < m * 1e-12] = m * 1e-12
    non_robust_scale, non_robust_df2 = fit_f_dist(x, df1)
    tail = np.array([winsor_tail_p[0], winsor_tail_p[1]], dtype=float)
    prob = np.array([tail[0], 1 - tail[1]])
    if np.all(tail < 1 / n):
        return non_robust_scale, non_robust_df2, np.full(n, non_robust_df2)

    z = np.log(x)
    ztrend = _trimmed_mean(z, tail[1])
    zresid = z - ztrend
    zrq = np.quantile(zresid, prob)  # R's default type 7 = numpy's default
    zwins = np.minimum(np.maximum(zresid, zrq[0]), zrq[1])
    zwmean = zwins.mean()
    zwvar = ((zwins - zwmean) ** 2).mean() * n / (n - 1)
    g_nodes, g_weights = _gauss_uniform(128)

    def link(v):
        return v / (1 + v)

    def linkinv(v):
        return v / (1 - v)

    def winsorized_moments(d1, d2):
        if np.isinf(d2):
            fq = stats.chi2.ppf([tail[0], 1 - tail[1]], d1) / d1
        else:
            fq = stats.f.ppf([tail[0], 1 - tail[1]], d1, d2)
        zq = np.log(fq)
        q = link(fq)
        nodes = q[0] + (q[1] - q[0]) * g_nodes
        fnodes = linkinv(nodes)
        znodes = np.log(fnodes)
        dens = (stats.chi2.pdf(fnodes * d1, d1) * d1 if np.isinf(d2) else stats.f.pdf(fnodes, d1, d2))
        f = dens / (1 - nodes) ** 2
        q21 = q[1] - q[0]
        mean = q21 * np.sum(g_weights * f * znodes) + np.sum(zq * tail)
        var = q21 * np.sum(g_weights * f * (znodes - mean) ** 2) + np.sum((zq - mean) ** 2 * tail)
        return mean, var

    mom_mean, mom_var = winsorized_moments(df1, np.inf)
    funval_inf = np.log(zwvar / mom_var)
    if funval_inf <= 0:
        df2 = np.inf
        ztrend_corrected = ztrend + zwmean - mom_mean
        s20 = np.exp(ztrend_corrected)
        fstat = np.exp(z - ztrend_corrected)
        tail_p = stats.chi2.sf(fstat * df1, df1)
        r = stats.rankdata(fstat)
        empirical = (n - r + 0.5) / n
        not_outlier = np.minimum(tail_p / empirical, 1)
        df_pooled = n * df1
        df2_shrunk = np.full(n, df2)
        outlier = not_outlier < 1
        if outlier.any():
            df2_shrunk[outlier] = not_outlier[outlier] * df_pooled
            o = np.argsort(tail_p, kind="stable")
            df2_shrunk[o] = np.maximum.accumulate(df2_shrunk[o])
        return float(s20), df2, df2_shrunk

    def fun(v):
        mean, var = winsorized_moments(df1, linkinv(v))
        return np.log(zwvar / var)

    if np.isinf(non_robust_df2):
        return non_robust_scale, non_robust_df2, np.full(n, non_robust_df2)
    rbx = link(non_robust_df2)
    funval_low = fun(rbx)
    if funval_low >= 0:
        df2 = non_robust_df2
    else:
        root = optimize.brentq(lambda v: fun(v) if v < 1 else funval_inf, rbx, 1, xtol=1e-8)
        df2 = linkinv(root)
    mom_mean, mom_var = winsorized_moments(df1, df2)
    ztrend_corrected = ztrend + zwmean - mom_mean
    s20 = np.exp(ztrend_corrected)
    fstat = np.exp(z - ztrend_corrected)
    log_tail_p = stats.f.logsf(fstat, df1, df2)
    r = stats.rankdata(fstat)
    log_empirical = np.log(n - r + 0.5) - np.log(n)
    log_not_outlier = np.minimum(log_tail_p - log_empirical, 0)
    not_outlier = np.exp(log_not_outlier)
    outlier = -np.expm1(log_not_outlier)
    if np.any(log_not_outlier < 0):
        min_log_tail_p = log_tail_p.min()
        if np.isneginf(min_log_tail_p):
            df2_shrunk = not_outlier * df2
        else:
            df2_outlier = np.log(0.5) / min_log_tail_p * df2
            new_log_tail_p = stats.f.logsf(fstat.max(), df1, df2_outlier)
            df2_outlier = np.log(0.5) / new_log_tail_p * df2_outlier
            df2_shrunk = not_outlier * df2 + outlier * df2_outlier
        o = np.argsort(log_tail_p, kind="stable")
        ordered = df2_shrunk[o]
        cm = np.cumsum(ordered) / np.arange(1, n + 1)
        imin = int(np.argmin(cm))
        ordered[: imin + 1] = cm[imin]
        df2_shrunk = np.empty(n)
        df2_shrunk[o] = np.maximum.accumulate(ordered)
    else:
        df2_shrunk = np.full(n, df2)
    return float(s20), float(df2), df2_shrunk


def squeeze_var(var: np.ndarray, df: float, robust: bool) -> tuple[np.ndarray, float, np.ndarray]:
    """limma's squeezeVar (equal residual df): posterior variances, prior variance, prior df per group."""
    var = np.asarray(var, dtype=float)
    n = len(var)
    if n < 3:
        return var.copy(), np.nan, np.zeros(n)
    if robust:
        var_prior, _, df_prior = fit_f_dist_robustly(var, df)
    else:
        var_prior, df_prior_one = fit_f_dist(var, df)
        df_prior = np.full(n, df_prior_one)
    if np.all(np.isinf(df_prior)):
        return np.full(n, var_prior), var_prior, df_prior
    finite = np.isfinite(df_prior)
    post = np.full(n, var_prior, dtype=float)
    post[finite] = (df * var[finite] + df_prior[finite] * var_prior) / (df + df_prior[finite])
    return post, var_prior, df_prior


def moderated_t(effect: np.ndarray, stdev_unscaled: float, sigma2: np.ndarray, df_residual: int,
                robust: bool = True) -> Moderated:
    """limma's eBayes moderated t for one coefficient of the same linear model fitted to every group:
    `effect` (coefficients), `stdev_unscaled` (sqrt of the coefficient's (X'X)^-1 entry), `sigma2`
    (residual variances), `df_residual`. Fewer than 3 groups: no moderation (ordinary t), as limma."""
    sigma2 = np.asarray(sigma2, dtype=float)
    n = len(sigma2)
    if robust and n <= 2:  # propeller: robust only with 3 or more cell types
        robust = False
    var_post, var_prior, df_prior = squeeze_var(sigma2, df_residual, robust)
    df_total = np.minimum(df_residual + df_prior, n * df_residual)  # limma caps at the pooled df
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.asarray(effect, dtype=float) / (stdev_unscaled * np.sqrt(var_post))
    p = 2 * stats.t.sf(np.abs(t), df_total)
    return Moderated(t=t, p=p, df_total=df_total, df_prior=df_prior, var_prior=var_prior, var_post=var_post)
