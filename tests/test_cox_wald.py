"""Unpenalised Cox with Wald SE and the Schoenfeld PH test (docs/mimic4wdb_kesif_plani.md section 7.3)."""

from __future__ import annotations

import numpy as np
from scipy.optimize import approx_fprime

from hrv_dynamics.survival import cox_breslow_terms, cox_partial_loglik, fit_cox_ridge, fit_cox_wald, schoenfeld_ph_test


def _ph_data(n: int, beta: np.ndarray, rng: np.random.Generator):
    X = rng.normal(size=(n, beta.size))
    T = rng.exponential(1.0 / np.exp(X @ beta))
    C = rng.exponential(2.0, size=n)
    return X, np.minimum(T, C), T <= C


def test_terms_match_existing_loglik_and_numerical_hessian() -> None:
    rng = np.random.default_rng(0)
    X = rng.normal(size=(80, 3))
    t = np.round(rng.exponential(3.0, 80))  # ties
    e = rng.random(80) < 0.6
    b = np.array([0.3, -0.2, 0.1])
    terms = cox_breslow_terms(b, X, t, e)
    ll, g = cox_partial_loglik(b, X, t, e)
    assert np.isclose(terms["loglik"], ll) and np.allclose(terms["grad"], g)
    num_h = np.array([approx_fprime(b, lambda bb, j=j: cox_partial_loglik(bb, X, t, e)[1][j], 1e-6) for j in range(3)])
    assert np.allclose(terms["info"], -num_h, atol=1e-3)


def test_wald_fit_matches_ridge_zero_and_se_is_calibrated() -> None:
    rng = np.random.default_rng(1)
    beta = np.array([0.6, -0.3])
    X, t, e = _ph_data(300, beta, rng)
    fit = fit_cox_wald(X, t, e)
    assert fit["converged"]
    assert np.allclose(fit["beta"], fit_cox_ridge(X, t, e, alpha=0.0), atol=1e-4)
    # Wald SE vs the empirical SD of estimates over repeated samples.
    est, ses = [], []
    for s in range(150):
        Xs, ts, es = _ph_data(300, beta, np.random.default_rng(100 + s))
        f = fit_cox_wald(Xs, ts, es)
        est.append(f["beta"])
        ses.append(f["se"])
    ratio = np.mean(ses, axis=0) / np.std(est, axis=0, ddof=1)
    assert np.all(np.abs(ratio - 1.0) < 0.2)
    assert np.all(np.abs(np.mean(est, axis=0) - beta) < 0.05)


def test_wald_flags_separation_as_not_converged() -> None:
    rng = np.random.default_rng(2)
    x = rng.normal(size=40)
    t = np.argsort(np.argsort(-x)).astype(float) + 1.0  # time perfectly ordered by x
    fit = fit_cox_wald(x[:, None], t, np.ones(40, dtype=bool))
    assert not fit["converged"]


def test_schoenfeld_detects_non_proportional_hazards() -> None:
    rng = np.random.default_rng(3)
    n = 600
    x = rng.normal(size=n)
    # Piecewise hazard: log-HR +1.2 before t=0.5, -1.2 after (strong PH violation).
    h1, h2 = np.exp(1.2 * x), np.exp(-1.2 * x)
    t1 = rng.exponential(1.0 / h1)
    T = np.where(t1 < 0.5, t1, 0.5 + rng.exponential(1.0 / h2))
    C = rng.uniform(0.2, 3.0, n)
    t, e = np.minimum(T, C), T <= C
    bad = schoenfeld_ph_test(fit_cox_wald(x[:, None], t, e), t)
    assert bad.iloc[0]["p"] < 1e-4 and bad.iloc[0]["rho"] < 0
    Xp, tp, ep = _ph_data(600, np.array([0.8]), np.random.default_rng(4))
    good = schoenfeld_ph_test(fit_cox_wald(Xp, tp, ep), tp)
    assert good.iloc[0]["p"] > 0.01
    assert list(good["term_index"]) == [0, -1]
