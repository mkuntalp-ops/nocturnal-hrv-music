"""Tests for the 2026-11-23 methodological fixes (Cox CV, LH-PAC HR arm, quiescent ranking)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import approx_fprime

from hrv_dynamics.cohorts import evaluate_cohort_hierarchy
from hrv_dynamics.lhpac import compute_lhpac
from hrv_dynamics.preprocessing import select_quiescent_windows
from hrv_dynamics.survival import cox_partial_loglik, evaluate_nested_cv_cox, fit_cox_ridge
from hrv_dynamics.synthetic import _ipfm_sample, gen_coupled_lhpac


def _brute_breslow(beta, X, t, e):
    eta = X @ beta
    return sum(eta[i] - np.log(np.sum(np.exp(eta[t >= t[i]]))) for i in np.flatnonzero(e))


def test_cox_loglik_matches_bruteforce_with_ties_and_gradient() -> None:
    rng = np.random.default_rng(0)
    X = rng.normal(size=(60, 3))
    t = np.round(rng.exponential(5.0, 60))  # many ties
    e = rng.random(60) < 0.7
    b = rng.normal(size=3) * 0.3
    ll, g = cox_partial_loglik(b, X, t, e)
    assert np.isclose(ll, _brute_breslow(b, X, t, e), rtol=1e-10)
    num = approx_fprime(b, lambda bb: cox_partial_loglik(bb, X, t, e)[0], 1e-6)
    assert np.allclose(g, num, atol=1e-3)


def test_cox_recovers_known_coefficients() -> None:
    rng = np.random.default_rng(1)
    X = rng.normal(size=(4000, 3))
    beta = np.array([0.7, -0.4, 0.0])
    T = rng.exponential(1.0 / np.exp(X @ beta))
    C = rng.exponential(1.5, size=4000)
    b_hat = fit_cox_ridge(X, np.minimum(T, C), T <= C, alpha=0.0)
    assert np.allclose(b_hat, beta, atol=0.08)


def _survival_frame(n: int = 200, seed: int = 3) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x_sig = rng.normal(size=n)
    x_noise = rng.normal(size=n)
    T = rng.exponential(1.0 / np.exp(0.9 * x_sig))
    C = rng.exponential(1.2, size=n)
    return pd.DataFrame(
        {"x_sig": x_sig, "x_noise": x_noise, "time": np.minimum(T, C), "event": (T <= C).astype(int)}
    )


def test_nested_cv_cox_detects_informative_feature() -> None:
    df = _survival_frame()
    res, oof = evaluate_nested_cv_cox(
        df,
        {"base": ["x_noise"], "ext": ["x_noise", "x_sig"]},
        time_col="time",
        event_col="event",
        compare_pairs=[("ext", "base")],
        n_boot=200,
    )
    row = res.set_index("model")
    assert row.loc["ext", "c_index_pooled"] > 0.65
    assert abs(row.loc["base", "c_index_pooled"] - 0.5) < 0.1
    assert row.loc["ext", "delta_c_ci_low"] > 0
    assert set(oof) == {"base", "ext"}


def test_hierarchy_uses_cox_and_encodes_binary_covariates() -> None:
    df = _survival_frame(n=120, seed=5)
    rng = np.random.default_rng(5)
    cols = ["mean_rr", "sdnn", "rmssd", "lf_hf_ratio", "ccm", "porta_pi", "guzik_gi", "sampen",
            "dfa_alpha1", "dc", "lhpac_z_shift", "pfc_rms_multi", "sf_lf", "sbf_contrast", "otia_jsd"]
    for c in cols:
        df[c] = rng.normal(size=len(df))
    df["sex"] = rng.choice(["M", "F"], size=len(df))
    res, _ = evaluate_cohort_hierarchy(
        df, outcome_col="event", covariates=["sex"], time_col="time", n_boot=50
    )
    assert "c_index_pooled" in res.columns and "auc" not in res.columns
    with pytest.raises(KeyError):
        evaluate_cohort_hierarchy(df, outcome_col="event", covariates=["missing_cov"], time_col="time")


def _ipfm_uncoupled(rng: np.random.Generator, mean_rr: float = 850.0) -> np.ndarray:
    fs = 8.0
    ns = int(np.ceil((900 * mean_rr / 1000.0) * 1.25 + 40) * fs)
    t = np.arange(ns) / fs
    pl = 2 * np.pi * 0.08 * t + rng.uniform(0, 2 * np.pi) + 0.5 * np.sin(2 * np.pi * 0.005 * t)
    ph = 2 * np.pi * 0.26 * t + rng.uniform(0, 2 * np.pi) + 0.5 * np.cos(2 * np.pi * 0.007 * t)
    return _ipfm_sample(28 * np.cos(pl) + 34 * np.cos(ph) + rng.normal(0, 3, ns), fs, mean_rr, 900)


def test_hr_series_removes_reciprocal_transform_coupling() -> None:
    mi_rr, mi_hr = [], []
    for i in range(12):
        rr = _ipfm_uncoupled(np.random.default_rng(100 + i))
        mi_rr.append(compute_lhpac(rr, rng=i, n_surrogates=50)["lhpac_mi"])
        mi_hr.append(compute_lhpac(rr, rng=i, n_surrogates=50, series="hr")["lhpac_mi"])
    assert np.median(mi_hr) < 0.3 * np.median(mi_rr)


def test_debiased_mi_tracks_modulation_depth() -> None:
    vals = []
    for m in (0.0, 0.4, 0.8):
        rr = gen_coupled_lhpac(900, mod_depth=m, rng=np.random.default_rng(7))
        vals.append(compute_lhpac(rr, rng=1, n_surrogates=100, series="hr")["lhpac_mi_debiased"])
    assert vals[0] < vals[1] < vals[2]
    assert abs(vals[0]) < 1e-3
    with pytest.raises(ValueError):
        compute_lhpac(rr, series="bad")


def test_quiescent_rank_by_drift_vs_legacy_slowest_hr() -> None:
    def win(idx: int, mean: float, total_drift_ms: float) -> dict:
        rr = mean + np.linspace(0.0, total_drift_ms, 900)
        return {"window_idx": idx, "rr_ms": rr}

    # Flat fast window vs slow window with mild drift (~4 ms/min: passes the 15 ms/min filter).
    wins = [win(0, 700.0, 0.0), win(1, 1000.0, 60.0)]
    assert select_quiescent_windows(wins, top_k=1, rank_by="drift")[0]["window_idx"] == 0
    assert select_quiescent_windows(wins, top_k=1, rank_by="slowest_hr")[0]["window_idx"] == 1
    with pytest.raises(ValueError):
        select_quiescent_windows(wins, rank_by="other")


def test_lhpac_robust_is_min_effect_and_max_p() -> None:
    from hrv_dynamics.lhpac import compute_lhpac_robust

    rr = gen_coupled_lhpac(1050, mod_depth=0.4, rng=np.random.default_rng(11))
    out = compute_lhpac_robust(rr, rng=3, n_surrogates=100)
    assert out["lhpac_robust_mi"] == min(out["lhpac_mi_debiased"], out["lhpac_hr_mi_debiased"])
    assert out["lhpac_robust_p"] == max(out["lhpac_p_shift"], out["lhpac_hr_p_shift"])
    assert out["lhpac_robust_mi"] > 1e-3


def test_protocol_v1_panel_feature_sets() -> None:
    df = _survival_frame(n=120, seed=8)
    rng = np.random.default_rng(8)
    cols = ["mean_rr", "sdnn", "rmssd", "lf_hf_ratio", "ccm", "porta_pi", "guzik_gi", "sampen",
            "dfa_alpha1", "dc", "sf_lf", "pfc_rms_multi", "lhpac_robust_mi"]
    for c in cols:
        df[c] = rng.normal(size=len(df))
    res, _ = evaluate_cohort_hierarchy(df, outcome_col="event", time_col="time", n_boot=20, panel="protocol_v1")
    nf = res.set_index("model")["n_features"]
    assert nf["M1_ClinLinNonlin"] == 4 + 7  # linear + 6 nonlinear + sf_lf
    assert nf["M2_ClinLinProposed"] == 4 + 1  # pfc_rms_multi only
    assert nf["M3_FullCombined"] == 4 + 7 + 1
    with pytest.raises(ValueError):
        evaluate_cohort_hierarchy(df, outcome_col="event", time_col="time", panel="nope")


def test_rubin_pool_matches_hand_calculation() -> None:
    from scipy import stats as st

    from hrv_dynamics.survival import rubin_pool

    q = np.array([0.010, 0.014, 0.012, 0.016])
    u = np.array([1e-5, 1.2e-5, 0.9e-5, 1.1e-5])
    out = rubin_pool(q, u)
    m = 4
    w, b = u.mean(), q.var(ddof=1)
    t_var = w + (1 + 1 / m) * b
    df = (m - 1) * (1 + w / ((1 + 1 / m) * b)) ** 2
    assert np.isclose(out["estimate"], q.mean())
    assert np.isclose(out["se"], np.sqrt(t_var))
    assert np.isclose(out["df"], df)
    assert np.isclose(out["ci_low"], q.mean() - st.t.ppf(0.975, df) * np.sqrt(t_var))
    with pytest.raises(ValueError):
        rubin_pool(np.array([0.1]), np.array([0.01]))


def test_mi_sensitivity_recovers_signal_under_mcar() -> None:
    from hrv_dynamics.survival import evaluate_mi_sensitivity_cox

    df = _survival_frame(n=200, seed=21)
    rng = np.random.default_rng(21)
    df["x_aux"] = df["x_sig"] + rng.normal(0, 0.5, len(df))  # informative for imputation
    df.loc[rng.random(len(df)) < 0.2, "x_sig"] = np.nan  # 20% MCAR in the signal feature
    pooled, per_imp = evaluate_mi_sensitivity_cox(
        df,
        {"base": ["x_noise"], "ext": ["x_noise", "x_sig", "x_aux"]},
        time_col="time",
        event_col="event",
        compare_pairs=[("ext", "base")],
        n_imputations=3,
        n_boot=100,
    )
    row = pooled.set_index("model").loc["ext"]
    assert row["delta_c"] > 0.1 and row["delta_c_ci_low"] > 0
    assert per_imp["imputation"].nunique() == 3
    assert 0.0 <= row["fraction_missing_info"] <= 1.0
