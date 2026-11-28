"""Unit and mathematical-invariant tests for hrv_dynamics."""

from __future__ import annotations

import numpy as np
import pytest

from hrv_dynamics.baselines import compute_all_metrics, compute_baselines
from hrv_dynamics.ert import compute_ert
from hrv_dynamics.lhpac import compute_lhpac
from hrv_dynamics.otia import compute_otia
from hrv_dynamics.pfc import compute_pfc, pfc_with_iaaft
from hrv_dynamics.sbf import compute_sbf
from hrv_dynamics.surrogates import iaaft_surrogate, phase_randomized_surrogate
from hrv_dynamics.synthetic import (
    gen_asymmetric_autonomic,
    gen_coupled_lhpac,
    gen_linear_ar2,
    gen_spurious_harmonic_lf,
    gen_white_noise,
    quantize_rr,
)


def test_iaaft_preserves_amplitudes_and_spectrum() -> None:
    rng = np.random.default_rng(101)
    x = gen_asymmetric_autonomic(600, rng=rng)
    s = iaaft_surrogate(x, max_iter=150, rng=rng)

    assert np.max(np.abs(np.sort(s) - np.sort(x))) < 1e-10
    mag_x = np.abs(np.fft.rfft(x - np.mean(x)))
    mag_s = np.abs(np.fft.rfft(s - np.mean(s)))
    corr = float(np.corrcoef(mag_x, mag_s)[0, 1])
    assert corr > 0.995

    pr = phase_randomized_surrogate(x, rng=rng)
    assert pr.shape == x.shape
    assert np.isclose(np.mean(pr), np.mean(x), atol=1e-9)


def test_pfc_naive_collapse_and_repaired_irreversibility() -> None:
    rng = np.random.default_rng(202)
    wn = gen_white_noise(1500, rng=rng)
    wn_res = compute_pfc(wn)
    # Nadaraya-Watson kernel smoothing with bandwidth bw=0.55 attenuates linear slopes
    # by 1/(1 + bw^2) ~ 0.768: white noise collapses to ~ -0.77 curl and ~ -1.54 div.
    assert -0.95 <= wn_res["pfc_naive_curl"] <= -0.60
    assert -1.85 <= wn_res["pfc_naive_div"] <= -1.30

    ar2 = gen_linear_ar2(900, rng=rng)
    ar_iaaft = pfc_with_iaaft(ar2, n_surrogates=30, rng=rng)
    assert ar_iaaft["pfc_p_iaaft"] > 0.05

    asym = gen_asymmetric_autonomic(900, rng=rng)
    asym_iaaft = pfc_with_iaaft(asym, n_surrogates=40, rng=rng)
    assert asym_iaaft["pfc_p_iaaft"] < 0.05
    assert asym_iaaft["pfc_z_iaaft"] > 2.0


def test_lhpac_monotonicity_and_harmonic_flag() -> None:
    rng = np.random.default_rng(303)
    rr_0 = gen_coupled_lhpac(900, mod_depth=0.0, rng=rng)
    rr_4 = gen_coupled_lhpac(900, mod_depth=0.4, rng=rng)
    rr_8 = gen_coupled_lhpac(900, mod_depth=0.8, rng=rng)

    res_0 = compute_lhpac(rr_0, n_surrogates=150, rng=rng)
    res_4 = compute_lhpac(rr_4, n_surrogates=150, rng=rng)
    res_8 = compute_lhpac(rr_8, n_surrogates=150, rng=rng)

    assert float(res_0["lhpac_p_shift"]) > 0.05
    assert float(res_0["lhpac_mi"]) < float(res_4["lhpac_mi"]) < float(res_8["lhpac_mi"])
    assert float(res_8["lhpac_z_shift"]) > 2.5

    saw = gen_spurious_harmonic_lf(900, f_lf=0.09, rng=rng)
    res_saw = compute_lhpac(saw, n_surrogates=100, rng=rng)
    assert res_saw["lhpac_harmonic_flag"] is True


def test_otia_palindrome_zero_and_quantization_tie_bias() -> None:
    half = np.array([800.0, 820.0, 810.0, 840.0, 830.0, 860.0, 850.0, 870.0])
    pal = np.concatenate([half, half[::-1]] * 3)
    res_pal = compute_otia(pal)
    assert res_pal["otia_jsd"] < 1e-12

    rng = np.random.default_rng(404)
    low_hrv_wn = gen_white_noise(900, mean_rr=850.0, sd_rr=14.0, rng=rng)
    quant = quantize_rr(low_hrv_wn, fs_ecg=125.0)
    res_q = compute_otia(quant)
    assert res_q["otia_tie_rate"] > 0.15
    assert res_q["otia_jsd"] < 0.035
    assert res_q["otia_naive_jsd"] > res_q["otia_jsd"] * 3.0


def test_sbf_ert_and_baselines_invariants() -> None:
    rng = np.random.default_rng(505)
    wn = gen_white_noise(900, rng=rng)
    sbf_wn = compute_sbf(wn)
    assert 0.55 <= sbf_wn["sf_lf"] <= 1.0
    assert 0.55 <= sbf_wn["sf_hf"] <= 1.0

    # Pure tone in HF (0.25 Hz) yields near-zero HF flatness and positive contrast.
    n = 900
    t = np.arange(n) * 0.85
    pure_hf = 850.0 + 40.0 * np.sin(2.0 * np.pi * 0.25 * t) + 5.0 * rng.normal(size=n)
    sbf_tone = compute_sbf(pure_hf)
    assert sbf_tone["sf_hf"] < 0.35
    assert sbf_tone["sbf_contrast"] > 0.20

    asym = gen_asymmetric_autonomic(900, rng=rng)
    ert_res = compute_ert(asym)
    assert ert_res["ert_n_events"] >= 10
    assert 1.0 <= ert_res["ert_median"] <= 60.0

    base = compute_baselines(wn)
    assert np.isclose(base["sd1"], base["rmssd"] / np.sqrt(2.0), rtol=0.01)
    assert 0.42 <= base["porta_pi"] <= 0.58
    assert 0.42 <= base["guzik_gi"] <= 0.58

    all_m = compute_all_metrics(asym, include_iaaft=False, rng=rng)
    for k in ["pfc_rms", "lhpac_mi", "otia_jsd", "sbf_contrast", "ert_median", "ccm", "dc"]:
        assert np.isfinite(float(all_m[k]))
