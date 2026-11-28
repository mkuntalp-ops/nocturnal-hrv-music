"""Unit and integration tests for Step 4 refinements, EDF/XML cohort tools, and survival metrics."""

from __future__ import annotations

from pathlib import Path
import warnings

import numpy as np
import pandas as pd

from hrv_dynamics.otia import compute_otia
from hrv_dynamics.pfc import compute_pfc, compute_pfc_multilag, pfc_with_iaaft
from hrv_dynamics.preprocessing import (
    detect_rpeaks_from_ecg,
    filter_windows_by_sleep_stage,
    parse_nsrr_xml_stages,
    read_edf_channel,
    select_quiescent_windows,
    write_minimal_edf,
)
from hrv_dynamics.stats import evaluate_nested_cv, harrell_c_index, paired_bootstrap_c_index
from hrv_dynamics.synthetic import gen_asymmetric_autonomic, gen_coupled_lhpac, gen_linear_ar2


def _make_pqrst_ecg(rr_ms: np.ndarray, fs_out: float, rng: np.random.Generator, polarity: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    fs_hi = 1000.0
    step = max(1, int(round(fs_hi / fs_out)))
    r_times = 1.0 + np.cumsum(np.concatenate([[0.0], rr_ms / 1000.0]))
    n_hi = int(np.ceil((r_times[-1] + 1.5) * fs_hi))
    ecg_hi = rng.normal(0.0, 0.01, size=n_hi)

    half_w = int(0.30 * fs_hi)
    dt = np.arange(-half_w, half_w + 1, dtype=np.float64) / fs_hi
    pqrst = polarity * (
        0.10 * np.exp(-0.5 * ((dt + 0.16) / 0.025) ** 2)
        - 0.12 * np.exp(-0.5 * ((dt + 0.024) / 0.008) ** 2)
        + 1.25 * np.exp(-0.5 * (dt / 0.009) ** 2)
        - 0.24 * np.exp(-0.5 * ((dt - 0.024) / 0.009) ** 2)
        + 0.22 * np.exp(-0.5 * ((dt - 0.24) / 0.045) ** 2)
    )
    for tr in r_times:
        c = int(round(tr * fs_hi))
        lo, hi = c - half_w, c + half_w + 1
        if lo >= 0 and hi <= n_hi:
            ecg_hi[lo:hi] += pqrst
    return r_times, ecg_hi[::step]


def test_multilag_pfc_surrogates_and_outputs() -> None:
    rng = np.random.default_rng(801)
    g2 = gen_linear_ar2(900, rng=rng)
    g3 = gen_asymmetric_autonomic(900, rng=rng)

    res_g2 = pfc_with_iaaft(g2, n_surrogates=25, rng=rng, lag=2)
    res_g3 = pfc_with_iaaft(g3, n_surrogates=25, rng=rng, lag=2)
    assert res_g2["pfc_p_iaaft"] >= 0.05
    assert res_g3["pfc_p_iaaft"] < 0.05
    assert res_g3["pfc_z_iaaft"] > 3.0

    multi = compute_pfc_multilag(g3, lags=(1, 2, 3))
    assert np.isclose(multi["pfc_rms"], multi["pfc_rms_lag1"], atol=1e-12)
    assert np.isclose(
        multi["pfc_rms_multi"],
        (multi["pfc_rms_lag1"] + multi["pfc_rms_lag2"] + multi["pfc_rms_lag3"]) / 3.0,
        atol=1e-12,
    )
    assert np.isclose(multi["pfc_rms_lag2"], compute_pfc(g3, lag=2)["pfc_rms"], atol=1e-12)


def test_parabolic_rpeak_125hz_normal_and_inverted_polarity() -> None:
    rng = np.random.default_rng(802)
    rr = 0.50 * gen_coupled_lhpac(450, mod_depth=0.5, mean_rr=850.0, rng=rng) + 0.50 * gen_asymmetric_autonomic(
        450, mean_rr=850.0, sd_rr=24.0, rng=rng
    )
    r_true, ecg_pos = _make_pqrst_ecg(rr, fs_out=125.0, rng=rng, polarity=1.0)
    _, ecg_neg = _make_pqrst_ecg(rr, fs_out=125.0, rng=rng, polarity=-1.0)

    det_int = detect_rpeaks_from_ecg(ecg_pos, fs=125.0, use_parabolic=False)
    det_par = detect_rpeaks_from_ecg(ecg_pos, fs=125.0, use_parabolic=True)
    det_inv = detect_rpeaks_from_ecg(ecg_neg, fs=125.0, use_parabolic=True)

    t_inner = r_true[2:-2]
    rmse_par = float(np.sqrt(np.mean([np.min(np.abs(det_par["rpeak_sec"] - tr)) ** 2 for tr in t_inner])) * 1000.0)
    rmse_inv = float(np.sqrt(np.mean([np.min(np.abs(det_inv["rpeak_sec"] - tr)) ** 2 for tr in t_inner])) * 1000.0)
    tie_int = float(compute_otia(det_int["rr_ms"])["otia_tie_rate"])
    tie_par = float(compute_otia(det_par["rr_ms"])["otia_tie_rate"])

    assert rmse_par < 0.6
    assert rmse_inv < 0.6
    assert tie_par < 0.05
    assert tie_int > 0.30


def test_edf_roundtrip_and_xml_stage_filtering(tmp_path: Path) -> None:
    rng = np.random.default_rng(803)
    t = np.arange(125 * 20, dtype=np.float64) / 125.0
    sig = 1.2 * np.sin(2.0 * np.pi * 1.1 * t) + rng.normal(0.0, 0.02, size=t.size)
    edf_path = write_minimal_edf(tmp_path / "sample.edf", sig, fs=125.0, label="ECG2")

    sig_back, fs_back, lbl_back = read_edf_channel(edf_path, channel="ECG2")
    assert fs_back == 125.0
    assert lbl_back == "ECG2"
    assert np.max(np.abs(sig_back[: sig.size] - sig)) < 0.05

    # Format A: ScoredEvent
    xml_a = tmp_path / "profusion_a.xml"
    xml_a.write_text(
        "<PSGAnnotation><ScoredEvents>"
        "<ScoredEvent><EventType>Stages|Stages</EventType><EventConcept>Wake|0</EventConcept><Start>0</Start><Duration>900</Duration></ScoredEvent>"
        "<ScoredEvent><EventType>Stages|Stages</EventType><EventConcept>Stage 2 sleep|2</EventConcept><Start>900</Start><Duration>900</Duration></ScoredEvent>"
        "<ScoredEvent><EventType>Stages|Stages</EventType><EventConcept>REM sleep|5</EventConcept><Start>1800</Start><Duration>900</Duration></ScoredEvent>"
        "</ScoredEvents></PSGAnnotation>",
        encoding="utf-8",
    )
    intervals_a = parse_nsrr_xml_stages(xml_a)
    assert [seg["stage"] for seg in intervals_a] == ["W", "N2", "REM"]

    # Format B: SleepStage epoch list (30 s epochs)
    xml_b = tmp_path / "profusion_b.xml"
    epochs = "".join(f"<SleepStage>{code}</SleepStage>" for code in ([0] * 30 + [3] * 30))
    xml_b.write_text(f"<CMPStudyConfig><EpochLength>30</EpochLength><SleepStages>{epochs}</SleepStages></CMPStudyConfig>", encoding="utf-8")
    intervals_b = parse_nsrr_xml_stages(xml_b)
    assert len(intervals_b) == 60
    assert intervals_b[0]["stage"] == "W" and intervals_b[45]["stage"] == "N3"

    windows = [
        {"window_idx": 0, "start_sec": 0.0, "end_sec": 900.0, "rr_ms": np.full(1000, 750.0)},
        {"window_idx": 1, "start_sec": 900.0, "end_sec": 1800.0, "rr_ms": np.full(900, 950.0)},
        {"window_idx": 2, "start_sec": 1800.0, "end_sec": 2700.0, "rr_ms": np.full(950, 820.0)},
    ]
    n2_wins = filter_windows_by_sleep_stage(windows, intervals_a, target_stages=("N2", "N3"), min_purity=0.80)
    assert [w["window_idx"] for w in n2_wins] == [1]
    assert n2_wins[0]["dominant_stage"] == "N2"

    # Non-stationary drifting slow window should be bypassed in favor of stable slow-HR window.
    drift_win = {
        "window_idx": 3,
        "start_sec": 2700.0,
        "end_sec": 3600.0,
        "rr_ms": np.linspace(820.0, 1250.0, 900),
    }
    q_wins = select_quiescent_windows(windows + [drift_win], top_k=1, max_trend_ms_per_min=15.0)
    assert q_wins[0]["window_idx"] == 1


def test_survival_c_index_and_zero_sklearn_warnings() -> None:
    times = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0], dtype=np.float64)
    obs = np.array([1, 1, 1, 0, 1, 0], dtype=np.int64)
    perfect = -times
    reversed_risk = times
    assert np.isclose(harrell_c_index(times, obs, perfect), 1.0, atol=1e-12)
    assert np.isclose(harrell_c_index(times, obs, reversed_risk), 0.0, atol=1e-12)

    rng = np.random.default_rng(804)
    n = 120
    latent = rng.normal(0.0, 1.0, size=n)
    ev_t = np.exp(-0.9 * latent + rng.normal(0.0, 0.3, size=n))
    ev_y = rng.binomial(1, 0.75, size=n)
    score_weak = 0.2 * latent + rng.normal(0.0, 1.0, size=n)
    score_strong = 1.6 * latent + rng.normal(0.0, 0.3, size=n)
    cmp = paired_bootstrap_c_index(ev_t, ev_y, score_weak, score_strong, n_boot=300, seed=804)
    assert cmp["delta_c"] > 0.15
    assert cmp["p_value"] < 0.05

    df = pd.DataFrame(
        {
            "target": np.array([0] * 30 + [1] * 30, dtype=int),
            "f1": np.concatenate([rng.normal(0.0, 1.0, 30), rng.normal(1.2, 1.0, 30)]),
            "f2": rng.normal(0.0, 1.0, 60),
        }
    )
    with warnings.catch_warnings(record=True) as rec_w:
        warnings.simplefilter("always", FutureWarning)
        evaluate_nested_cv(df, {"M0": ["f1"], "M1": ["f1", "f2"]}, "target", [("M1", "M0")], n_splits=5, n_boot=50, seed=42)
    future_msgs = [str(w.message) for w in rec_w if issubclass(w.category, FutureWarning)]
    assert len(future_msgs) == 0, f"Unexpected FutureWarnings: {future_msgs}"
