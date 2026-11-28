"""Multi-frequency WFDB reading (MIMIC-IV Waveform layout) — docs/mimic4wdb_kesif_plani.md section 6.1."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
import wfdb

from hrv_dynamics.cohorts import process_wfdb_cohort
from hrv_dynamics.preprocessing import finite_runs, load_wfdb_ecg_rr_runs, read_wfdb_channel_native

FRAME_FS = 62.4725  # mimic4wdb frame rate; ECG has 4 samples per frame -> 249.89 Hz
SPF = 4
ECG_FS = FRAME_FS * SPF


def _render_ecg(r_times: np.ndarray, n: int, fs: float, rng: np.random.Generator) -> np.ndarray:
    """Analytic PQRST complexes evaluated at the (non-integer-rate) sample times."""
    t = np.arange(n) / fs
    ecg = rng.normal(0.0, 0.01, n)
    shape = ((-0.16, 0.025, 0.12), (-0.024, 0.008, -0.14), (0.0, 0.009, 1.25), (0.024, 0.009, -0.25), (0.24, 0.045, 0.24))
    for tr in r_times:
        lo, hi = np.searchsorted(t, [tr - 0.35, tr + 0.35])
        dt = t[lo:hi] - tr
        for mu, sd, amp in shape:
            ecg[lo:hi] += amp * np.exp(-0.5 * ((dt - mu) / sd) ** 2)
    return ecg


def _write_record(tmp: Path, total_sec: float, gap: tuple[float, float] | None, seed: int = 0) -> dict:
    rng = np.random.default_rng(seed)
    n_frames = int(total_sec * FRAME_FS)
    n = n_frames * SPF
    k = np.arange(int(total_sec / 0.6) + 10)
    rr_true = 800.0 + 40.0 * np.sin(2 * np.pi * 0.25 * k * 0.8) + 25.0 * np.sin(2 * np.pi * 0.08 * k * 0.8)
    r_times = 0.5 + np.concatenate([[0.0], np.cumsum(rr_true / 1000.0)])
    r_times = r_times[r_times < n / ECG_FS - 0.5]
    ecg = _render_ecg(r_times, n, ECG_FS, rng)
    if gap is not None:
        ecg[int(gap[0] * ECG_FS) : int(gap[1] * ECG_FS)] = np.nan
    resp = np.sin(2 * np.pi * 0.25 * np.arange(n_frames) / FRAME_FS)
    wfdb.wrsamp(
        "mf", fs=FRAME_FS, units=["mV", "Ohm"], sig_name=["II", "Resp"], e_p_signal=[ecg, resp],
        samps_per_frame=[SPF, 1], fmt=["16", "16"], adc_gain=[1000.0, 1000.0], baseline=[0, 0],
        write_dir=str(tmp),
    )
    return {"prefix": tmp / "mf", "r_times": r_times}


def test_native_rate_vs_frame_averaged_default(tmp_path: Path) -> None:
    rec = _write_record(tmp_path, total_sec=60.0, gap=None)
    out = read_wfdb_channel_native(rec["prefix"], "II")
    assert np.isclose(out["fs"], ECG_FS)
    assert out["signal"].size == int(60.0 * FRAME_FS) * SPF
    # Documents the bug this reader avoids: rdsamp returns the ECG at the frame rate.
    sig, fields = wfdb.rdsamp(str(rec["prefix"]), channels=[0])
    assert np.isclose(fields["fs"], FRAME_FS) and sig.shape[0] == int(60.0 * FRAME_FS)
    part = read_wfdb_channel_native(rec["prefix"], "II", start_sec=10.0, duration_sec=20.0)
    assert np.isclose(part["start_sec"], round(10.0 * FRAME_FS) / FRAME_FS)
    assert part["signal"].size == int(round(20.0 * FRAME_FS)) * SPF
    assert read_wfdb_channel_native(rec["prefix"], "V")["signal"].size == 0


def test_finite_runs() -> None:
    x = np.array([1, 2, np.nan, 3, 4, 5, np.nan, np.nan, 6])
    assert finite_runs(x) == [(0, 2), (3, 6), (8, 9)]
    assert finite_runs(x, min_len=3) == [(3, 6)]
    assert finite_runs(np.array([])) == []


def test_rr_runs_split_at_gap_and_match_truth(tmp_path: Path) -> None:
    rec = _write_record(tmp_path, total_sec=240.0, gap=(100.0, 130.0), seed=1)
    out = load_wfdb_ecg_rr_runs(rec["prefix"], "II", min_run_sec=60.0)
    assert np.isclose(out["fs"], ECG_FS)
    assert len(out["runs"]) == 2
    assert np.isclose(out["runs"][0]["offset_sec"], 0.0)
    assert abs(out["runs"][1]["offset_sec"] - 130.0) < 0.01
    for run in out["runs"]:
        rr = run["rr_ms"]
        assert rr.max() < 1000.0  # no RR interval spans the 30 s gap
        lo, hi = run["offset_sec"], run["offset_sec"] + run["duration_sec"]
        rt = rec["r_times"][(rec["r_times"] > lo + 0.4) & (rec["r_times"] < hi - 0.4)]
        true_rr = np.diff(rt) * 1000.0
        m = min(true_rr.size, rr.size)
        # Detection may drop a boundary beat; align on the best offset of at most one beat.
        err = min(np.median(np.abs(rr[s : s + m - 1] - true_rr[: m - 1])) for s in (0, 1) if rr.size >= s + m - 1)
        assert err < 1.0  # ms; sub-sample accuracy at 249.89 Hz
    assert out["finite_sec"] == pytest.approx(210.0, abs=0.1)
    short = load_wfdb_ecg_rr_runs(rec["prefix"], "II", min_run_sec=105.0)
    assert len(short["runs"]) == 1 and abs(short["runs"][0]["offset_sec"] - 130.0) < 0.01


def test_cohort_multifreq_windows_never_span_gap(tmp_path: Path) -> None:
    # Two 17-minute gap-free stretches separated by a 2-minute gap.
    rec = _write_record(tmp_path, total_sec=2 * 1020.0 + 120.0, gap=(1020.0, 1140.0), seed=2)
    entry = {"subject_id": "s1", "record_prefix": str(rec["prefix"]), "dataset": "synthetic", "group": "g",
             "annotator": None, "ecg_channel": "II"}
    df_win, df_subj, df_qc = process_wfdb_cohort(
        [entry], window_selection="quiescent", quiescent_top_k=3, wfdb_reader="multifreq"
    )
    qc = df_qc.iloc[0]
    assert qc["n_gap_free_runs"] == 2 and qc["n_clean_windows"] == 2
    assert np.isclose(qc["fs_hz"], ECG_FS)
    starts = sorted(df_win["start_sec"])
    assert starts[0] < 1020.0 - 0.9 * 900.0 and starts[1] >= 1140.0 - 0.01
    assert int(df_subj.iloc[0]["n_clean_windows"]) == 2
    # Restricting the read span to the first stretch leaves one window.
    _, _, qc2 = process_wfdb_cohort(
        [{**entry, "read_start_sec": 0.0, "read_duration_sec": 1000.0}],
        window_selection="quiescent", wfdb_reader="multifreq",
    )
    assert qc2.iloc[0]["n_clean_windows"] == 1
    # Absent lead: no fallback to another channel.
    _, _, qc3 = process_wfdb_cohort([{**entry, "ecg_channel": "V"}], window_selection="quiescent", wfdb_reader="multifreq")
    assert not bool(qc3.iloc[0]["passed_qc"]) and qc3.iloc[0]["n_gap_free_runs"] == 0
    with pytest.raises(ValueError):
        process_wfdb_cohort([entry], wfdb_reader="bad")
