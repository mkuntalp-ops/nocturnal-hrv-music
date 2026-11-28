"""Reviewer round R2 measurement checks for PFC and OTIA. Outcome-free; no protocol, index or setting changes.

For every analysed patient (>= 2 clean night windows, n = 563):
1. Re-detect R peaks on the lead used (same night span, same detector and parabolic refinement) and flag each peak
   whose refined time lies exactly on the sampling grid (refinement not applied: delta = 0).
2. Rebuild the analysis windows with the pipeline's own functions and settings (15-min windows, <= 5% artefacts,
   >= 550 beats, cap 12 evenly spaced) and require the recomputed PFC/OTIA to equal the saved window values.
3. For each window, 3 IAAFT surrogates (same length, same amplitude distribution, approximately the same power
   spectrum; time-reversible by construction, Schreiber & Schmitz 1996), seed fixed per patient. PFC and OTIA of
   the surrogates give a window-matched reversible reference ("surrogate floor"); patient-level values use the same
   median-over-windows rule as the analysis.
Outputs: subject/window level in data/derived/music/audit/r2_*.csv; aggregate results/music_r2_*.csv.

Usage: python scripts/music_r2_measurement_checks.py [--workers 8]
"""
from __future__ import annotations

import argparse
import hashlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as st

from hrv_dynamics.otia import compute_otia
from hrv_dynamics.pfc import compute_pfc_multilag
from hrv_dynamics.preprocessing import detect_rpeaks_from_ecg, extract_clean_windows, finite_runs, read_wfdb_channel_native
from hrv_dynamics.surrogates import iaaft_surrogate

ROOT = Path(__file__).resolve().parents[1]
N_SURR = 3
SEED = 20261125
WINDOW = dict(window_sec=900.0, max_artifact_frac=0.05, min_beats=550, max_windows=0)
MAX_WINDOWS = 12
BINS = [0, 800, 1000, 1200, 1400, 10000]


def _seed(sid: str) -> int:
    return SEED + int(hashlib.sha256(sid.encode()).hexdigest()[:8], 16)


def one(args) -> tuple[dict, list[dict]]:
    sid, prefix, lead, start, dur, saved = args
    raw = read_wfdb_channel_native(prefix, lead, start_sec=start, duration_sec=dur)
    sig, fs = raw["signal"], float(raw["fs"])
    n_peaks = n_unref = 0
    windows = []
    for s, e in finite_runs(sig, min_len=int(np.ceil(810.0 * fs))):
        det = detect_rpeaks_from_ecg(sig[s:e], fs=fs, use_parabolic=True)
        t = det["rpeak_sec"] * fs
        n_peaks += t.size
        n_unref += int((np.abs(t - np.round(t)) < 1e-6).sum())
        windows += extract_clean_windows(det["rr_ms"], **WINDOW)
    if len(windows) > MAX_WINDOWS:
        windows = [windows[i] for i in np.linspace(0, len(windows) - 1, MAX_WINDOWS, dtype=int)]
    rng = np.random.default_rng(_seed(sid))
    wrows = []
    for k, w in enumerate(windows):
        rr = w["rr_ms"]
        o = compute_otia(rr)
        sp, so = [], []
        for _ in range(N_SURR):
            z = iaaft_surrogate(rr, rng=rng)
            sp.append(compute_pfc_multilag(z)["pfc_rms_multi"])
            so.append(compute_otia(z)["otia_jsd"])
        wrows.append({"subject_id": sid, "window": k, "n_beats": int(rr.size),
                      "pfc_obs": compute_pfc_multilag(rr)["pfc_rms_multi"], "otia_obs": o["otia_jsd"],
                      "tie_rate": o["otia_tie_rate"], "pfc_surr": float(np.mean(sp)), "otia_surr": float(np.mean(so))})
    w = pd.DataFrame(wrows)
    sv = saved.reset_index(drop=True)
    reproduced = bool(len(w) == len(sv) and np.allclose(w.pfc_obs, sv.pfc_rms_multi, rtol=0, atol=1e-9)
                      and np.allclose(w.otia_obs, sv.otia_jsd, rtol=0, atol=1e-9)) if len(w) else False
    srow = {"subject_id": sid, "n_windows": int(len(w)), "windows_reproduced": reproduced,
            "n_peaks": n_peaks, "share_peaks_unrefined": n_unref / n_peaks if n_peaks else np.nan,
            "any_window_tie": bool((w.tie_rate > 0).any()) if len(w) else False,
            "median_tie_rate": float(w.tie_rate.median()) if len(w) else np.nan,
            "pfc_obs": float(w.pfc_obs.median()), "pfc_surr": float(w.pfc_surr.median()),
            "otia_obs": float(w.otia_obs.median()), "otia_surr": float(w.otia_surr.median())}
    return srow, wrows


def summarise(s: pd.DataFrame, w: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    tie = pd.DataFrame([{
        "patients": int(len(s)), "patients_any_window_with_tie": int(s.any_window_tie.sum()),
        "patients_median_tie_rate_gt_0": int((s.median_tie_rate > 0).sum()), "windows": int(len(w)),
        "windows_with_tie": int((w.tie_rate > 0).sum()), "mean_window_triplet_tie_rate": float(w.tie_rate.mean()),
        "median_share_peaks_unrefined": float(s.share_peaks_unrefined.median()),
        "q3_share_peaks_unrefined": float(s.share_peaks_unrefined.quantile(.75)),
        "patients_share_unrefined_gt_1pct": int((s.share_peaks_unrefined > 0.01).sum()),
        "spearman_unrefined_vs_median_tie": float(s.share_peaks_unrefined.corr(s.median_tie_rate, method="spearman")),
        "patients_windows_reproduced": int(s.windows_reproduced.sum())}])
    rows = []
    for idx in ("pfc", "otia"):
        o, r = s[f"{idx}_obs"], s[f"{idx}_surr"]
        d = o - r
        rows.append({"index": idx, "level": "patient (median over windows)", "n": int(len(s)),
                     "obs_median": float(o.median()), "surrogate_median": float(r.median()),
                     "median_obs_minus_surr": float(d.median()), "share_obs_gt_surr": float((d > 0).mean()),
                     "median_ratio_obs_surr": float((o / r).median()),
                     "wilcoxon_p": float(st.wilcoxon(o, r).pvalue)})
        ow, rw = w[f"{idx}_obs"], w[f"{idx}_surr"]
        rows.append({"index": idx, "level": "window", "n": int(len(w)), "obs_median": float(ow.median()),
                     "surrogate_median": float(rw.median()), "median_obs_minus_surr": float((ow - rw).median()),
                     "share_obs_gt_surr": float((ow > rw).mean()), "median_ratio_obs_surr": float((ow / rw).median()),
                     "wilcoxon_p": float(st.wilcoxon(ow, rw).pvalue)})
    comp = pd.DataFrame(rows)
    w = w.assign(len_bin=pd.cut(w.n_beats, BINS, right=False).astype(str))
    b = []
    for (lb), g in w.groupby("len_bin"):
        for idx in ("pfc", "otia"):
            b.append({"n_beats_bin": lb, "index": idx, "windows": int(len(g)), "obs_median": float(g[f"{idx}_obs"].median()),
                      "surrogate_median": float(g[f"{idx}_surr"].median()),
                      "share_obs_gt_surr": float((g[f"{idx}_obs"] > g[f"{idx}_surr"]).mean())})
    return tie, comp, pd.DataFrame(b)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    man = pd.read_csv(ROOT / "data/derived/music/manifest.csv", dtype={"subject_id": str}).set_index("subject_id")
    qc = pd.read_csv(ROOT / "data/derived/music/process/qc.csv", dtype={"subject_id": str}).set_index("subject_id")
    win = pd.read_csv(ROOT / "data/derived/music/process/windows.csv", dtype={"subject_id": str})
    ids = list(qc.index[qc.n_selected_windows >= 2])
    tasks = [(sid, man.loc[sid, "record_prefix"], qc.loc[sid, "ecg_channel"], float(man.loc[sid, "read_start_sec"]),
              float(man.loc[sid, "read_duration_sec"]), win[win.subject_id == sid].sort_values("start_sec"))
             for sid in ids]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        res = list(ex.map(one, tasks, chunksize=4))
    s = pd.DataFrame([r[0] for r in res])
    w = pd.DataFrame([x for r in res for x in r[1]])
    out = ROOT / "data/derived/music/audit"
    out.mkdir(parents=True, exist_ok=True)
    s.to_csv(out / "r2_subjects.csv", index=False)
    w.to_csv(out / "r2_windows.csv", index=False)
    tie, comp, bins = summarise(s, w)
    tie.to_csv(ROOT / "results/music_r2_tie_cohort.csv", index=False)
    comp.to_csv(ROOT / "results/music_r2_surrogate_floor.csv", index=False)
    bins.to_csv(ROOT / "results/music_r2_surrogate_by_length.csv", index=False)
    pd.set_option("display.width", 220)
    print(tie.T.to_string())
    print(comp.round(4).to_string(index=False))
    print(bins.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
