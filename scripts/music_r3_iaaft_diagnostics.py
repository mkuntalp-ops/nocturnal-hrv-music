"""Reviewer round R3 (item R3.3): diagnostics of the window-matched IAAFT surrogates used in R2. Outcome-free.

Rebuilds the same analysis windows and regenerates the same surrogates as scripts/music_r2_measurement_checks.py
(same per-patient seed and draw order), and requires the regenerated surrogate PFC/OTIA means to equal the saved
R2 window values. For every surrogate it records:
  * iterations used and whether the rank sequence converged before the cap (100 iterations);
  * spectral mismatch: ||(|F_s| - |F_x|)||_2 / ||F_x||_2 over the rFFT magnitudes without the DC term;
  * whether the value distribution is preserved exactly (sorted values identical);
  * adjacent-tie rate (share of successive equal RR values) and the OTIA triplet tie rate, observed vs surrogate.
Outputs: window level in data/derived/music/audit/r3_iaaft_windows.csv; aggregate results/music_r3_iaaft_diagnostics.csv.

Usage: python scripts/music_r3_iaaft_diagnostics.py [--workers 8]
       python scripts/music_r3_iaaft_diagnostics.py --contrast-only   # contrast by matching quality, from saved files
"""
from __future__ import annotations

import argparse
import importlib.util
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from hrv_dynamics.otia import compute_otia
from hrv_dynamics.pfc import compute_pfc_multilag
from hrv_dynamics.preprocessing import detect_rpeaks_from_ecg, extract_clean_windows, finite_runs, read_wfdb_channel_native

ROOT = Path(__file__).resolve().parents[1]
MAX_ITER = 100


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(f"{name}.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


R2 = _load("music_r2_measurement_checks")


def iaaft_with_info(x: np.ndarray, rng: np.random.Generator, max_iter: int = MAX_ITER) -> tuple[np.ndarray, int, bool]:
    """Line-for-line copy of hrv_dynamics.surrogates.iaaft_surrogate that also returns iterations and convergence."""
    arr = np.asarray(x, dtype=np.float64)
    n = arr.size
    sorted_x = np.sort(arr)
    target_mag = np.abs(np.fft.rfft(arr))
    surr = arr[rng.permutation(n)].copy()
    prev_ranks = np.argsort(np.argsort(surr))
    it, converged = 0, False
    for _ in range(max_iter):
        it += 1
        phases = np.angle(np.fft.rfft(surr))
        matched_spec = np.fft.irfft(target_mag * np.exp(1j * phases), n=n)
        order = np.argsort(matched_spec, kind="mergesort")
        surr = np.empty_like(sorted_x)
        surr[order] = sorted_x
        ranks = np.empty(n, dtype=np.int64)
        ranks[order] = np.arange(n)
        if np.array_equal(ranks, prev_ranks):
            converged = True
            break
        prev_ranks = ranks
    return surr, it, converged


def spectral_mismatch(x: np.ndarray, z: np.ndarray) -> float:
    fx, fz = np.abs(np.fft.rfft(x))[1:], np.abs(np.fft.rfft(z))[1:]
    return float(np.linalg.norm(fz - fx) / np.linalg.norm(fx))


def adjacent_tie_rate(x: np.ndarray) -> float:
    return float(np.mean(np.abs(np.diff(x)) < 1e-9))


def one(args) -> list[dict]:
    sid, prefix, lead, start, dur, saved = args
    raw = read_wfdb_channel_native(prefix, lead, start_sec=start, duration_sec=dur)
    sig, fs = raw["signal"], float(raw["fs"])
    windows = []
    for s, e in finite_runs(sig, min_len=int(np.ceil(810.0 * fs))):
        det = detect_rpeaks_from_ecg(sig[s:e], fs=fs, use_parabolic=True)
        windows += extract_clean_windows(det["rr_ms"], **R2.WINDOW)
    if len(windows) > R2.MAX_WINDOWS:
        windows = [windows[i] for i in np.linspace(0, len(windows) - 1, R2.MAX_WINDOWS, dtype=int)]
    rng = np.random.default_rng(R2._seed(sid))
    sv = saved.reset_index(drop=True)
    rows = []
    for k, w in enumerate(windows):
        rr = w["rr_ms"]
        sp, so, mism, its, conv, exact, adj, trip = [], [], [], [], [], [], [], []
        for _ in range(R2.N_SURR):
            z, it, c = iaaft_with_info(rr, rng)
            sp.append(compute_pfc_multilag(z)["pfc_rms_multi"])
            o = compute_otia(z)
            so.append(o["otia_jsd"])
            trip.append(o["otia_tie_rate"])
            mism.append(spectral_mismatch(rr, z))
            its.append(it)
            conv.append(c)
            exact.append(bool(np.array_equal(np.sort(z), np.sort(rr))))
            adj.append(adjacent_tie_rate(z))
        reproduced = (k < len(sv) and abs(float(np.mean(sp)) - float(sv.loc[k, "pfc_surr"])) <= 1e-12
                      and abs(float(np.mean(so)) - float(sv.loc[k, "otia_surr"])) <= 1e-12)
        rows.append({"subject_id": sid, "window": k, "n_beats": int(rr.size), "reproduced_r2": bool(reproduced),
                     "spectral_mismatch_mean": float(np.mean(mism)), "spectral_mismatch_max": float(np.max(mism)),
                     "iterations_mean": float(np.mean(its)), "all_converged": bool(all(conv)),
                     "values_exact": bool(all(exact)), "adj_tie_obs": adjacent_tie_rate(rr),
                     "adj_tie_surr": float(np.mean(adj)), "triplet_tie_obs": float(compute_otia(rr)["otia_tie_rate"]),
                     "triplet_tie_surr": float(np.mean(trip))})
    if len(rows) != len(sv):
        for r in rows:
            r["reproduced_r2"] = False
    return rows


def summarise(w: pd.DataFrame) -> pd.DataFrame:
    q = lambda s, p: float(s.quantile(p))  # noqa: E731
    tied = w[w.triplet_tie_obs > 0]
    rows = [
        ("windows", len(w)), ("patients", w.subject_id.nunique()),
        ("windows reproducing saved R2 surrogate values", int(w.reproduced_r2.sum())),
        ("spectral mismatch, median", q(w.spectral_mismatch_mean, .5)),
        ("spectral mismatch, 25th percentile", q(w.spectral_mismatch_mean, .25)),
        ("spectral mismatch, 75th percentile", q(w.spectral_mismatch_mean, .75)),
        ("spectral mismatch, 99th percentile", q(w.spectral_mismatch_mean, .99)),
        ("spectral mismatch, maximum single surrogate", float(w.spectral_mismatch_max.max())),
        ("iterations, median of window means", q(w.iterations_mean, .5)),
        ("share of windows with all surrogates converged before 100 iterations", float(w.all_converged.mean())),
        ("share of windows with value distribution preserved exactly", float(w.values_exact.mean())),
        ("windows with any triplet tie (observed)", len(tied)),
        ("adjacent-tie rate, observed, mean over windows", float(w.adj_tie_obs.mean())),
        ("adjacent-tie rate, surrogate, mean over windows", float(w.adj_tie_surr.mean())),
        ("triplet tie rate, observed, mean over windows", float(w.triplet_tie_obs.mean())),
        ("triplet tie rate, surrogate, mean over windows", float(w.triplet_tie_surr.mean())),
        ("triplet tie rate in windows with ties, observed, median", q(tied.triplet_tie_obs, .5) if len(tied) else np.nan),
        ("triplet tie rate in windows with ties, surrogate, median", q(tied.triplet_tie_surr, .5) if len(tied) else np.nan),
        ("share of tied windows where surrogate tie rate < observed", float((tied.triplet_tie_surr < tied.triplet_tie_obs).mean()) if len(tied) else np.nan),
    ]
    return pd.DataFrame(rows, columns=["quantity", "value"])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--contrast-only", action="store_true")
    a = ap.parse_args()
    out_csv = ROOT / "results" / "music_r3_iaaft_diagnostics.csv"
    if out_csv.exists():
        raise FileExistsError(f"{out_csv} exists; refusing to overwrite")
    man = pd.read_csv(ROOT / "data/derived/music/manifest.csv", dtype={"subject_id": str}).set_index("subject_id")
    qc = pd.read_csv(ROOT / "data/derived/music/process/qc.csv", dtype={"subject_id": str}).set_index("subject_id")
    saved = pd.read_csv(ROOT / "data/derived/music/audit/r2_windows.csv", dtype={"subject_id": str})
    ids = list(qc.index[qc.n_selected_windows >= 2])
    tasks = [(sid, man.loc[sid, "record_prefix"], qc.loc[sid, "ecg_channel"], float(man.loc[sid, "read_start_sec"]),
              float(man.loc[sid, "read_duration_sec"]), saved[saved.subject_id == sid].sort_values("window"))
             for sid in ids]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        res = list(ex.map(one, tasks, chunksize=4))
    w = pd.DataFrame([x for r in res for x in r])
    w.to_csv(ROOT / "data/derived/music/audit/r3_iaaft_windows.csv", index=False)
    s = summarise(w)
    s.to_csv(out_csv, index=False)
    pd.set_option("display.width", 200)
    print(s.to_string(index=False))


if __name__ == "__main__" and "--contrast-only" not in __import__("sys").argv:
    main()


def contrast_by_matching() -> pd.DataFrame:
    """Observed-vs-surrogate contrast restricted to windows with close spectral matching / converged surrogates.

    Reads the saved window files only (data/derived/music/audit/r2_windows.csv and r3_iaaft_windows.csv); outcome-free.
    Output: results/music_r3_iaaft_contrast_by_matching.csv
    """
    out = ROOT / "results" / "music_r3_iaaft_contrast_by_matching.csv"
    if out.exists():
        raise FileExistsError(f"{out} exists; refusing to overwrite")
    a = ROOT / "data/derived/music/audit"
    w = pd.read_csv(a / "r2_windows.csv", dtype={"subject_id": str}).merge(
        pd.read_csv(a / "r3_iaaft_windows.csv", dtype={"subject_id": str}), on=["subject_id", "window", "n_beats"])
    subsets = {"all windows": w.index == w.index,
               "spectral mismatch <= median": w.spectral_mismatch_mean <= w.spectral_mismatch_mean.median(),
               "spectral mismatch <= 0.01": w.spectral_mismatch_mean <= 0.01,
               "all three surrogates converged": w.all_converged,
               "no triplet tie in observed window": w.triplet_tie_obs == 0}
    rows = []
    for name, m in subsets.items():
        g = w[m]
        rows.append({"subset": name, "windows": int(len(g)),
                     "pfc_share_obs_gt_surr": float((g.pfc_obs > g.pfc_surr).mean()),
                     "otia_share_obs_gt_surr": float((g.otia_obs > g.otia_surr).mean()),
                     "pfc_median_obs_minus_surr": float((g.pfc_obs - g.pfc_surr).median()),
                     "otia_median_obs_minus_surr": float((g.otia_obs - g.otia_surr).median())})
    df = pd.DataFrame(rows)
    df.to_csv(out, index=False)
    return df


if __name__ == "__main__" and "--contrast-only" in __import__("sys").argv:
    print(contrast_by_matching().round(4).to_string(index=False))
