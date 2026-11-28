"""OTIA tie audit (hakem R1.5): equal-RR ("tie") rates at each processing stage. Outcome-free.

Sample: every analysed patient (>= 2 windows) with a non-zero saved window-median tie rate, plus 40 randomly
selected patients with zero tie rate (seed 7). For each patient, the 00:00-06:00 span of the lead used is
re-read and R peaks are detected twice: on the integer sample grid (no parabolic refinement) and with
parabolic refinement (the analysis setting). Reported per stage:
  - frac_rr_on_grid: fraction of RR intervals that are exact multiples of the sampling period (1000/fs ms),
  - triplet_tie_rate: OTIA's tie rate (fraction of length-3 patterns containing an equal pair, tol 1e-9 ms),
on the whole night RR series (before windowing/cleaning), and the saved window-median `otia_tie_rate`
(after ectopic cleaning and PCHIP interpolation).
Subject-level output: data/derived/music/audit/otia_tie_audit_subjects.csv; aggregate: results/music_otia_tie_audit.csv.

Usage: python scripts/music_otia_tie_audit.py [--workers 8]
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from hrv_dynamics.otia import _encode_weak_d3
from hrv_dynamics.preprocessing import load_wfdb_ecg_rr_runs

ROOT = Path(__file__).resolve().parents[1]


def _stats(rr: np.ndarray, fs: float) -> tuple[float, float]:
    if rr.size < 3:
        return float("nan"), float("nan")
    step = 1000.0 / fs
    on_grid = np.abs(rr / step - np.round(rr / step)) < 1e-6
    _, tie = _encode_weak_d3(rr, tie_tol=1e-9)
    return float(on_grid.mean()), float(tie)


def audit_one(args: tuple[str, str, str, float, float, float]) -> dict:
    sid, prefix, lead, start, dur, saved_tie = args
    row = {"subject_id": sid, "lead": lead, "saved_window_median_tie_rate": saved_tie}
    for label, par in (("grid", False), ("refined", True)):
        r = load_wfdb_ecg_rr_runs(prefix, channel=lead, start_sec=start, duration_sec=dur, min_run_sec=810.0,
                                  use_parabolic=par)
        rr = np.concatenate([x["rr_ms"] for x in r["runs"]]) if r["runs"] else np.array([])
        rr = rr[(rr >= 300) & (rr <= 2000)]
        g, t = _stats(rr, r["fs"])
        row[f"{label}_frac_rr_on_grid"] = g
        row[f"{label}_triplet_tie_rate"] = t
        row[f"{label}_n_rr"] = int(rr.size)
    return row


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    man = pd.read_csv(ROOT / "data/derived/music/manifest.csv", dtype={"subject_id": str}).set_index("subject_id")
    qc = pd.read_csv(ROOT / "data/derived/music/process/qc.csv", dtype={"subject_id": str}).set_index("subject_id")
    subj = pd.read_csv(ROOT / "data/derived/music/process/subjects.csv", dtype={"subject_id": str}).set_index("subject_id")
    ok = qc.index[qc.n_selected_windows >= 2]
    tie = subj.loc[ok, "otia_tie_rate"]
    pos = list(tie.index[tie > 0])
    zero = list(pd.Series(tie.index[tie == 0]).sample(n=40, random_state=7))
    tasks = [(sid, man.loc[sid, "record_prefix"], qc.loc[sid, "ecg_channel"], float(man.loc[sid, "read_start_sec"]),
              float(man.loc[sid, "read_duration_sec"]), float(tie.loc[sid])) for sid in pos + zero]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        rows = list(ex.map(audit_one, tasks))
    df = pd.DataFrame(rows)
    df["group"] = np.where(df.saved_window_median_tie_rate > 0, "saved_tie_rate>0", "saved_tie_rate=0")
    out_dir = ROOT / "data/derived/music/audit"
    out_dir.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_dir / "otia_tie_audit_subjects.csv", index=False)
    cols = ["saved_window_median_tie_rate", "grid_frac_rr_on_grid", "grid_triplet_tie_rate",
            "refined_frac_rr_on_grid", "refined_triplet_tie_rate"]
    def q1(s: pd.Series) -> float:
        return float(s.quantile(.25))

    def q3(s: pd.Series) -> float:
        return float(s.quantile(.75))

    agg = df.groupby("group")[cols].agg(["median", q1, q3, "max"])
    agg.columns = [f"{c}_{s}" for c, s in agg.columns]
    agg.insert(0, "n", df.groupby("group").size())
    agg.reset_index().to_csv(ROOT / "results/music_otia_tie_audit.csv", index=False)
    print(agg.T.round(4).to_string())
    print("n analysed with ties > 0:", len(pos), "of", len(ok))
    print("Spearman saved tie rate vs refined_frac_rr_on_grid:",
          round(df.saved_window_median_tie_rate.corr(df.refined_frac_rr_on_grid, method="spearman"), 3))


if __name__ == "__main__":
    main()
