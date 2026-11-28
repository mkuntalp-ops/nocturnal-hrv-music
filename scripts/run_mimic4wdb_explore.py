"""mimic4wdb x MIMIC-IV exploratory analysis (docs/mimic4wdb_kesif_plani.md v1.0).

Stage ``process`` (plan section 10, step 3) is outcome-blind: it reads only the outcome-free
manifest and the open-access waveforms, and writes frozen signal tables with SHA256 digests.
Stage ``analyze`` (step 4, approved 2026-11-24) verifies the frozen digests, merges the MIMIC-IV
outcomes, and runs sections 7.1-7.4 (src/hrv_dynamics/mimic4wdb_analysis.py). Subject-level
tables stay in data/derived/mimic4wdb/; only aggregate tables go to results/.

All parameters below are fixed by the plan (section 6) and must not be tuned on this data.
Printed output is aggregate only (plan section 8).

Usage:
    python scripts/run_mimic4wdb_explore.py --stage process \
        --manifest data/derived/mimic4wdb/manifest.csv --out-dir data/derived/mimic4wdb [--workers 8]
    python scripts/run_mimic4wdb_explore.py --stage analyze --mimic-dir "/Volumes/KIOXIA/Datasets/mimic 4"
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import wfdb

from hrv_dynamics.cohorts import process_wfdb_cohort
from hrv_dynamics import mimic4wdb_analysis as ana

# Plan section 6 (fixed).
PROCESS_PARAMS = {
    "window_sec": 900.0,
    "max_artifact_frac": 0.05,
    "min_beats": 550,
    "window_selection": "quiescent",
    "quiescent_top_k": 3,
    "quiescent_rank_by": "drift",
    "use_parabolic": True,
    "wfdb_reader": "multifreq",
}
MIN_WINDOWS = 2
OUTPUT_NAMES = ("windows.csv", "subjects.csv", "qc.csv", "hr_agreement_windows.csv")


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def monitor_hr_in_windows(record_prefix: str, windows: pd.DataFrame) -> pd.DataFrame:
    """Median bedside-monitor HR ('HR [bpm]', numerics CSV) inside each window [start_sec, end_sec].

    Numerics ``time`` is in counter ticks; seconds = (time - base_counter) / counter_freq.
    """
    hdr = wfdb.rdheader(record_prefix)
    cf = float(hdr.counter_freq) if hdr.counter_freq else float(hdr.fs)
    base = float(hdr.base_counter or 0.0)
    num_path = Path(record_prefix).with_name(Path(record_prefix).name + "n.csv.gz")
    out = windows[["subject_id", "window_idx", "start_sec", "end_sec", "mean_rr"]].copy()
    out["ecg_hr_bpm"] = 60000.0 / out["mean_rr"]
    out["monitor_hr_bpm"] = np.nan
    out["monitor_hr_n"] = 0
    if not num_path.exists():
        return out
    num = pd.read_csv(num_path, usecols=["time", "HR [bpm]"])
    t = (num["time"].to_numpy(dtype=float) - base) / cf
    hr = num["HR [bpm]"].to_numpy(dtype=float)
    for i, w in out.iterrows():
        m = (t >= w.start_sec) & (t <= w.end_sec) & np.isfinite(hr)
        out.at[i, "monitor_hr_n"] = int(m.sum())
        if m.any():
            out.at[i, "monitor_hr_bpm"] = float(np.median(hr[m]))
    return out


def _process_one(args: tuple[int, dict]) -> dict:
    idx, entry = args
    t0 = time.time()
    df_win, df_subj, df_qc = process_wfdb_cohort([entry], rng_index_offset=idx, **PROCESS_PARAMS)
    hr = monitor_hr_in_windows(entry["record_prefix"], df_win) if not df_win.empty else pd.DataFrame()
    return {"idx": idx, "win": df_win, "subj": df_subj, "qc": df_qc, "hr": hr, "sec": time.time() - t0}


def stage_process(manifest_path: Path, out_dir: Path, workers: int, limit: int | None) -> None:
    sha_file = manifest_path.with_suffix(".csv.sha256")
    expected = sha_file.read_text().split()[0]
    if _sha256(manifest_path) != expected:
        raise RuntimeError("Manifest SHA256 does not match its frozen digest")
    existing = [n for n in OUTPUT_NAMES if (out_dir / n).exists()]
    if existing and limit is None:
        raise FileExistsError(f"Frozen outputs already exist in {out_dir}: {existing}")

    man = pd.read_csv(manifest_path, dtype={"subject_id": str})
    entries = man.to_dict("records")
    for e in entries:
        e["annotator"] = None
    if limit is not None:
        entries = entries[:limit]

    t_start = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_process_one, (i, e)) for i, e in enumerate(entries)]
        for k, f in enumerate(as_completed(futs), 1):
            results.append(f.result())
            if k % 10 == 0 or k == len(futs):
                print(f"[{time.strftime('%H:%M:%S')}] {k}/{len(futs)} records processed", flush=True)
    results.sort(key=lambda r: r["idx"])

    cat = lambda key: pd.concat([r[key] for r in results if not r[key].empty], ignore_index=True)  # noqa: E731
    df_win, df_subj, df_qc, df_hr = cat("win"), cat("subj"), cat("qc"), cat("hr")
    df_qc["meets_min_windows"] = df_qc["n_selected_windows"] >= MIN_WINDOWS

    if limit is not None:
        print(f"TRIAL (limit={limit}): nothing written. seconds per record: "
              f"{[round(r['sec'], 1) for r in results]}")
        _print_summary(df_qc, df_hr)
        return

    out_dir.mkdir(parents=True, exist_ok=True)
    digests = {}
    for name, df in zip(OUTPUT_NAMES, (df_win, df_subj, df_qc, df_hr)):
        p = out_dir / name
        df.to_csv(p, index=False)
        digests[name] = _sha256(p)
        p.with_suffix(".csv.sha256").write_text(f"{digests[name]}  {name}\n")
    run = {
        "stage": "process",
        "plan": "docs/mimic4wdb_kesif_plani.md v1.0",
        "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_sec": round(time.time() - t_start, 1),
        "manifest_sha256": expected,
        "script_sha256": _sha256(Path(__file__)),
        "params": {**PROCESS_PARAMS, "min_windows": MIN_WINDOWS},
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "wfdb": wfdb.__version__,
        "outputs_sha256": digests,
        "n_records": len(entries),
    }
    (out_dir / "process_run.json").write_text(json.dumps(run, indent=2))
    _print_summary(df_qc, df_hr)
    print(f"wall time {run['wall_sec'] / 60:.1f} min; outputs frozen in {out_dir}")


def _print_summary(df_qc: pd.DataFrame, df_hr: pd.DataFrame) -> None:
    """Aggregate QC only (no rows)."""
    print(f"records: {len(df_qc)}; fs values: {sorted(df_qc['fs_hz'].round(2).dropna().unique().tolist())}")
    print(f"selected windows per record: {df_qc['n_selected_windows'].value_counts().sort_index().to_dict()}")
    print(f"clean windows before selection: median {df_qc['n_clean_windows'].median():.0f}, "
          f"IQR {df_qc['n_clean_windows'].quantile(.25):.0f}-{df_qc['n_clean_windows'].quantile(.75):.0f}")
    print(f">= {MIN_WINDOWS} windows: {int(df_qc['meets_min_windows'].sum())} / {len(df_qc)}")
    print(f"finite ECG II hours: median {(df_qc['finite_sec'] / 3600).median():.1f}")
    if not df_hr.empty:
        ok = df_hr.dropna(subset=["monitor_hr_bpm", "ecg_hr_bpm"])
        d = ok["ecg_hr_bpm"] - ok["monitor_hr_bpm"]
        if len(d) > 1:
            print(f"HR agreement (ECG - monitor), {len(d)} windows: bias {d.mean():.2f} bpm, "
                  f"LoA {d.mean() - 1.96 * d.std(ddof=1):.2f} to {d.mean() + 1.96 * d.std(ddof=1):.2f}; "
                  f"|diff| > 5 bpm: {int((d.abs() > 5).sum())}")


RESULT_NAMES = ("flow", "hr_agreement", "descriptives", "correlations", "cox", "delta_c", "sensitivity")


def _mimic_file(mimic_dir: Path, rel: str) -> Path:
    for d in sorted(mimic_dir.glob("physionet.org*")):
        p = d / "files" / "mimiciv" / "3.1" / rel
        if p.exists():
            return p
    raise FileNotFoundError(rel)


def _check_digest(path: Path) -> str:
    expected = path.with_suffix(".csv.sha256").read_text().split()[0]
    if _sha256(path) != expected:
        raise RuntimeError(f"{path.name}: SHA256 does not match the frozen digest")
    return expected


def _physionet_reference(root: Path) -> pd.DataFrame:
    """Development-cohort medians (PhysioNet) for side-by-side description (plan 7.2)."""
    rows = []
    feat = root / "results" / "physionet_subject_features.csv"
    uni = root / "results" / "physionet_refinement_univariate.csv"
    for f in (feat, uni):
        if not f.exists():  # physionet_* files are local outputs of scripts/run_physionet_pilot.py, not tracked in Git
            warnings.warn(f"{f.name} not found: PhysioNet reference rows omitted from descriptives "
                          "(run scripts/run_physionet_pilot.py first to include them)", stacklevel=2)
    if feat.exists():
        f = pd.read_csv(feat)
        for (ds, grp), g in f.groupby(["dataset", "group"]):
            for c in ("mean_rr", "sdnn", "rmssd"):
                rows.append({"cohort": f"physionet_{ds}_{grp} (all-window median view)", "metric": c,
                             "n": int(g[c].notna().sum()), "median": g[c].median(),
                             "q1": g[c].quantile(0.25), "q3": g[c].quantile(0.75)})
    if uni.exists():
        u = pd.read_csv(uni)
        u = u[(u.metric == "pfc_rms_multi") & (u.window_view == "Step3_All12_Median")]
        names = {"NSR_vs_CHF": ("NSR", "CHF"), "Young_vs_Elderly": ("Young", "Elderly")}
        for r in u.itertuples():
            ref, case = names.get(r.task, ("ref", "case"))
            for grp, val in ((ref, r.med_ref), (case, r.med_case)):
                rows.append({"cohort": f"physionet_{grp} (Step3 all-window median view)", "metric": "pfc_rms_multi",
                             "n": np.nan, "median": val, "q1": np.nan, "q3": np.nan})
    return pd.DataFrame(rows)


def stage_analyze(out_dir: Path, mimic_dir: Path, results_dir: Path) -> None:
    targets = {k: results_dir / f"mimic4wdb_explore_{k}.csv" for k in RESULT_NAMES}
    existing = [p.name for p in targets.values() if p.exists()]
    if existing:
        raise FileExistsError(f"Analysis outputs already exist (frozen): {existing}")
    digests = {n: _check_digest(out_dir / n) for n in ("manifest.csv", *OUTPUT_NAMES)}

    man = pd.read_csv(out_dir / "manifest.csv", dtype={"subject_id": str})
    qc = pd.read_csv(out_dir / "qc.csv", dtype={"subject_id": str})[["subject_id", "n_selected_windows"]]
    subj = pd.read_csv(out_dir / "subjects.csv", dtype={"subject_id": str})
    metric_cols = [ana.FOCUS, *ana.COMPARATORS, *[c for c in ana.DESCRIPTIVE_ONLY if c in subj.columns]]
    d = man.merge(qc, on="subject_id", how="left").merge(subj[["subject_id", *metric_cols]], on="subject_id", how="left")
    d["female"] = np.where(d["sex"].isna(), np.nan, (d["sex"] == "F").astype(float))

    # Outcomes (credentialed; never printed row-level).
    adm = pd.read_csv(_mimic_file(mimic_dir, "hosp/admissions.csv.gz"),
                      usecols=["hadm_id", "deathtime", "hospital_expire_flag"], parse_dates=["deathtime"])
    pat = pd.read_csv(_mimic_file(mimic_dir, "hosp/patients.csv.gz"), usecols=["subject_id", "dod"], parse_dates=["dod"])
    pat["subject_id"] = pat["subject_id"].astype(str)
    d = d.merge(adm, on="hadm_id", how="left").merge(pat, on="subject_id", how="left")
    d = ana.derive_outcomes(d)

    out = ana.run_all(d)
    hr = pd.read_csv(out_dir / "hr_agreement_windows.csv", dtype={"subject_id": str})
    hr = hr[hr.subject_id.isin(set(out["analysis_table"].subject_id))].dropna(subset=["monitor_hr_bpm"])
    diff = hr.ecg_hr_bpm - hr.monitor_hr_bpm
    out["hr_agreement"] = pd.DataFrame([{
        "cohort": "primary", "n_windows": len(diff), "n_subjects": hr.subject_id.nunique(),
        "bias_bpm": diff.mean(), "sd_bpm": diff.std(ddof=1),
        "loa_low": diff.mean() - 1.96 * diff.std(ddof=1), "loa_high": diff.mean() + 1.96 * diff.std(ddof=1),
        "n_abs_diff_gt5": int((diff.abs() > 5).sum())}])
    out["descriptives"] = pd.concat([out["descriptives"], _physionet_reference(Path(__file__).resolve().parents[1])],
                                    ignore_index=True)

    results_dir.mkdir(parents=True, exist_ok=True)
    res_digests = {}
    for k, p in targets.items():
        ana.suppress_small_counts(out[k]).to_csv(p, index=False)  # small cells: SMALL_CELL_LABEL
        res_digests[p.name] = _sha256(p)
    at = out_dir / "analysis_table.csv"
    if at.exists():
        raise FileExistsError(at)
    out["analysis_table"].to_csv(at, index=False)
    (out_dir / "analysis_run.json").write_text(json.dumps({
        "stage": "analyze", "plan": "docs/mimic4wdb_kesif_plani.md v1.0",
        "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "inputs_sha256": digests, "script_sha256": _sha256(Path(__file__)),
        "module_sha256": _sha256(Path(ana.__file__)), "results_sha256": res_digests,
        "analysis_table_sha256": _sha256(at), "n_boot_hr": ana.N_BOOT_HR, "n_boot_dc": ana.N_BOOT_DC,
        "n_death_time_adjusted_to_0.5d": int(d.loc[d.alive_at_landmark, "death_time_adjusted"].sum()),
        "python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__,
    }, indent=2))

    # Aggregate output only.
    pd.set_option("display.width", 200)
    print(out["flow"].to_string(index=False))
    print(out["hr_agreement"].round(2).to_string(index=False))
    c = out["cox"]
    print(c[["model", "term", "n", "n_events", "hr", "hr_wald_low", "hr_wald_high", "hr_boot_low", "hr_boot_high",
             "ph_p", "converged", "n_boot_failed"]].round(3).to_string(index=False))
    print(out["delta_c"].round(4).to_string(index=False))
    print(out["correlations"].round(3).to_string(index=False))
    s = out["sensitivity"]
    s = s[(s.term == ana.FOCUS) | (s.model == "not_run")]
    print(s[[c for c in ("analysis", "model", "term", "n", "n_events", "hr", "hr_wald_low", "hr_wald_high",
                         "hr_boot_low", "hr_boot_high", "converged") if c in s.columns]].round(3).to_string(index=False))
    print(f"death times adjusted to 0.5 d: {int(d.loc[d.alive_at_landmark, 'death_time_adjusted'].sum())}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("process", "analyze"), required=True)
    ap.add_argument("--manifest", type=Path, default=Path("data/derived/mimic4wdb/manifest.csv"))
    ap.add_argument("--out-dir", type=Path, default=Path("data/derived/mimic4wdb"))
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--limit", type=int, default=None, help="Trial run on the first N records; writes nothing")
    ap.add_argument("--mimic-dir", type=Path, default=None, help="MIMIC-IV 3.1 root (analyze stage)")
    ap.add_argument("--results-dir", type=Path, default=Path("results"))
    args = ap.parse_args()
    if args.stage == "analyze":
        if args.mimic_dir is None:
            raise SystemExit("--mimic-dir is required for the analyze stage")
        stage_analyze(args.out_dir, args.mimic_dir, args.results_dir)
        return
    stage_process(args.manifest, args.out_dir, args.workers, args.limit)


if __name__ == "__main__":
    main()
