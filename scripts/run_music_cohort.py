"""MUSIC x protocol v2 (docs/music_protokol_v2.md), outcome-blind signal processing stage.

Stage ``process`` reads only the outcome-free manifest (data/derived/music/manifest.csv, digest
checked) and the Holter WFDB records, processes the 00:00-06:00 night span of each eligible record
(protocol sections 5-6), and freezes windows/subjects/qc tables with SHA256 digests.

Stage ``analyze`` verifies the frozen manifest and processing digests, then reads the outcome
columns of subject-info.csv for the first time and runs protocol sections 7-9
(src/hrv_dynamics/music_analysis.py). Subject-level tables go to data/derived/music/analysis/,
aggregate tables to results/music_*.csv. Running it on the real data needs the researcher's
explicit approval.

All parameters are fixed by protocol section 6 and must not be tuned on this data.
Printed output is aggregate only.

Usage:
    python scripts/run_music_cohort.py --stage process --manifest data/derived/music/manifest.csv \
        --out-dir data/derived/music/process [--workers 8] [--limit 3]
    python scripts/run_music_cohort.py --stage analyze --music-dir /Volumes/KIOXIA/Datasets/music/1.0.1 \
        [--protocol v3]   # v3: OTIA (docs/music_protokol_v3_otia.md); outputs results/music_v3_*
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import wfdb

from hrv_dynamics.cohorts import process_wfdb_cohort
from hrv_dynamics import music_analysis as ana
from hrv_dynamics.music_protocol import read_subject_outcomes

# Protocol v2 section 6 (fixed).
PROCESS_PARAMS = {
    "window_sec": 900.0,
    "max_artifact_frac": 0.05,
    "min_beats": 550,
    "max_windows": 12,
    "window_selection": "all",  # >12 clean windows -> 12 evenly spaced (np.linspace)
    "use_parabolic": True,
    "wfdb_reader": "multifreq",
    "lead_fallback_min_windows": 2,
}
MIN_WINDOWS = 2
OUTPUT_NAMES = ("windows.csv", "subjects.csv", "qc.csv")
PROTOCOL = "docs/music_protokol_v2.md (frozen 2026-11-24)"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def eligible_entries(man: pd.DataFrame) -> list[dict]:
    """Protocol section 5 steps 1-3 plus a night span inside the recording."""
    m = ((man["holter_available"] == 1) & man["has_record"].astype(bool) & (man["excl_rhythm"] == 0)
         & (man["excl_device"] == 0) & (man["read_duration_sec"] > 0))
    keep = ["subject_id", "record_prefix", "dataset", "group", "ecg_channel", "read_start_sec", "read_duration_sec"]
    entries = man.loc[m, keep].to_dict("records")
    for e in entries:
        e["annotator"] = None
    return entries


def _process_one(args: tuple[int, dict]) -> dict:
    idx, entry = args
    t0 = time.time()
    df_win, df_subj, df_qc = process_wfdb_cohort([entry], rng_index_offset=idx, **PROCESS_PARAMS)
    return {"idx": idx, "win": df_win, "subj": df_subj, "qc": df_qc, "sec": time.time() - t0}


def _print_summary(df_qc: pd.DataFrame) -> None:
    """Aggregate QC only (no rows)."""
    print(f"records: {len(df_qc)}; fs values: {sorted(df_qc['fs_hz'].round(2).dropna().unique().tolist())}")
    print(f"selected windows per record: {df_qc['n_selected_windows'].value_counts().sort_index().to_dict()}")
    # n_clean_windows is counted after the cap at max_windows; lead_clean_windows holds pre-cap counts.
    used_counts = []
    for lead, lc in zip(df_qc["ecg_channel"], df_qc.get("lead_clean_windows", pd.Series([""] * len(df_qc)))):
        d = dict(kv.split(":") for kv in str(lc).split(";") if ":" in kv)
        used_counts.append(float(d.get(str(lead), np.nan)))
    pre = pd.Series(used_counts)
    print(f"clean night windows of the lead used (before the cap at {PROCESS_PARAMS['max_windows']}): "
          f"median {pre.median():.0f}, IQR {pre.quantile(.25):.0f}-{pre.quantile(.75):.0f}")
    print(f"hours read: median {(df_qc['read_sec'] / 3600).median():.2f}, min {(df_qc['read_sec'] / 3600).min():.2f}")
    print(f">= {MIN_WINDOWS} windows: {int(df_qc['meets_min_windows'].sum())} / {len(df_qc)}")
    print(f"lead used: {df_qc['ecg_channel'].value_counts(dropna=False).to_dict()}")
    if "lead_fallback_exhausted" in df_qc.columns:
        print(f"lead fallback exhausted: {int(df_qc['lead_fallback_exhausted'].fillna(False).astype(bool).sum())}")


def stage_process(manifest_path: Path, out_dir: Path, workers: int, limit: int | None) -> None:
    expected = (manifest_path.parent / "manifest.sha256").read_text().split()[0]
    if _sha256(manifest_path) != expected:
        raise RuntimeError("Manifest SHA256 does not match its frozen digest")
    existing = [n for n in OUTPUT_NAMES if (out_dir / n).exists()]
    if existing and limit is None:
        raise FileExistsError(f"Frozen outputs already exist in {out_dir}: {existing}")

    man = pd.read_csv(manifest_path, dtype={"subject_id": str})
    entries = eligible_entries(man)
    if limit is not None:
        entries = entries[:limit]

    t_start = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_process_one, (i, e)) for i, e in enumerate(entries)]
        for k, f in enumerate(as_completed(futs), 1):
            results.append(f.result())
            if k % 20 == 0 or k == len(futs):
                print(f"[{time.strftime('%H:%M:%S')}] {k}/{len(futs)} records processed", flush=True)
    results.sort(key=lambda r: r["idx"])

    cat = lambda key: pd.concat([r[key] for r in results if not r[key].empty], ignore_index=True)  # noqa: E731
    df_win, df_subj, df_qc = cat("win"), cat("subj"), cat("qc")
    df_qc["meets_min_windows"] = df_qc["n_selected_windows"] >= MIN_WINDOWS

    if limit is not None:
        print(f"TRIAL (limit={limit}): nothing written. seconds per record: "
              f"{[round(r['sec'], 1) for r in results]}")
        print(f"subject columns: {list(df_subj.columns)}")
        print(f"qc columns: {list(df_qc.columns)}")
        _print_summary(df_qc)
        return

    out_dir.mkdir(parents=True, exist_ok=True)
    digests = {}
    for name, df in zip(OUTPUT_NAMES, (df_win, df_subj, df_qc)):
        p = out_dir / name
        df.to_csv(p, index=False)
        digests[name] = _sha256(p)
        p.with_suffix(".csv.sha256").write_text(f"{digests[name]}  {name}\n")
    run = {
        "stage": "process",
        "protocol": PROTOCOL,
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
    _print_summary(df_qc)
    print(f"wall time {run['wall_sec'] / 60:.1f} min; outputs frozen in {out_dir}")


RESULT_PREFIX = "music_"
# protocol -> (results prefix, analysis function, primary summary key)
PROTOCOLS = {
    "v2": (RESULT_PREFIX, ana.run_music_analysis, "primary_all_cause_death_M3_vs_M1"),
    "v3": ("music_v3_", ana.run_music_analysis_v3, "primary_all_cause_death_M3_OTIA_vs_M1"),
}
SUBJECT_LEVEL_TABLES = ("analysis_table", "mi_per_imputation")


def _check_digest(path: Path, digest_file: Path) -> str:
    expected = digest_file.read_text().split()[0]
    if _sha256(path) != expected:
        raise RuntimeError(f"{path.name}: SHA256 does not match the frozen digest")
    return expected


def stage_analyze(manifest_path: Path, process_dir: Path, music_dir: Path, analysis_dir: Path,
                  results_dir: Path, n_boot_dc: int = ana.N_BOOT_DC, n_boot_hr: int = ana.N_BOOT_HR,
                  n_imputations: int = ana.N_IMPUTATIONS, n_boot_mi: int = ana.N_BOOT_MI,
                  force_mi: bool = False, protocol: str = "v2") -> dict:
    if protocol not in PROTOCOLS:
        raise ValueError(f"protocol must be one of {sorted(PROTOCOLS)}")
    prefix, run_fn, primary_key = PROTOCOLS[protocol]
    summary_path = results_dir / f"{prefix}primary_assessment.json"
    if summary_path.exists() or (analysis_dir / "analysis_table.csv").exists():
        raise FileExistsError("MUSIC analysis outputs already exist; refusing to overwrite")
    digests = {"manifest.csv": _check_digest(manifest_path, manifest_path.parent / "manifest.sha256")}
    for name in OUTPUT_NAMES:
        p = process_dir / name
        digests[name] = _check_digest(p, p.with_suffix(".csv.sha256"))
    man = pd.read_csv(manifest_path, dtype={"subject_id": str})
    qc = pd.read_csv(process_dir / "qc.csv", dtype={"subject_id": str})
    subj = pd.read_csv(process_dir / "subjects.csv", dtype={"subject_id": str})
    outcomes = read_subject_outcomes(music_dir / "subject-info.csv")  # first outcome read

    t0 = time.time()
    tables, summary = run_fn(man, qc, subj, outcomes, n_boot_dc=n_boot_dc, n_boot_hr=n_boot_hr,
                             n_imputations=n_imputations, n_boot_mi=n_boot_mi, force_mi=force_mi)
    analysis_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    written = {}
    for name, df in tables.items():
        p = (analysis_dir / f"{name}.csv") if name in SUBJECT_LEVEL_TABLES else (results_dir / f"{prefix}{name}.csv")
        df.to_csv(p, index=False)
        written[str(p)] = _sha256(p)
    summary["run"] = {
        "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_sec": round(time.time() - t0, 1),
        "input_sha256": digests,
        "script_sha256": _sha256(Path(__file__)),
        "analysis_module_sha256": _sha256(Path(ana.__file__)),
        "n_boot_dc": n_boot_dc, "n_boot_hr": n_boot_hr, "n_imputations": n_imputations, "n_boot_mi": n_boot_mi,
        "python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__,
        "outputs_sha256": written,
    }
    summary_path.write_text(json.dumps(summary, indent=2))
    print(tables["flow"].to_string(index=False))
    print(json.dumps({k: summary[k] for k in ("n_analysis", "n_events_death", primary_key,
                                              "ntprobnp_rule", "complete_case")}, indent=2, default=str))
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--stage", choices=["process", "analyze"], required=True)
    ap.add_argument("--music-dir", type=Path, default=Path(os.environ.get("MUSIC_DIR", "/Volumes/KIOXIA/Datasets/music/1.0.1")))
    ap.add_argument("--protocol", choices=sorted(PROTOCOLS), default="v2",
                    help="v2: PFC (docs/music_protokol_v2.md); v3: OTIA (docs/music_protokol_v3_otia.md)")
    ap.add_argument("--analysis-dir", type=Path, default=None,
                    help="default data/derived/music/analysis (v2) or data/derived/music/analysis_v3 (v3)")
    ap.add_argument("--results-dir", type=Path, default=Path("results"))
    ap.add_argument("--manifest", type=Path, default=Path("data/derived/music/manifest.csv"))
    ap.add_argument("--out-dir", type=Path, default=Path("data/derived/music/process"))
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=None, help="trial run on the first N records; writes nothing")
    args = ap.parse_args()
    if args.stage == "process":
        stage_process(args.manifest, args.out_dir, args.workers, args.limit)
    else:
        adir = args.analysis_dir or Path("data/derived/music/analysis" + ("" if args.protocol == "v2" else "_v3"))
        stage_analyze(args.manifest, args.out_dir, args.music_dir, adir, args.results_dir, protocol=args.protocol)


if __name__ == "__main__":
    main()
