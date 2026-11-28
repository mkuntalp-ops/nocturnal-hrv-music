"""Production CLI pipeline for PhysioNet MIMIC-III Waveform Matched Subset."""

from __future__ import annotations

import argparse
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
import wfdb

from hrv_dynamics.cohorts import evaluate_cohort_hierarchy, process_wfdb_cohort
from hrv_dynamics.synthetic import (
    gen_asymmetric_autonomic,
    gen_coupled_lhpac,
    gen_linear_ar2,
)


def _synth_125hz_ecg_from_rr(rr_ms: np.ndarray, rng: np.random.Generator, fs_out: float = 125.0) -> np.ndarray:
    """Render realistic 1000 Hz PQRST morphology from beat RR intervals and decimate to ``fs_out``."""
    fs_hi = 1000.0
    step = max(1, int(round(fs_hi / fs_out)))
    r_times = 0.8 + np.cumsum(np.concatenate([[0.0], rr_ms / 1000.0]))
    n_hi = int(np.ceil((r_times[-1] + 1.2) * fs_hi))
    ecg_hi = rng.normal(0.0, 0.012, size=n_hi)

    half_w = int(0.32 * fs_hi)
    dt = np.arange(-half_w, half_w + 1, dtype=np.float64) / fs_hi
    pqrst = (
        0.12 * np.exp(-0.5 * ((dt + 0.16) / 0.025) ** 2)
        - 0.14 * np.exp(-0.5 * ((dt + 0.024) / 0.008) ** 2)
        + 1.25 * np.exp(-0.5 * (dt / 0.009) ** 2)
        - 0.25 * np.exp(-0.5 * ((dt - 0.024) / 0.009) ** 2)
        + 0.24 * np.exp(-0.5 * ((dt - 0.24) / 0.045) ** 2)
    )
    for tr in r_times:
        c = int(round(tr * fs_hi))
        lo, hi = c - half_w, c + half_w + 1
        if lo >= 0 and hi <= n_hi:
            ecg_hi[lo:hi] += pqrst
    return ecg_hi[::step]


def _build_dry_run_manifest(tmp_dir: Path) -> list[dict[str, object]]:
    """Create 20 synthetic 125 Hz WFDB ECG records simulating ICU survival vs mortality."""
    rng = np.random.default_rng(202)
    manifest: list[dict[str, object]] = []
    for i in range(20):
        rec_name = f"mimic3_sim_{i:02d}"
        outcome = 1 if i >= 10 else 0
        n_beats = 1350
        if outcome == 0:
            rr = 0.55 * gen_coupled_lhpac(n_beats, mod_depth=0.60, mean_rr=820.0, rng=rng) + 0.45 * gen_asymmetric_autonomic(
                n_beats, mean_rr=820.0, sd_rr=35.0, rng=rng
            )
            age = float(rng.normal(64.0, 8.0))
        else:
            rr = 0.65 * gen_linear_ar2(n_beats, mean_rr=815.0, sd_rr=34.0, rng=rng) + 0.35 * gen_coupled_lhpac(
                n_beats, mod_depth=0.05, mean_rr=815.0, rng=rng
            )
            age = float(rng.normal(66.0, 8.0))

        ecg = _synth_125hz_ecg_from_rr(rr, rng=rng, fs_out=125.0)
        wfdb.wrsamp(
            record_name=rec_name,
            fs=125,
            units=["mV"],
            sig_name=["II"],
            p_signal=ecg[:, None],
            write_dir=str(tmp_dir),
        )
        manifest.append(
            {
                "subject_id": rec_name,
                "record_prefix": str(tmp_dir / rec_name),
                "dataset": "mimic3_dryrun",
                "group": "Mortality" if outcome == 1 else "Survivor",
                "annotator": None,
                "age": age,
                "outcome": outcome,
            }
        )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description="Process MIMIC-III Matched WFDB records and evaluate locked HRV models.")
    parser.add_argument("--manifest", type=Path, help="CSV manifest (subject_id, record_prefix, outcome, ...)")
    parser.add_argument("--out-dir", type=Path, default=None, help="Output directory for CSV tables")
    parser.add_argument("--max-hours", type=float, default=24.0, help="Truncate initial ICU stay to max hours")
    parser.add_argument("--quiescent-top-k", type=int, default=3)
    parser.add_argument(
        "--quiescent-rank-by",
        choices=("drift", "slowest_hr"),
        default="drift",
        help="Rank stable windows by lowest drift (default) or by slowest HR (legacy; confounds HR-related outcomes)",
    )
    parser.add_argument(
        "--panel",
        choices=("protocol_v1", "legacy_step4"),
        default="protocol_v1",
        help="Named model configuration (protocol_v1 = pre-registered confirmatory panel)",
    )
    parser.add_argument(
        "--proposed-features",
        type=str,
        default=None,
        help="Comma-separated proposed-metric panel for M2/M3 (default: legacy Step 4 panel)",
    )
    parser.add_argument("--outcome-col", type=str, default="outcome")
    parser.add_argument("--covariates", type=str, default="age", help="Comma-separated clinical covariates")
    parser.add_argument("--no-parabolic", action="store_true", help="Disable parabolic sub-sample R-peak interpolation")
    parser.add_argument("--dry-run", action="store_true", help="Run end-to-end synthetic 125 Hz WFDB validation")
    args = parser.parse_args()

    covs = [c.strip() for c in args.covariates.split(",") if c.strip()]
    prop = [c.strip() for c in args.proposed_features.split(",") if c.strip()] if args.proposed_features else None
    max_sec = float(args.max_hours) * 3600.0 if args.max_hours and args.max_hours > 0 else None

    if args.dry_run:
        with tempfile.TemporaryDirectory() as td_str:
            td = Path(td_str)
            manifest = _build_dry_run_manifest(td)
            df_win, df_subj, df_qc = process_wfdb_cohort(
                manifest,
                window_selection="quiescent",
                quiescent_top_k=args.quiescent_top_k,
                quiescent_rank_by=args.quiescent_rank_by,
                use_parabolic=not args.no_parabolic,
                max_duration_sec=max_sec,
            )
            df_res, _ = evaluate_cohort_hierarchy(
                df_subj,
                outcome_col="outcome",
                covariates=["age"],
                n_splits=5,
                n_boot=200,
                seed=42,
                proposed_features=prop,
                panel=args.panel,
            )
            if args.out_dir is not None:
                args.out_dir.mkdir(parents=True, exist_ok=True)
                df_qc.to_csv(args.out_dir / "mimic3_qc_summary.csv", index=False)
                df_win.to_csv(args.out_dir / "mimic3_window_features.csv", index=False)
                df_subj.to_csv(args.out_dir / "mimic3_subject_features.csv", index=False)
                df_res.to_csv(args.out_dir / "mimic3_model_comparison.csv", index=False)

            print(f"[MIMIC-III dry-run] subjects={len(df_subj)}/{len(df_qc)}, windows={len(df_win)}")
            print(df_res[["model", "auc", "delta_auc", "delong_p", "continuous_nri"]].round(4).to_string(index=False))
        return

    if args.manifest is None:
        parser.error("--manifest is required unless --dry-run is specified")

    df_man = pd.read_csv(args.manifest)
    if "dataset" not in df_man.columns:
        df_man["dataset"] = "mimic3wdb"
    if "group" not in df_man.columns:
        df_man["group"] = df_man[args.outcome_col].astype(str) if args.outcome_col in df_man.columns else "ICU"
    if "annotator" not in df_man.columns:
        df_man["annotator"] = None
    manifest = df_man.to_dict(orient="records")

    out_dir = args.out_dir or Path("results/mimic3")
    out_dir.mkdir(parents=True, exist_ok=True)
    df_win, df_subj, df_qc = process_wfdb_cohort(
        manifest,
        window_selection="quiescent",
        quiescent_top_k=args.quiescent_top_k,
        quiescent_rank_by=args.quiescent_rank_by,
        use_parabolic=not args.no_parabolic,
        max_duration_sec=max_sec,
    )
    df_qc.to_csv(out_dir / "mimic3_qc_summary.csv", index=False)
    df_win.to_csv(out_dir / "mimic3_window_features.csv", index=False)
    df_subj.to_csv(out_dir / "mimic3_subject_features.csv", index=False)

    if not df_subj.empty and args.outcome_col in df_subj.columns:
        df_res, _ = evaluate_cohort_hierarchy(
            df_subj, outcome_col=args.outcome_col, covariates=covs, proposed_features=prop, panel=args.panel
        )
        df_res.to_csv(out_dir / "mimic3_model_comparison.csv", index=False)
        print(df_res.round(4).to_string(index=False))
    else:
        print(f"Saved MIMIC-III QC/features to {out_dir} (n_subj={len(df_subj)})")


if __name__ == "__main__":
    main()
