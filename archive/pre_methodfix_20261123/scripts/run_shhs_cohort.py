"""Production CLI pipeline for NSRR SHHS / MrOS / MESA Sleep (EDF + XML + outcomes)."""

from __future__ import annotations

import argparse
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

from hrv_dynamics.cohorts import evaluate_cohort_hierarchy, process_shhs_edf_manifest
from hrv_dynamics.preprocessing import write_minimal_edf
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


def _run_dry_run_fixture(tmp_dir: Path) -> tuple[Path, list[str]]:
    """Build 20 synthetic 125 Hz 18-min PSG EDF+XML subjects + survival outcomes."""
    rng = np.random.default_rng(101)
    rows = []
    for i in range(20):
        sid = f"shhs_sim_{i:02d}"
        outcome = 1 if i >= 10 else 0
        n_beats = 1350
        if outcome == 0:
            rr = 0.55 * gen_coupled_lhpac(n_beats, mod_depth=0.65, mean_rr=860.0, rng=rng) + 0.45 * gen_asymmetric_autonomic(
                n_beats, mean_rr=860.0, sd_rr=38.0, rng=rng
            )
            tte = float(rng.uniform(7.0, 12.0))
            age = float(rng.normal(63.0, 6.0))
        else:
            rr = 0.65 * gen_linear_ar2(n_beats, mean_rr=855.0, sd_rr=37.0, rng=rng) + 0.35 * gen_coupled_lhpac(
                n_beats, mod_depth=0.05, mean_rr=855.0, rng=rng
            )
            tte = float(rng.uniform(1.2, 5.5))
            age = float(rng.normal(65.0, 6.0))
        bmi = float(rng.normal(27.5 + 0.4 * outcome, 3.0))

        ecg = _synth_125hz_ecg_from_rr(rr, rng=rng, fs_out=125.0)
        edf_path = write_minimal_edf(tmp_dir / f"{sid}.edf", ecg, fs=125.0, label="ECG")
        dur_sec = float(ecg.size) / 125.0
        xml_path = tmp_dir / f"{sid}.xml"
        xml_path.write_text(
            "<PSGAnnotation><ScoredEvents>"
            f"<ScoredEvent><EventType>Stages|Stages</EventType><EventConcept>Stage 2 sleep|2</EventConcept>"
            f"<Start>0.0</Start><Duration>{dur_sec:.1f}</Duration></ScoredEvent>"
            "</ScoredEvents></PSGAnnotation>\n",
            encoding="utf-8",
        )
        rows.append(
            {
                "subject_id": sid,
                "edf_path": str(edf_path),
                "xml_path": str(xml_path),
                "ecg_channel": "ECG",
                "outcome": outcome,
                "time_to_event": tte,
                "age": age,
                "bmi": bmi,
            }
        )
    man_path = tmp_dir / "shhs_manifest.csv"
    pd.DataFrame(rows).to_csv(man_path, index=False)
    return man_path, ["age", "bmi"]


def main() -> None:
    parser = argparse.ArgumentParser(description="Process SHHS/NSRR EDF+XML cohort and evaluate locked HRV models.")
    parser.add_argument("--manifest", type=Path, help="CSV manifest (subject_id, edf_path, xml_path, outcome, ...)")
    parser.add_argument("--out-dir", type=Path, default=None, help="Output directory for CSV tables")
    parser.add_argument("--stages", type=str, default="N2,N3", help="Comma-separated sleep stages (e.g. N2,N3 or REM)")
    parser.add_argument("--min-stage-purity", type=float, default=0.80)
    parser.add_argument("--outcome-col", type=str, default="outcome")
    parser.add_argument("--time-col", type=str, default="time_to_event")
    parser.add_argument("--covariates", type=str, default="age,bmi", help="Comma-separated clinical covariates")
    parser.add_argument("--no-parabolic", action="store_true", help="Disable parabolic sub-sample R-peak interpolation")
    parser.add_argument("--dry-run", action="store_true", help="Run end-to-end synthetic 125 Hz EDF+XML validation")
    args = parser.parse_args()

    target_stages = tuple(s.strip().upper() for s in args.stages.split(",") if s.strip())
    covs = [c.strip() for c in args.covariates.split(",") if c.strip()]

    if args.dry_run:
        with tempfile.TemporaryDirectory() as td_str:
            td = Path(td_str)
            man_path, covs = _run_dry_run_fixture(td)
            df_win, df_subj, df_qc = process_shhs_edf_manifest(
                man_path,
                target_stages=target_stages,
                min_stage_purity=args.min_stage_purity,
                use_parabolic=not args.no_parabolic,
            )
            df_res, _ = evaluate_cohort_hierarchy(
                df_subj,
                outcome_col="outcome",
                covariates=covs,
                time_col="time_to_event",
                n_splits=5,
                n_boot=200,
                seed=42,
            )
            if args.out_dir is not None:
                args.out_dir.mkdir(parents=True, exist_ok=True)
                df_qc.to_csv(args.out_dir / "shhs_qc_summary.csv", index=False)
                df_win.to_csv(args.out_dir / "shhs_window_features.csv", index=False)
                df_subj.to_csv(args.out_dir / "shhs_subject_features.csv", index=False)
                df_res.to_csv(args.out_dir / "shhs_model_comparison.csv", index=False)

            print(f"[SHHS dry-run] subjects={len(df_subj)}/{len(df_qc)}, windows={len(df_win)}")
            print(df_res[["model", "auc", "delta_auc", "delong_p", "continuous_nri", "c_index", "delta_c_index", "c_p_value"]].round(4).to_string(index=False))
        return

    if args.manifest is None:
        parser.error("--manifest is required unless --dry-run is specified")

    out_dir = args.out_dir or Path("results/shhs")
    out_dir.mkdir(parents=True, exist_ok=True)
    df_win, df_subj, df_qc = process_shhs_edf_manifest(
        args.manifest,
        target_stages=target_stages,
        min_stage_purity=args.min_stage_purity,
        use_parabolic=not args.no_parabolic,
    )
    df_qc.to_csv(out_dir / "shhs_qc_summary.csv", index=False)
    df_win.to_csv(out_dir / "shhs_window_features.csv", index=False)
    df_subj.to_csv(out_dir / "shhs_subject_features.csv", index=False)

    if not df_subj.empty and args.outcome_col in df_subj.columns:
        df_res, _ = evaluate_cohort_hierarchy(
            df_subj,
            outcome_col=args.outcome_col,
            covariates=covs,
            time_col=args.time_col if args.time_col in df_subj.columns else None,
        )
        df_res.to_csv(out_dir / "shhs_model_comparison.csv", index=False)
        print(df_res.round(4).to_string(index=False))
    else:
        print(f"Saved SHHS QC/features to {out_dir} (n_subj={len(df_subj)})")


if __name__ == "__main__":
    main()
