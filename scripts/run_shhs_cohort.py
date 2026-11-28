"""Production CLI pipeline for NSRR SHHS / MrOS / MESA Sleep (EDF + XML + outcomes)."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

from hrv_dynamics.cohorts import (
    PANELS,
    build_model_hierarchy,
    evaluate_cohort_hierarchy,
    process_shhs_edf_manifest,
)
from hrv_dynamics.preprocessing import write_minimal_edf
from hrv_dynamics.shhs_protocol import (
    CVD_EVENT_COL,
    CVD_S1_EVENT_COL,
    CVD_S1_TIME_COL,
    CVD_TIME_COL,
    EVENT_COL,
    PROTOCOL_V1_COVARIATES,
    TIME_COL,
    apply_cvd_secondary,
    apply_shhs_exclusions,
    assess_cvd_robustness,
    assess_primary,
    derive_cvd_outcomes,
    derive_shhs_analysis_table,
    exclusions_before_complete_case,
)
from hrv_dynamics.survival import evaluate_mi_sensitivity_cox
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


def _run_dry_run_fixture(tmp_dir: Path, n_beats: int = 1350) -> tuple[Path, list[str]]:
    """Build 20 synthetic 125 Hz PSG EDF+XML subjects + survival outcomes (~18 min default)."""
    rng = np.random.default_rng(101)
    rows = []
    for i in range(20):
        sid = f"shhs_sim_{i:02d}"
        outcome = 1 if i >= 10 else 0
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


def _synthetic_nsrr_clinical(man_path: Path) -> pd.DataFrame:
    """Raw-NSRR-coded clinical table for the dry-run fixture (vital: 0 = Dead, 1 = Alive)."""
    man = pd.read_csv(man_path)
    rng = np.random.default_rng(202)
    n = len(man)
    return pd.DataFrame(
        {
            "nsrrid": man["subject_id"],
            "vital": 1 - man["outcome"],
            "censdate": (man["time_to_event"] * 365.25).round(),
            "age_s1": man["age"].round(),
            "gender": rng.integers(1, 3, n),
            "bmi_s1": man["bmi"],
            "ahi_a0h3a": rng.gamma(2.0, 5.0, n),
            "smokstat_s1": rng.integers(0, 3, n),
            "htnderv_s1": rng.integers(0, 2, n),
            "parrptdiab": rng.integers(0, 2, n),
            "prev_mi": rng.poisson(0.2, n),
            "prev_chf": rng.poisson(0.1, n),
            "prev_stk": rng.poisson(0.1, n),
            "beta1": rng.integers(0, 2, n),
            "betad1": np.zeros(n, dtype=int),
            "afibprevalent": np.r_[[1], np.zeros(n - 1, dtype=int)],
            # Amendment 1: about half of the deaths are CVD deaths, every fifth death has unknown cause.
            "cvd_death": np.where(
                man["outcome"] == 1,
                np.where(np.arange(n) % 5 == 4, np.nan, (np.arange(n) % 2 == 0).astype(float)),
                np.where(np.arange(n) % 3 == 0, np.nan, 0.0),
            ),
            "cvd_dthdt": np.where(
                (man["outcome"] == 1) & (np.arange(n) % 2 == 0) & (np.arange(n) % 5 != 4),
                (man["time_to_event"] * 365.25).round(),
                np.nan,
            ),
        }
    )


def _run_protocol_v1(
    manifest: Path,
    clin_raw: pd.DataFrame,
    out_dir: Path | None,
    stages: tuple[str, ...],
    min_stage_purity: float,
    use_parabolic: bool,
    n_boot: int = 1000,
    force_mi: bool = False,
    n_imputations: int = 20,
    mi_n_boot: int = 500,
) -> dict:
    """Protocol v1: N2/N3 windows only (no quiescent fallback), exclusions, Cox hierarchy."""
    df_win, df_subj, df_qc = process_shhs_edf_manifest(
        manifest,
        target_stages=stages,
        min_stage_purity=min_stage_purity,
        fallback_to_quiescent=False,
        use_parabolic=use_parabolic,
    )
    clin = derive_shhs_analysis_table(clin_raw)
    hrv_cols = [
        "mean_rr", "sdnn", "rmssd", "lf_hf_ratio", "ccm", "porta_pi", "guzik_gi", "sampen",
        "dfa_alpha1", "dc", "sf_lf", "pfc_rms_multi", "lhpac_robust_mi",
    ]
    # Manifest-carried outcome columns are dropped so the protocol derivation is the only source.
    subj = df_subj.drop(columns=[c for c in ("outcome", "time_to_event", "age", "bmi") if c in df_subj.columns])
    analysis, flow, info = apply_shhs_exclusions(subj, clin, hrv_features=hrv_cols)
    covs = list(PROTOCOL_V1_COVARIATES)
    res, _ = evaluate_cohort_hierarchy(
        analysis, outcome_col=EVENT_COL, covariates=covs, time_col=TIME_COL, n_boot=n_boot, panel="protocol_v1"
    )
    primary = assess_primary(res)
    bb = analysis[analysis["beta_blocker"] == 0]
    res_bb, _ = evaluate_cohort_hierarchy(
        bb, outcome_col=EVENT_COL, covariates=[c for c in covs if c != "beta_blocker"],
        time_col=TIME_COL, n_boot=n_boot, panel="protocol_v1",
    )
    # Secondary outcome, amendment 1 (docs/shhs_protokol_v1_ek1_cvd_death.md).
    cvd_needed = ("cvd_death", "cvd_dthdt")
    cvd_summary: dict = {"run": False}
    cvd_res: dict[str, pd.DataFrame] = {}
    cvd_tables: dict[str, pd.DataFrame] = {}
    cvd_cells = None
    cvd = None
    if all(c in clin_raw.columns for c in cvd_needed):
        cvd = derive_cvd_outcomes(clin_raw)
        cvd_tables, cvd_cells, cvd_info = apply_cvd_secondary(analysis, cvd)
        spec = {"main": (CVD_EVENT_COL, CVD_TIME_COL), "s1": (CVD_S1_EVENT_COL, CVD_S1_TIME_COL),
                "s2": (CVD_EVENT_COL, CVD_TIME_COL)}
        for k, (ev, tm) in spec.items():
            cvd_res[k], _ = evaluate_cohort_hierarchy(
                cvd_tables[k], outcome_col=ev, covariates=covs, time_col=tm, n_boot=n_boot, panel="protocol_v1"
            )
        cvd_summary = {"run": True, **cvd_info, **assess_cvd_robustness(cvd_res)}
    else:
        print(f"WARNING: CVD-death secondary outcome NOT RUN: missing columns "
              f"{[c for c in cvd_needed if c not in clin_raw.columns]}")
        cvd_summary["reason"] = "missing cvd_death/cvd_dthdt columns"

    mi_pooled = None
    mi_cvd_pooled = None
    if info["requires_mi_sensitivity"] or force_mi:
        # Pre-specified: run only when complete-case loss > 5% (or when forced for testing).
        pre_cc, _ = exclusions_before_complete_case(subj, clin)
        pre_cc = pre_cc.dropna(subset=[EVENT_COL, TIME_COL])
        mi_sub, mi_sets, mi_pairs = build_model_hierarchy(pre_cc, EVENT_COL, covs, PANELS["protocol_v1"])
        mi_pooled, mi_all = evaluate_mi_sensitivity_cox(
            mi_sub, mi_sets, time_col=TIME_COL, event_col=EVENT_COL, compare_pairs=mi_pairs,
            n_imputations=n_imputations, n_boot=mi_n_boot,
        )
        if out_dir is not None:
            out_dir.mkdir(parents=True, exist_ok=True)
            mi_pooled.to_csv(out_dir / "shhs_mi_sensitivity_pooled.csv", index=False)
            mi_all.to_csv(out_dir / "shhs_mi_sensitivity_per_imputation.csv", index=False)
        print(mi_pooled.round(4).to_string(index=False))
        if cvd is not None:
            # Amendment 1: MI also for the CVD main analysis, same settings.
            pre_cvd = pre_cc.merge(cvd, on="subject_id", how="left")
            pre_cvd = pre_cvd[~pre_cvd["cvd_cell"].fillna("vital_missing").isin(["inconsistent", "vital_missing"])]
            mi_sub_c, mi_sets_c, mi_pairs_c = build_model_hierarchy(
                pre_cvd, CVD_EVENT_COL, covs, PANELS["protocol_v1"]
            )
            mi_cvd_pooled, _ = evaluate_mi_sensitivity_cox(
                mi_sub_c, mi_sets_c, time_col=CVD_TIME_COL, event_col=CVD_EVENT_COL, compare_pairs=mi_pairs_c,
                n_imputations=n_imputations, n_boot=mi_n_boot,
            )
            if out_dir is not None:
                mi_cvd_pooled.to_csv(out_dir / "shhs_cvd_mi_sensitivity_pooled.csv", index=False)
    summary = {"primary": primary, "missingness": info,
               "mi_sensitivity_run": mi_pooled is not None, "n_analysis": int(len(analysis)),
               "n_events": int(analysis[EVENT_COL].sum()), "sensitivity_no_beta_blocker_n": int(len(bb)),
               "secondary_cvd_death": cvd_summary, "cvd_mi_sensitivity_run": mi_cvd_pooled is not None}
    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        df_qc.to_csv(out_dir / "shhs_qc_summary.csv", index=False)
        df_win.to_csv(out_dir / "shhs_window_features.csv", index=False)
        analysis.to_csv(out_dir / "shhs_analysis_table.csv", index=False)
        flow.to_csv(out_dir / "shhs_exclusion_flow.csv", index=False)
        res.to_csv(out_dir / "shhs_primary_model_comparison.csv", index=False)
        res_bb.to_csv(out_dir / "shhs_sensitivity_no_beta_blocker.csv", index=False)
        if cvd_cells is not None:
            cvd_cells.to_csv(out_dir / "shhs_cvd_outcome_cells.csv", index=False)
            for k, r in cvd_res.items():
                r.to_csv(out_dir / f"shhs_cvd_{k}_model_comparison.csv", index=False)
        (out_dir / "shhs_primary_assessment.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(flow.to_string(index=False))
    print(res[["model", "c_index_pooled", "c_index_fold_mean", "delta_c", "delta_c_ci_low", "delta_c_ci_high"]].round(4).to_string(index=False))
    print(json.dumps(summary, indent=2))
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Process SHHS/NSRR EDF+XML cohort and evaluate locked HRV models.")
    parser.add_argument("--manifest", type=Path, help="CSV manifest (subject_id, edf_path, xml_path, outcome, ...)")
    parser.add_argument("--out-dir", type=Path, default=None, help="Output directory for CSV tables")
    parser.add_argument("--stages", type=str, default="N2,N3", help="Comma-separated sleep stages (e.g. N2,N3 or REM)")
    parser.add_argument("--min-stage-purity", type=float, default=0.80)
    parser.add_argument("--outcome-col", type=str, default="outcome")
    parser.add_argument(
        "--time-col",
        type=str,
        default="time_to_event",
        help="Follow-up time column (Cox model). Pass an empty string only for a fixed-horizon binary outcome.",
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
        help="Comma-separated proposed-metric panel for M2/M3 (default: legacy Step 4 panel; "
        "the confirmatory panel must match the approved protocol)",
    )
    parser.add_argument("--covariates", type=str, default="age,bmi", help="Comma-separated clinical covariates")
    parser.add_argument("--no-parabolic", action="store_true", help="Disable parabolic sub-sample R-peak interpolation")
    parser.add_argument("--dry-run", action="store_true", help="Run end-to-end synthetic 125 Hz EDF+XML validation")
    parser.add_argument(
        "--clinical-csv",
        type=Path,
        default=None,
        help="Raw NSRR SHHS clinical table (nsrrid, vital, censdate, covariates); enables protocol v1",
    )
    parser.add_argument(
        "--protocol-dry-run",
        action="store_true",
        help="Run protocol v1 end to end on synthetic EDF+XML and a synthetic NSRR-coded clinical table",
    )
    args = parser.parse_args()

    target_stages = tuple(s.strip().upper() for s in args.stages.split(",") if s.strip())
    covs = [c.strip() for c in args.covariates.split(",") if c.strip()]
    prop = [c.strip() for c in args.proposed_features.split(",") if c.strip()] if args.proposed_features else None

    if args.protocol_dry_run:
        with tempfile.TemporaryDirectory() as td_str:
            man_path, _ = _run_dry_run_fixture(Path(td_str), n_beats=2700)
            clin = _synthetic_nsrr_clinical(man_path)
            # Inject ~15% missing covariates so the MI branch is exercised end to end.
            clin.loc[clin.index[2::7], "bmi_s1"] = np.nan
            clin.loc[clin.index[3::7], "smokstat_s1"] = np.nan
            _run_protocol_v1(
                man_path, clin, args.out_dir, target_stages,
                args.min_stage_purity, not args.no_parabolic, n_boot=200, n_imputations=5, mi_n_boot=100,
            )
        return

    if args.clinical_csv is not None:
        if args.manifest is None:
            parser.error("--clinical-csv requires --manifest")
        _run_protocol_v1(
            args.manifest, pd.read_csv(args.clinical_csv), args.out_dir or Path("results/shhs_protocol_v1"),
            target_stages, args.min_stage_purity, not args.no_parabolic,
        )
        return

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
                proposed_features=prop,
                panel=args.panel,
            )
            if args.out_dir is not None:
                args.out_dir.mkdir(parents=True, exist_ok=True)
                df_qc.to_csv(args.out_dir / "shhs_qc_summary.csv", index=False)
                df_win.to_csv(args.out_dir / "shhs_window_features.csv", index=False)
                df_subj.to_csv(args.out_dir / "shhs_subject_features.csv", index=False)
                df_res.to_csv(args.out_dir / "shhs_model_comparison.csv", index=False)

            print(f"[SHHS dry-run] subjects={len(df_subj)}/{len(df_qc)}, windows={len(df_win)}")
            print(df_res[["model", "c_index_pooled", "c_index_fold_mean", "delta_c", "delta_c_ci_low", "delta_c_ci_high", "delta_c_p"]].round(4).to_string(index=False))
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
        if args.time_col and args.time_col not in df_subj.columns:
            parser.error(f"--time-col {args.time_col!r} not found; refusing to fall back silently to a binary model")
        df_res, _ = evaluate_cohort_hierarchy(
            df_subj,
            outcome_col=args.outcome_col,
            covariates=covs,
            time_col=args.time_col or None,
            proposed_features=prop,
            panel=args.panel,
        )
        df_res.to_csv(out_dir / "shhs_model_comparison.csv", index=False)
        print(df_res.round(4).to_string(index=False))
    else:
        print(f"Saved SHHS QC/features to {out_dir} (n_subj={len(df_subj)})")


if __name__ == "__main__":
    main()
