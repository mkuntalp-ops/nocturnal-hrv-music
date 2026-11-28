"""Generate the English manuscript tables (docs/manuscript/music_manuscript_tables.md) from saved outputs.

No manual transcription: every number comes from results/music_*.csv, results/music_v3_*.csv, the
*_primary_assessment.json files, results/music_crosscheck.csv and the complete-case analysis table
(aggregated only).

Usage: python scripts/make_music_manuscript_tables.py
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
OUT = ROOT / "docs" / "manuscript" / "music_manuscript_tables.md"
A3 = ROOT / "data" / "derived" / "music" / "analysis_v3" / "analysis_table.csv"
BASELINE_CSV = RES / "music_baseline_table1.csv"


def _rt():
    spec = importlib.util.spec_from_file_location("rt", Path(__file__).with_name("make_music_report_tables.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def f3(v: float, d: int = 3) -> str:
    return "" if pd.isna(v) else f"{v:.{d}f}".replace("-", "−")


def _count_or_value(quantity: str, v, fmt) -> str:
    """Counts (quantities named patients*/windows*) as integers; every other quantity with `fmt`, so a share of exactly
    0 or 1 is never shown like a count. Missing values as an empty cell."""
    v = float(v)
    if np.isnan(v):
        return ""
    if str(quantity).startswith(("patients", "windows")):
        if not v.is_integer():
            raise ValueError(f"count quantity {quantity!r} is not an integer: {v}")
        return f"{int(v)}"
    return fmt(v)


def _g4(v: float) -> str:
    """Four significant digits; an integer-valued non-count (e.g. a share of 1) keeps its decimals (1.000)."""
    return f"{v:#.4g}" if float(v).is_integer() else f"{v:.4g}"


def ci(lo: float, hi: float, d: int = 3) -> str:
    return f"{f3(lo, d)} to {f3(hi, d)}"


def baseline(a: pd.DataFrame) -> pd.DataFrame:
    groups = {"All": a, "No observed death": a[a.event_death == 0], "Died": a[a.event_death == 1]}
    num = _rt()._num
    cont = [("age", "Age, years"), ("lvef", "LVEF, %"), ("log_creatinine", "Creatinine, µmol/L"),
            ("sodium", "Sodium, mEq/L"), ("log_ntprobnp", "NT-proBNP, ng/L"), ("mean_rr", "Mean RR, ms"),
            ("sdnn", "SDNN, ms"), ("rmssd", "RMSSD, ms"), ("pfc_rms_multi", "PFC (pfc_rms_multi)"),
            ("otia_jsd", "OTIA (otia_jsd), bits"), ("time_days", "Follow-up, days")]
    binary = [("female", "Female"), ("nyha3", "NYHA class III"), ("ischemic", "Ischaemic aetiology"),
              ("diabetes", "Diabetes"), ("beta_blocker", "Beta-blocker"), ("amiodarone", "Amiodarone")]
    rows = [{"Characteristic": "n", **{g: str(len(x)) for g, x in groups.items()}}]
    for c, lab in cont:
        r = {"Characteristic": f"{lab}, median (IQR)"}
        for g, x in groups.items():
            v = np.exp(x[c]) if c.startswith("log_") else x[c]
            r[g] = f"{num(v.median())} ({num(v.quantile(.25))}–{num(v.quantile(.75))})"
        rows.append(r)
    for c, lab in binary:
        r = {"Characteristic": f"{lab}, n (%)"}
        for g, x in groups.items():
            r[g] = f"{int(x[c].sum())} ({100 * x[c].mean():.1f})"
        rows.append(r)
    return pd.DataFrame(rows)


def load_or_build_baseline(a3_path: Path = A3, baseline_csv: Path = BASELINE_CSV) -> pd.DataFrame:
    """Build Table 1 from analysis_table.csv when available (verifying/saving the aggregate CSV in results/),
    or fall back to the saved aggregate CSV when patient-level derived data are absent (public checkout)."""
    if a3_path.exists():
        df = baseline(pd.read_csv(a3_path))
        if baseline_csv.exists():
            saved = pd.read_csv(baseline_csv, dtype=str)
            # Missing cells: read back as NaN from the CSV, so compare both sides with NaN as "" (as written by to_csv).
            if not saved.fillna("").equals(df.fillna("").astype(str)):
                raise RuntimeError(f"{baseline_csv} differs from aggregate Table 1 computed from {a3_path}")
        else:
            baseline_csv.parent.mkdir(parents=True, exist_ok=True)
            df.to_csv(baseline_csv, index=False)
        return df
    if not baseline_csv.exists():
        raise FileNotFoundError(f"Neither {a3_path} nor aggregate fallback {baseline_csv} exists")
    return pd.read_csv(baseline_csv, dtype=str)


def r1_tables(md) -> list[str]:
    """Supplementary tables added for reviewer round R1 (all post hoc; see docs/music_r1_ek_analizler_tanim.md)."""
    lab = {"v2_pfc": "PFC", "v3_otia": "OTIA", "M3_FullCombined": "M1 + index vs M1", "M2_ClinLinProposed": "M0 + index vs M0",
           "M3_pfc vs M1": ("PFC", "M1 + index vs M1"), "M2_pfc vs M0": ("PFC", "M0 + index vs M0"),
           "M3_otia vs M1": ("OTIA", "M1 + index vs M1"), "M2_otia vs M0": ("OTIA", "M0 + index vs M0")}
    parts: list[str] = []
    a = pd.read_csv(RES / "music_outcome_audit_reconciliation.csv")
    parts += ["## Supplementary Table S3. Outcome coding audit and reconciliation", "",
              "Generated from the raw exit and cause-of-death codes by `scripts/music_outcome_audit.py`. The two "
              "`invalid_run` rows reconstruct the invalid first PFC run, in which blank exit codes (survivors) were read as "
              "missing outcomes.", "", md(a), ""]
    t = pd.read_csv(RES / "music_otia_tie_audit.csv")
    keep = ["group", "n", "grid_triplet_tie_rate_median", "refined_frac_rr_on_grid_median", "refined_frac_rr_on_grid_q3",
            "refined_triplet_tie_rate_median", "saved_window_median_tie_rate_median", "saved_window_median_tie_rate_max"]
    parts += ["## Supplementary Table S4. Equal-RR (tie) audit for OTIA", "",
              "Subsample, not the whole cohort: all 82 analysed patients whose window-median tie rate was non-zero and 40 "
              "randomly selected patients whose window-median tie rate was zero (whole-cohort counts: Supplementary Table S12). "
              "`grid`: R peaks on the 200 Hz sample grid; `refined`: with parabolic refinement (analysis setting); `saved`: "
              "window medians after ectopic cleaning and interpolation. `frac_rr_on_grid`: share of RR intervals that are exact "
              "multiples of 5 ms (RR-level on-grid indicator; peak-level on-grid indicator in S12). Tie rate: share of "
              "length-3 patterns containing an equal pair.", "", md(t[keep], 4), ""]
    sc = pd.read_csv(RES / "music_index_synthetic_controls.csv")
    sc = sc[["generator", "n_beats", "sampling", "pfc_median", "pfc_p95", "pfc_auc_vs_AR2", "otia_median", "otia_p95",
             "otia_auc_vs_AR2"]]
    parts += ["## Supplementary Table S5. Synthetic negative and positive controls", "",
              "200 replicates per cell. Negative controls are time-reversible (white noise, linear Gaussian AR(2)); "
              "positive controls are a nonlinear asymmetric process (G3) and a 30:70 mixture of G3 and AR(2). AUC versus "
              "AR(2) of the same length and sampling. Values are single synthetic windows; they are not directly comparable "
              "with patient medians over several windows (window-matched comparison: Supplementary Tables S13–S14). "
              "Generators: G1 RRₙ = 850 + 40·εₙ; G2 xₙ = 1.1·xₙ₋₁ − 0.45·xₙ₋₂ + εₙ (300-beat burn-in), rescaled to mean 850, "
              "SD 45 ms; G3 asymmetric process with random abrupt shortenings and slower recoveries and state-dependent "
              "damping (code: `hrv_dynamics.synthetic.gen_asymmetric_autonomic`), rescaled to mean 850, SD 50 ms; MIX30: "
              "0.3·z(G3) + 0.7·z(G2), rescaled to mean 850, SD 45 ms; εₙ ∼ N(0,1); quantisation: rounding to multiples of "
              "5 ms (200 Hz). Seeds fixed per cell.", "", md(sc, 4), ""]
    rp = pd.read_csv(RES / "music_index_window_reproducibility.csv")
    cr = pd.read_csv(RES / "music_index_correlations.csv")
    parts += ["## Supplementary Table S6. Within-patient reproducibility across night windows", "",
              "Patients with ≥ 4 windows; odd vs even windows, patient medians. ICC(2,1): two-way random, absolute agreement.",
              "", md(rp, 3), "",
              "## Supplementary Table S7. Spearman correlations of PFC and OTIA with comparator indices", "",
              "Patient level (analysed patients with ≥ 2 windows); `n_beats` at window level.", "", md(cr, 3), ""]
    c1 = pd.read_csv(RES / "music_r1_c1_summary.csv")
    c1 = pd.DataFrame({"Index": c1.analysis.map(lab), "Comparison": c1.model.map(lab),
                       "Pooled ΔC (primary)": c1.pooled_delta_c.map(lambda v: f3(v, 4)),
                       "Pair-weighted within-fold ΔC": c1.pair_weighted_delta_c.map(lambda v: f3(v, 4)),
                       "Folds with ΔC > 0 (of 5)": c1.folds_delta_c_gt_0})
    f1 = pd.read_csv(RES / "music_r1_c1_folds.csv")
    f1 = pd.DataFrame({"Index": f1.analysis.map(lab), "Comparison": f1.model.map(lab), "Fold": f1.fold, "n": f1.n,
                       "Deaths": f1.events, "Comparable pairs": f1.pairs, "C base": f1.c_base.map(lambda v: f3(v, 4)),
                       "C with index": f1.c_ext.map(lambda v: f3(v, 4)), "ΔC": f1.delta_c.map(lambda v: f3(v, 4))})
    parts += ["## Supplementary Table S8. Within-fold ΔC (post hoc)", "",
              "From the saved out-of-fold predictions; outer folds reconstructed with the analysis splitter "
              "(StratifiedKFold, 5 folds, seed 42) and checked against the saved fold-mean C (identical). "
              "Pair-weighted ΔC = Σ (pairs~k~ / Σ pairs) · ΔC~k~.", "", md(c1), "", "Per fold:", "", md(f1), ""]
    c2 = pd.read_csv(RES / "music_r1_c2_summary.csv")
    c2 = c2[c2.aggregation == "pooled"]
    c2 = pd.DataFrame({"Index": [lab[x][0] for x in c2.comparison], "Comparison": [lab[x][1] for x in c2.comparison],
                       "Median ΔC": c2["median"].map(lambda v: f3(v, 4)),
                       "IQR": [f"{f3(a, 4)} to {f3(b, 4)}" for a, b in zip(c2.q1, c2.q3)],
                       "Range": [f"{f3(a, 4)} to {f3(b, 4)}" for a, b in zip(c2["min"], c2["max"])],
                       "Repeats with ΔC > 0": [f"{int(round(x * 20))}/20" for x in c2.frac_gt_0],
                       "Repeats with ΔC ≥ 0.01": c2.n_ge_benchmark})
    parts += ["## Supplementary Table S9. Repeated nested cross-validation, 20 split seeds (post hoc)", "",
              "Split sensitivity only; the spread across repeats is not a confidence interval.", "", md(c2), ""]
    c3 = pd.read_csv(RES / "music_r2_c3b_summary.csv")
    c3 = pd.DataFrame({"Index": [lab[x][0] for x in c3.comparison], "Comparison": [lab[x][1] for x in c3.comparison],
                       "Successful replicates": c3.n_ok, "Median ΔC": c3["median"].map(lambda v: f3(v, 4)),
                       "2.5th–97.5th percentile": [f"{f3(a, 4)} to {f3(b, 4)}" for a, b in zip(c3["pct_2.5"], c3["pct_97.5"])],
                       "MC 99% bounds, lower end": [f"{f3(a, 4)} to {f3(b, 4)}" for a, b in zip(c3["pct_2.5_mc99_low"], c3["pct_2.5_mc99_high"])],
                       "MC 99% bounds, upper end": [f"{f3(a, 4)} to {f3(b, 4)}" for a, b in zip(c3["pct_97.5_mc99_low"], c3["pct_97.5_mc99_high"])],
                       "Replicates with ΔC ≥ 0.01": c3.frac_ge_benchmark.map(lambda v: f"{v:.1%}")})
    c3_old = pd.read_csv(RES / "music_r1_c3_summary.csv")
    old_txt = "; ".join(f"{lab[c][0]} {lab[c][1]}: {f3(a, 4)} to {f3(b, 4)}"
                        for c, a, b in zip(c3_old.comparison, c3_old["pct_2.5"], c3_old["pct_97.5"]))
    parts += ["## Supplementary Table S10. Refit-inclusive bootstrap of the whole nested-CV procedure (post hoc)", "",
              "Approximate bootstrap percentile range. 1,000 subject-level bootstrap samples (unstratified, seed 20261126); in "
              "each, the full nested CV was rerun: outer 5 folds and inner 3 folds both by StratifiedGroupKFold (stratified on "
              "the event, groups = original patient; outer seed 42, inner seed 42 + fold, as in the analysis), standardisation, "
              "inner penalty selection and fitting refitted in every training partition. The code checked every outer and inner "
              "split (no patient in both training and test partitions; every row tested exactly once in the outer CV) and would "
              "have stopped otherwise. Harrell's C on the pooled out-of-fold predictions of the bootstrap sample; duplicated "
              "patients count with their multiplicity. Each 2.5% tail rests on about 25 replicates. MC 99% bounds: order-statistic "
              "bounds reflecting only the finite number of replicates. The range does not correct the bias of the "
              "cross-validation estimate. The first 200 samples are identical to an earlier 200-replicate run, whose values were "
              f"reproduced exactly (earlier ranges: {old_txt}).", "",
              md(c3), ""]
    c4 = pd.read_csv(RES / "music_r1_c4_uno.csv")
    c4 = pd.DataFrame({"Index": c4.analysis.map(lab), "Comparison": c4.model.map(lab),
                       "Uno C, base": c4.uno_c_base.map(lambda v: f3(v, 4)), "Uno C, with index": c4.uno_c_ext.map(lambda v: f3(v, 4)),
                       "ΔUno C": c4.delta_uno_c.map(lambda v: f3(v, 4)),
                       "95% CI (fixed OOF)": [f"{f3(a, 4)} to {f3(b, 4)}" for a, b in zip(c4.ci_low, c4.ci_high)],
                       "Harrell ΔC (primary)": c4.harrell_saved_delta_c.map(lambda v: f3(v, 4))})
    parts += ["## Supplementary Table S11. Uno's C truncated at τ = 1,095 days (post hoc)", "",
              "Censoring distribution by Kaplan–Meier; paired event-stratified bootstrap on fixed OOF predictions "
              "(1,000 resamples), which does not include refitting variability.", "", md(c4), ""]
    tc = pd.read_csv(RES / "music_r2_tie_cohort.csv").T.reset_index()
    tc.columns = ["Quantity", "Value"]
    # Display names only; the archived CSV keeps its original column names (`*_unrefined`). The quantity is an
    # on-grid indicator computed from the detector output, not a flag recorded by the refinement step.
    tc["Quantity"] = tc.Quantity.replace({
        "median_share_peaks_unrefined": "median_share_peaks_on_grid",
        "q3_share_peaks_unrefined": "q3_share_peaks_on_grid",
        "patients_share_unrefined_gt_1pct": "patients_share_on_grid_gt_1pct",
        "spearman_unrefined_vs_median_tie": "spearman_on_grid_vs_median_tie"})
    tc["Value"] = [_count_or_value(q, v, lambda x: f3(x, 4)) for q, v in zip(tc.Quantity, tc.Value)]
    parts += ["## Supplementary Table S12. Ties and on-grid R peaks in the whole analysed cohort (n = 563)", "",
              "Recomputed by `scripts/music_r2_measurement_checks.py`, which rebuilt every analysis window with the pipeline "
              "functions (all 563 patients reproduced the saved window values exactly). `share_peaks_on_grid`: share of R "
              "peaks whose time after parabolic refinement lies on the 200 Hz sample grid (|t·fs − round(t·fs)| < 10⁻⁶ "
              "samples). It is an on-grid indicator computed from the detector output; the refinement step does not record "
              "whether it was applied. Named `*_unrefined` in the archived output file.", "",
              md(tc), ""]
    # Descriptive table only: the archived CSV also holds a Wilcoxon p column, which is not shown (with three
    # surrogates per window the comparison is a descriptive contrast, not a test).
    sf = pd.read_csv(RES / "music_r2_surrogate_floor.csv")
    sf = pd.DataFrame({"Index": sf["index"].str.upper(), "Level": sf.level, "n": sf.n,
                       "Observed, median": sf.obs_median.map(lambda v: f3(v, 4)),
                       "Surrogate reference, median": sf.surrogate_median.map(lambda v: f3(v, 4)),
                       "Median of observed − surrogate": sf.median_obs_minus_surr.map(lambda v: f3(v, 4)),
                       "Observed > surrogate": sf.share_obs_gt_surr.map(lambda v: f"{v:.1%}"),
                       "Median ratio observed / surrogate": sf.median_ratio_obs_surr.map(lambda v: f3(v, 2))})
    parts += ["## Supplementary Table S13. Observed indices versus window-matched IAAFT surrogates (descriptive)", "",
              "Three IAAFT surrogates per analysis window, with exactly the values of the window and approximately its power "
              "spectrum (diagnostics: Supplementary Table S18). Window level: surrogate reference = mean of the index over the "
              "three surrogates of the window. Patient level: observed value = median over the patient's analysis windows, as "
              "in the analysis, and surrogate reference = median over the same windows of the three-surrogate means. "
              "Descriptive contrast, not a test; differences can reflect nonlinearity, irreversibility, nonstationarity or "
              "imperfect spectral matching.", "", md(sf), ""]
    sb = pd.read_csv(RES / "music_r2_surrogate_by_length.csv")
    order = {"[0, 800)": 0, "[800, 1000)": 1, "[1000, 1200)": 2, "[1200, 1400)": 3, "[1400, 10000)": 4}
    sb = sb.assign(_o=sb.n_beats_bin.map(order)).sort_values(["index", "_o"]).drop(columns="_o")
    sb = pd.DataFrame({"Index": sb["index"].str.upper(), "Beats per window": sb.n_beats_bin, "Windows": sb.windows,
                       "Observed, median": sb.obs_median.map(lambda v: f3(v, 4)),
                       "Surrogate reference, median": sb.surrogate_median.map(lambda v: f3(v, 4)),
                       "Observed > surrogate": sb.share_obs_gt_surr.map(lambda v: f"{v:.1%}")})
    parts += ["## Supplementary Table S14. Window-level comparison with IAAFT surrogates by window length (descriptive)", "",
              "Window level; surrogate reference = mean over the three surrogates of each window.", "",
              md(sb), ""]
    go = pd.read_csv(RES / "music_r2_c3b_grouped_original.csv")
    names = {"M0": "M0", "M1": "M1", "M2_pfc": "M2, PFC", "M3_pfc": "M3, PFC", "M2_otia": "M2, OTIA", "M3_otia": "M3, OTIA",
             "M3_pfc vs M1": "ΔC, PFC: M3 − M1", "M2_pfc vs M0": "ΔC, PFC: M2 − M0",
             "M3_otia vs M1": "ΔC, OTIA: M3 − M1", "M2_otia vs M0": "ΔC, OTIA: M2 − M0"}
    go = pd.DataFrame({"Quantity": go.model.map(names), "Primary split (StratifiedKFold)": go.c_primary_split.map(lambda v: f3(v, 4)),
                       "Grouped split (StratifiedGroupKFold)": go.c_grouped_split.map(lambda v: f3(v, 4)),
                       "Penalties chosen, grouped split": go.alphas_grouped.fillna("")})
    parts += ["## Supplementary Table S15. Grouped splitter applied to the original analysis cohort (post hoc)", "",
              "The nested CV of Supplementary Table S10 run once on the 508 patients without resampling (each patient its own "
              "group, seed 42), beside the saved primary results. Pooled out-of-fold Harrell's C. With single-patient groups "
              "the two splitters still form different folds, so the difference shows split dependence only. No intervals.", "",
              md(go), ""]
    return parts


R3_LAB = {"M3_pfc vs M1": ("PFC", "M1 + index vs M1"), "M2_pfc vs M0": ("PFC", "M0 + index vs M0"),
          "M3_otia vs M1": ("OTIA", "M1 + index vs M1"), "M2_otia vs M0": ("OTIA", "M0 + index vs M0")}


def no_death_note() -> str:
    """Composition of the 'No observed death' column, from the outcome-coding audit (complete-case stage)."""
    a = pd.read_csv(RES / "music_outcome_audit.csv")
    a = a[a.stage.str.startswith("3_complete_case") & (a.event_death == 0)]
    n = lambda ex: int(a.loc[a.exit_raw.astype(str) == ex, "n"].sum())  # noqa: E731
    other = sorted(set(a.exit_raw.astype(str)) - {"blank", "1", "2"})
    if other or sum(n(x) for x in ("blank", "1", "2")) != int(a.n.sum()):
        raise RuntimeError(f"'No observed death' note: unexpected exit codes {other} in the complete-case stage")
    return (f"'No observed death': {n('blank')} patients alive at the administrative end of follow-up (blank exit code), "
            f"{n('1')} lost to follow-up and {n('2')} who underwent cardiac transplantation (censored at transplantation "
            "for the primary outcome).")


def insert_table6(parts: list[str], md) -> list[str]:
    """Table 6 (post hoc): pooled and within-fold delta-C side by side, with the splitter of each result."""
    prim = {"pfc": pd.read_csv(RES / "music_primary.csv").set_index("model"),
            "otia": pd.read_csv(RES / "music_v3_primary.csv").set_index("model")}
    c3b = pd.read_csv(RES / "music_r2_c3b_summary.csv").set_index("comparison")
    c5 = pd.read_csv(RES / "music_r3_c5_summary.csv")
    c5w = c5[c5.aggregation.str.startswith("within")].set_index("comparison")
    o = pd.read_csv(RES / "music_r3_c5_original.csv")
    og = o[o.splitter.str.startswith("StratifiedGroupKFold")].set_index("comparison")
    op = o[o.splitter.str.startswith("StratifiedKFold")].set_index("comparison")
    model = {"M3": "M3_FullCombined", "M2": "M2_ClinLinProposed"}
    rows = []
    for comp, (idx, lab) in R3_LAB.items():
        pr = prim[idx.lower()].loc[model[comp[:2]]]
        for agg in ("Pooled", "Within-fold"):
            if agg == "Pooled":
                a = f"{f3(pr.delta_c, 4)} ({ci(pr.delta_c_ci_low, pr.delta_c_ci_high, 4)})"
                b = f3(og.loc[comp, "pooled_delta_c"], 4)
                c = f"{f3(c3b.loc[comp, 'median'], 4)} ({ci(c3b.loc[comp, 'pct_2.5'], c3b.loc[comp, 'pct_97.5'], 4)})"
            else:
                a = f"{f3(op.loc[comp, 'within_fold_pw_delta_c'], 4)} (no interval)"
                b = f3(og.loc[comp, "within_fold_pw_delta_c"], 4)
                c = f"{f3(c5w.loc[comp, 'median'], 4)} ({ci(c5w.loc[comp, 'pct_2.5'], c5w.loc[comp, 'pct_97.5'], 4)})"
            rows.append({"Index": idx, "Comparison": lab, "Aggregation": agg,
                         "A. Primary split, original cohort: ΔC (fixed-prediction 95% CI)": a,
                         "B. Grouped split, original cohort, single run: ΔC": b,
                         "C. Refit-inclusive bootstrap: median ΔC (2.5th–97.5th percentile)": c})
    t6 = ["## Table 6. Incremental discrimination from three sources, by aggregation (post hoc except column A, pooled)", "",
          "Three sources, not interchangeable. "
          "A: the 508-patient analysis cohort with the primary splitter (StratifiedKFold, 5 outer folds, seed 42). Pooled row: "
          "the prespecified analysis, with the paired event-stratified bootstrap 95% CI on fixed out-of-fold predictions "
          "(Table 4), which does not include refitting variability; within-fold row: post hoc point estimate from the same "
          "predictions (Supplementary Table S8), no interval. "
          "B: the same cohort with the grouped splitter (StratifiedGroupKFold, each patient its own group), run once without "
          "resampling; point estimates only (Supplementary Tables S15 and S16). "
          "C: 1,000 subject-level bootstrap samples, in each of which the whole nested cross-validation was rerun with the "
          "grouped splitter; median and 2.5th–97.5th percentiles, an approximate percentile range that does not correct the "
          "bias of the cross-validation estimate (pooled: Supplementary Table S10; within-fold: Supplementary Table S16). "
          "The median in C is not the point estimate in B. "
          "Pooled: Harrell's C of all out-of-fold predictions together. Within-fold: ΔC inside each held-out fold, where both "
          "patients of every pair are scored by the same fitted model, averaged with weights equal to the number of "
          "comparable pairs.", "", md(pd.DataFrame(rows)), ""]
    i = parts.index("## Supplementary Table S1. Post hoc sensitivity analysis: extended ridge penalty grid")
    return parts[:i] + t6 + parts[i:]


def r3_tables(md) -> list[str]:
    """Supplementary tables added for reviewer round R3 (docs/music_r3_ek_analizler_tanim.md)."""
    parts: list[str] = []
    c5 = pd.read_csv(RES / "music_r3_c5_summary.csv")
    t = pd.DataFrame({"Index": [R3_LAB[c][0] for c in c5.comparison], "Comparison": [R3_LAB[c][1] for c in c5.comparison],
                      "Aggregation": c5.aggregation, "Successful replicates": c5.n_ok,
                      "Median ΔC": c5["median"].map(lambda v: f3(v, 4)),
                      "2.5th–97.5th percentile": [ci(a, b, 4) for a, b in zip(c5["pct_2.5"], c5["pct_97.5"])],
                      "MC 99% bounds, upper end": [ci(a, b, 4) for a, b in zip(c5["pct_97.5_mc99_low"], c5["pct_97.5_mc99_high"])],
                      "Replicates with ΔC ≥ 0.01": c5.frac_ge_benchmark.map(lambda v: f"{v:.1%}")})
    parts += ["## Supplementary Table S16. Refit-inclusive bootstrap of the within-fold, pair-weighted ΔC (post hoc)", "",
              "Same 1,000 bootstrap samples, grouped nested cross-validation and split checks as Supplementary Table S10; the "
              "pooled rows reproduce S10 exactly. Within-fold ΔC per sample: Σ~k~ n~k~ (C~ext,k~ − C~base,k~) / Σ~k~ n~k~ over the "
              "five held-out folds, n~k~ = comparable pairs in fold k (identical for both models). Pair rule as in the analysis: "
              "a patient with an event at time t~i~ is compared with j if t~j~ > t~i~, or t~j~ = t~i~ and j is censored; copies of "
              "the same patient therefore never form a pair with each other. MC 99% bounds reflect only the finite number of "
              "replicates.", "", md(t), ""]
    m = pd.read_csv(RES / "music_r3_missingness.csv")
    m["pct_missing"] = m.pct_missing.map(lambda v: f"{v:.1f}")
    m = m.rename(columns={"group": "Group", "variable": "Variable", "n": "n", "n_missing": "Missing, n", "pct_missing": "Missing, %"})
    parts += ["## Supplementary Table S17. Missing values before complete-case selection (signal-eligible cohort, n = 563)", "",
              "Outcome-free (outcomes not read). Model variables of M0–M3; NT-proBNP entered M0 because its missing fraction "
              "was ≤ 10% (protocol v2 section 7). The 55 patients with any missing model variable are the difference between "
              "the 563-patient signal-eligible cohort and the 508-patient complete-case cohort; they are included only in the "
              "multiple-imputation sensitivity analysis.", "", md(m), ""]
    dd = pd.read_csv(RES / "music_r3_iaaft_diagnostics.csv")
    dd["value"] = [_count_or_value(q, v, _g4) for q, v in zip(dd.quantity, dd.value)]
    dd.columns = ["Quantity", "Value"]
    parts += ["## Supplementary Table S18. Diagnostics of the window-matched IAAFT surrogates", "",
              "The surrogates of Supplementary Tables S13–S14 regenerated (same seeds and draw order; regenerated values "
              "matched the saved ones). IAAFT: random permutation start, alternating Fourier-amplitude matching and rank "
              "ordering onto the observed values, at most 100 iterations, stopping when the rank order no longer changes; "
              "the last step is the rank ordering, so the value distribution is exact and the spectrum approximate. "
              "Spectral mismatch: ||(|F~s~| − |F~x~|)||~2~ / ||F~x~||~2~ over rFFT magnitudes without the DC term, averaged over "
              "the three surrogates of a window. Adjacent tie: two successive equal RR values; triplet tie: a length-3 "
              "pattern containing equal values (the OTIA tie rate). Outcome-free.", "", md(dd), ""]
    c = pd.read_csv(RES / "music_r3_iaaft_contrast_by_matching.csv")
    c = pd.DataFrame({"Windows": c.subset, "n": c.windows,
                      "PFC: observed > surrogate": c.pfc_share_obs_gt_surr.map(lambda v: f"{v:.1%}"),
                      "OTIA: observed > surrogate": c.otia_share_obs_gt_surr.map(lambda v: f"{v:.1%}"),
                      "PFC: median difference": c.pfc_median_obs_minus_surr.map(lambda v: f3(v, 4)),
                      "OTIA: median difference": c.otia_median_obs_minus_surr.map(lambda v: f3(v, 4))})
    parts += ["Observed-versus-surrogate contrast by matching quality (window level; descriptive, not a test):", "",
              md(c), ""]
    return parts


def main() -> None:
    md = _rt().md
    flow = pd.read_csv(RES / "music_flow.csv")
    labels = {"all_subjects": "Enrolled in MUSIC", "holter_available_and_record_present": "Holter recording available",
              "sinus_holter_rhythm": "Sinus rhythm on Holter", "no_pacemaker_crt_unknown_device":
              "No pacemaker, CRT or unknown device", "night_span_in_recording": "00:00–06:00 span within recording",
              "min_2_clean_night_windows": "≥ 2 clean 15-min night windows", "consistent_outcome": "Consistent outcome coding",
              "complete_case": "Complete data (analysis cohort)"}
    fl = pd.DataFrame({"Step": flow.step.map(labels), "Patients": flow.n, "All-cause deaths": flow.n_events})

    v2 = lambda k: pd.read_csv(RES / f"music_{k}.csv").set_index("model")  # noqa: E731
    v3 = lambda k: pd.read_csv(RES / f"music_v3_{k}.csv").set_index("model")  # noqa: E731
    rows = []
    for idx, g in (("PFC", v2), ("OTIA", v3)):
        for an, k, model, base in (("All-cause death (primary)", "primary", "M3_FullCombined", "M1"),
                                   ("Multiple imputation, m = 20", "mi_pooled", "M3_FullCombined", "M1"),
                                   ("Cardiac death", "cardiac_main", "M3_FullCombined", "M1"),
                                   ("Death or heart transplantation", "d1_death_or_tx", "M3_FullCombined", "M1"),
                                   ("Index added to M0", "primary", "M2_ClinLinProposed", "M0")):
            r = g(k).loc[model]
            n = r.get("n", r.get("n_subjects"))
            rows.append({"Index": idx, "Analysis": an, "Comparison": f"{base} + index vs {base}",
                         "n": int(n), "Events": int(r["n_events"]), "ΔC": f3(r["delta_c"], 4),
                         "95% CI": ci(r["delta_c_ci_low"], r["delta_c_ci_high"], 4)})
    t2 = pd.DataFrame(rows)

    cm = []
    for idx, g in (("PFC", v2), ("OTIA", v3)):
        p = g("primary")
        for m, lab in (("M0_ClinLinear", "M0: clinical + linear HRV"), ("M1_ClinLinNonlin", "M1: M0 + nonlinear HRV"),
                       ("M2_ClinLinProposed", "M0 + index"), ("M3_FullCombined", "M1 + index")):
            cm.append({"Index": idx, "Model": lab, "Features": int(p.loc[m, "n_features"]),
                       "C (pooled OOF)": f3(p.loc[m, "c_index_pooled"], 4),
                       "C (mean of folds)": f3(p.loc[m, "c_index_fold_mean"], 4),
                       "Median selected ridge α": f3(p.loc[m, "median_alpha"], 0)})
    t3 = pd.DataFrame(cm)

    hr_rows = []
    for idx, k, term in (("PFC", "music_hr_log_pfc.csv", "log_pfc_rms_multi"), ("OTIA", "music_v3_hr_log_otia.csv", "log_otia_jsd")):
        h = pd.read_csv(RES / k).set_index("term")
        r = h.loc[term]
        g = h.loc["_global_ph"]
        hr_rows.append({"Index": idx, "HR per SD of log(index)": f3(r["hr"], 2),
                        "Wald 95% CI": ci(r["hr_wald_low"], r["hr_wald_high"], 2),
                        "Bootstrap 95% CI": ci(r["hr_boot_low"], r["hr_boot_high"], 2),
                        "Schoenfeld p (term)": f3(r["ph_p"], 2), "Schoenfeld p (global)": f3(g["ph_p"], 2)})
    t4 = pd.DataFrame(hr_rows)

    sens = pd.read_csv(RES / "music_sens_alpha_models.csv")
    sens = sens[sens.model == "M3_FullCombined"]
    ts = pd.DataFrame({"Index": sens.analysis.map({"v2_pfc": "PFC", "v3_otia": "OTIA"}),
                       "Penalty grid": sens.grid.map({"original": "0.01–100 (prespecified)",
                                                      "extended": "0.01–10,000 (post hoc)"}),
                       "Selected α per fold": sens.chosen_alphas, "ΔC (M3 − M1)": sens.delta_c.map(lambda v: f3(v, 4)),
                       "95% CI": [ci(a, b, 4) for a, b in zip(sens.delta_c_ci_low, sens.delta_c_ci_high)]})
    ck = pd.read_csv(RES / "music_crosscheck.csv")
    f5 = lambda v: "" if pd.isna(v) else f"{v:.5f}".replace("-", "−")  # noqa: E731
    ck = pd.DataFrame({"Analysis": ck.analysis.map({"v2_pfc": "PFC (v2)", "v3_otia": "OTIA (v3)"}).fillna(ck.analysis),
                       "Model": ck.model, "Quantity": ck.quantity, "Saved": ck.saved.map(f5),
                       "Separate implementation": ck.independent.map(f5), "Absolute difference": ck.abs_diff.map(f5),
                       "Saved 95% CI": [f"{f5(a)} to {f5(b)}" if pd.notna(a) else "" for a, b in zip(ck.saved_ci_low, ck.saved_ci_high)],
                       "Separate 95% CI": [f"{f5(a)} to {f5(b)}" if pd.notna(a) else ""
                                           for a, b in zip(ck.independent_ci_low, ck.independent_ci_high)]})
    s2 = json.loads((RES / "music_primary_assessment.json").read_text())

    parts = ["# Manuscript tables (auto-generated)", "",
             "Generated by `scripts/make_music_manuscript_tables.py` from saved outputs; do not edit by hand.", "",
             "## Table 1. Baseline characteristics of the analysis cohort", "",
             "Creatinine and NT-proBNP entered the models on the log scale; back-transformed medians are shown. " + no_death_note(), "",
             md(load_or_build_baseline()), "",
             "## Table 2. Participant flow", "", md(fl), "",
             f"No inconsistent outcome records; {s2['outcomes']['n_exit_blank_read_as_survivor']} blank exit codes "
             "read as survivors (cause of death = 0).", "",
             "## Table 3. Discrimination of the model hierarchy (all-cause death, complete case)", "",
             "Ridge Cox models, nested 5-fold cross-validation (outer folds stratified on the event, seed 42). "
             "C: Harrell's C of out-of-fold (OOF) linear predictors.", "", md(t3), "",
             "## Table 4. Incremental discrimination of PFC and OTIA", "",
             "ΔC: difference in Harrell's C (pooled OOF). 95% CI: paired, event-stratified subject bootstrap "
             "(1,000 resamples) on fixed OOF predictions; multiple-imputation rows pooled with Rubin's rules. "
             "The CIs do not include model-refitting variability.", "", md(t2), "",
             "## Table 5. Descriptive association (Cox model adjusted for M0 covariates)", "",
             "HR per SD of the log-transformed index; Wald CI and subject-level percentile bootstrap CI (2,000 resamples). The SD used for scaling was computed once in the 508-patient analysis cohort and kept fixed in all bootstrap resamples.",
             "", md(t4), "",
             "## Supplementary Table S1. Post hoc sensitivity analysis: extended ridge penalty grid", "", md(ts), "",
             "## Supplementary Table S2. Recomputation from saved OOF predictions using a separate implementation", "",
             "Second calculation by the same analyst (separate implementation of Harrell's C; unstratified bootstrap, "
             "different seed); not an independent review. `M2_Sensitivity` (PFC row only) is the sensitivity model of the "
             "protocol panel used by protocol v2: M0 + PFC + LH-PAC robust modulation index (`lhpac_robust_mi`); it is not "
             "part of protocol v3 and is shown only so that every saved C is recomputed. The two CIs use different bootstrap "
             "schemes, so they are not expected to match.", "", md(ck), ""]
    parts += r1_tables(md)
    parts = insert_table6(parts, md)
    parts += r3_tables(md)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(parts) + "\n")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
