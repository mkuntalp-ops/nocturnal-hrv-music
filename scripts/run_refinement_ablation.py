"""Step 4 quantitative ablation: 125 Hz parabolic R-peak proof + PhysioNet real-ECG refinements."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

from hrv_dynamics.baselines import compute_all_metrics
from hrv_dynamics.lhpac import lhpac_with_iaaft
from hrv_dynamics.pfc import compute_pfc_multilag, pfc_with_iaaft
from hrv_dynamics.preprocessing import (
    detect_rpeaks_from_ecg,
    extract_clean_windows,
    load_wfdb_rr,
    select_quiescent_windows,
)
from hrv_dynamics.stats import (
    bh_fdr,
    cliffs_delta,
    evaluate_nested_cv,
    evaluate_repeated_nested_cv,
)
from hrv_dynamics.synthetic import gen_asymmetric_autonomic, gen_coupled_lhpac

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "physionet"
RESULTS_DIR = ROOT / "results"
FIGURES_DIR = ROOT / "figures"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)


def _synth_ecg_1000hz_to_125hz(
    n_beats: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Synthesize realistic 1000 Hz ECG + 8x decimated 125 Hz ECG with continuous R-peak truth."""
    rr_true_raw = 0.50 * gen_coupled_lhpac(
        n_beats, mod_depth=0.55, mean_rr=860.0, rng=rng
    ) + 0.50 * gen_asymmetric_autonomic(n_beats, mean_rr=860.0, sd_rr=30.0, rng=rng)
    fs_hi = 1000.0
    r_times = 1.0 + np.cumsum(np.concatenate([[0.0], rr_true_raw / 1000.0]))
    n_hi = int(np.ceil((r_times[-1] + 1.5) * fs_hi))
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
    return r_times, rr_true_raw, ecg_hi[::8]


def run_parabolic_125hz_validation(n_trials: int = 10) -> pd.DataFrame:
    """Prove sub-sample parabolic R-peak interpolation eliminates 125 Hz quantization errors."""
    rng = np.random.default_rng(2026)
    rows: list[dict[str, Any]] = []

    for trial in range(n_trials):
        r_true_sec, rr_true_all, ecg_125 = _synth_ecg_1000hz_to_125hz(1050, rng=rng)
        res_int = detect_rpeaks_from_ecg(ecg_125, fs=125.0, use_parabolic=False)
        res_par = detect_rpeaks_from_ecg(ecg_125, fs=125.0, use_parabolic=True)

        # Evaluate matched interior beats [2:-2] against ground-truth timestamps.
        t_inner = r_true_sec[2:-2]
        rr_gt = np.diff(t_inner) * 1000.0
        gt_metrics = compute_all_metrics(rr_gt, include_iaaft=False, rng=42 + trial)

        def _match_peaks(r_det: np.ndarray) -> tuple[float, float, np.ndarray]:
            matched_t = []
            errs_ms = []
            for tr in t_inner:
                j = int(np.argmin(np.abs(r_det - tr)))
                matched_t.append(float(r_det[j]))
                errs_ms.append(float((r_det[j] - tr) * 1000.0))
            matched_arr = np.asarray(matched_t, dtype=np.float64)
            rr_det = np.diff(matched_arr) * 1000.0
            rpeak_rmse = float(np.sqrt(np.mean(np.square(errs_ms))))
            rr_mae = float(np.mean(np.abs(rr_det - rr_gt)))
            return rpeak_rmse, rr_mae, rr_det

        rmse_int, mae_int, rr_int = _match_peaks(res_int["rpeak_sec"])
        rmse_par, mae_par, rr_par = _match_peaks(res_par["rpeak_sec"])

        m_int = compute_all_metrics(rr_int, include_iaaft=False, rng=42 + trial)
        m_par = compute_all_metrics(rr_par, include_iaaft=False, rng=42 + trial)

        track_cols = [
            "otia_tie_rate", "pfc_rms", "pfc_rms_lag2", "pfc_rms_multi",
            "lhpac_z_shift", "sf_lf", "otia_jsd", "otia_naive_jsd",
        ]
        for mode, rmse, mae, m_dict in [
            ("ground_truth_continuous", 0.0, 0.0, gt_metrics),
            ("ecg_125hz_integer", rmse_int, mae_int, m_int),
            ("ecg_125hz_parabolic", rmse_par, mae_par, m_par),
        ]:
            rec: dict[str, Any] = {
                "trial": trial,
                "pipeline": mode,
                "rpeak_rmse_ms": rmse,
                "rr_mae_ms": mae,
            }
            for col in track_cols:
                rec[col] = float(m_dict[col])
                rec[f"abs_err_{col}"] = abs(float(m_dict[col]) - float(gt_metrics[col]))
            rows.append(rec)

    df = pd.DataFrame(rows)
    df.to_csv(RESULTS_DIR / "parabolic_125hz_validation.csv", index=False)
    return df


def load_cached_physionet_windows() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Reload cached clean windows + add multi-lag PFC without any network access."""
    df_win = pd.read_csv(RESULTS_DIR / "physionet_window_features.csv")

    lag_map: dict[tuple[str, int], dict[str, float]] = {}
    win_obj_by_subj: dict[str, list[dict[str, Any]]] = {}
    subj_meta: dict[str, dict[str, Any]] = {}

    for ds, grp_fn in [
        ("nsr2db", lambda s: "NSR"),
        ("chf2db", lambda s: "CHF"),
        ("fantasia", lambda s: "Young" if "y" in s.lower() else "Elderly"),
    ]:
        for hea in sorted((DATA_DIR / ds).glob("*.hea")):
            sid = hea.stem
            loaded = load_wfdb_rr(hea.with_suffix(""), annotator="ecg")
            wins = extract_clean_windows(
                loaded["rr_ms"],
                is_nn=loaded["is_nn"],
                window_sec=900.0,
                max_artifact_frac=0.05,
                min_beats=550,
                max_windows=12,
            )
            if not wins:
                continue
            win_obj_by_subj[sid] = wins
            subj_meta[sid] = {"dataset": ds, "group": grp_fn(sid), "record_prefix": str(hea.with_suffix(""))}
            for w in wins:
                lag_map[(sid, int(w["window_idx"]))] = compute_pfc_multilag(w["rr_ms"], lags=(1, 2, 3, 4))

    for col in ("pfc_rms_lag2", "pfc_rms_lag3", "pfc_rms_lag4", "pfc_net_lag2", "pfc_rms_multi"):
        if col == "pfc_rms_multi":
            # Default 2-lag clinical panel average: (lag=1 + lag=2) / 2
            df_win[col] = [
                0.5 * (
                    lag_map[(r.subject_id, int(r.window_idx))]["pfc_rms_lag1"]
                    + lag_map[(r.subject_id, int(r.window_idx))]["pfc_rms_lag2"]
                )
                for r in df_win.itertuples()
            ]
        else:
            df_win[col] = [lag_map[(r.subject_id, int(r.window_idx))][col] for r in df_win.itertuples()]

    # Verify numerical alignment between cached pfc_rms and recomputed lag=1.
    max_diff = max(
        abs(float(r.pfc_rms) - lag_map[(r.subject_id, int(r.window_idx))]["pfc_rms_lag1"])
        for r in df_win.itertuples()
    )
    if max_diff > 1e-9:
        raise RuntimeError(f"Window alignment mismatch: max |pfc_rms - lag1| = {max_diff}")

    # Select top-3 quiescent windows per subject using select_quiescent_windows.
    quiescent_keys: set[tuple[str, int]] = set()
    for sid, wins in win_obj_by_subj.items():
        q_wins = select_quiescent_windows(wins, top_k=3, max_trend_ms_per_min=15.0, rank_by="slowest_hr")  # legacy Step 4 rule
        for qw in q_wins:
            quiescent_keys.add((sid, int(qw["window_idx"])))

    is_q = [((r.subject_id, int(r.window_idx)) in quiescent_keys) for r in df_win.itertuples()]
    df_win_q = df_win[is_q].copy()

    meta_cols = ["subject_id", "dataset", "group", "age", "sex", "fs_hz"]
    num_cols = [
        c
        for c in df_win.columns
        if c not in set(meta_cols) | {"window_idx", "start_sec", "n_beats"}
        and pd.api.types.is_numeric_dtype(df_win[c])
    ]
    df_all = df_win.groupby(meta_cols, dropna=False, as_index=False)[num_cols].median()
    df_q = df_win_q.groupby(meta_cols, dropna=False, as_index=False)[num_cols].median()
    df_all["window_view"] = "Step3_All12_Median"
    df_q["window_view"] = "Step4_Quiescent_Top3"
    return df_all, df_q, df_win_q


def compute_univariate_ablation(df_all: pd.DataFrame, df_q: pd.DataFrame) -> pd.DataFrame:
    metrics = [
        "pfc_rms", "pfc_rms_lag2", "pfc_rms_lag3", "pfc_rms_lag4", "pfc_rms_multi",
        "lhpac_mi", "lhpac_z_shift", "sbf_contrast", "sf_lf", "otia_jsd",
    ]
    rows_all = []
    for view_name, df_s in [("Step3_All12_Median", df_all), ("Step4_Quiescent_Top3", df_q)]:
        for task_name, g0, g1 in [("NSR_vs_CHF", "NSR", "CHF"), ("Young_vs_Elderly", "Young", "Elderly")]:
            d0 = df_s[df_s["group"] == g0]
            d1 = df_s[df_s["group"] == g1]
            trows = []
            for m in metrics:
                x0 = d0[m].dropna().to_numpy(dtype=np.float64)
                x1 = d1[m].dropna().to_numpy(dtype=np.float64)
                _, p_val = stats.mannwhitneyu(x1, x0, alternative="two-sided")
                cd = cliffs_delta(x1, x0)
                y_bin = np.concatenate([np.zeros(x0.size, dtype=int), np.ones(x1.size, dtype=int)])
                raw_auc = float(roc_auc_score(y_bin, np.concatenate([x0, x1])))
                trows.append(
                    {
                        "window_view": view_name,
                        "task": task_name,
                        "metric": m,
                        "med_ref": float(np.median(x0)),
                        "med_case": float(np.median(x1)),
                        "cliffs_delta": cd,
                        "univar_auc": max(raw_auc, 1.0 - raw_auc),
                        "p_value": float(p_val),
                    }
                )
            tdf = pd.DataFrame(trows)
            tdf["fdr_q"] = bh_fdr(tdf["p_value"].to_numpy())
            rows_all.append(tdf)
    out = pd.concat(rows_all, ignore_index=True)
    out.to_csv(RESULTS_DIR / "physionet_refinement_univariate.csv", index=False)
    return out


def compute_refined_vif(df_all: pd.DataFrame, df_q: pd.DataFrame) -> pd.DataFrame:
    candidates = ["lhpac_z_shift", "pfc_rms_lag2", "pfc_rms_multi", "sf_lf", "sbf_contrast"]
    baselines = [
        "mean_rr", "sdnn", "rmssd", "pnn50", "lf_power", "hf_power", "lf_hf_ratio",
        "sd1", "sd2", "sd1_sd2", "ccm", "ccm_signed", "porta_pi", "guzik_gi", "yan_ai",
        "sampen", "pe_d3", "dfa_alpha1", "dc",
    ]
    vif_preds = [
        "sdnn", "rmssd", "lf_hf_ratio", "ccm", "porta_pi", "guzik_gi",
        "yan_ai", "sampen", "pe_d3", "dfa_alpha1", "dc",
    ]
    rows = []
    for view_name, df_s in [("Step3_All12_Median", df_all), ("Step4_Quiescent_Top3", df_q)]:
        corr_sub = df_s[candidates + baselines].corr(method="spearman").loc[candidates, baselines]
        for cand in candidates:
            sub = df_s[[cand] + vif_preds].dropna()
            X = sub[vif_preds].to_numpy(dtype=np.float64)
            sd_x = np.std(X, axis=0)
            X = (X - np.mean(X, axis=0)) / np.where(sd_x > 1e-12, sd_x, 1.0)
            Xd = np.column_stack([np.ones(X.shape[0]), X])
            y = sub[cand].to_numpy(dtype=np.float64)
            beta, *_ = np.linalg.lstsq(Xd, y, rcond=None)
            ss_res = float(np.sum((y - Xd @ beta) ** 2))
            ss_tot = float(np.sum((y - np.mean(y)) ** 2))
            r2 = max(0.0, 1.0 - ss_res / ss_tot) if ss_tot > 1e-12 else 0.0
            vif = 1.0 / max(1e-6, 1.0 - r2)
            rows.append(
                {
                    "window_view": view_name,
                    "candidate": cand,
                    "r2_on_baselines": r2,
                    "vif": vif,
                    "max_abs_spearman": float(corr_sub.loc[cand].abs().max()),
                    "closest_baseline": str(corr_sub.loc[cand].abs().idxmax()),
                }
            )
    df_vif = pd.DataFrame(rows)
    df_vif.to_csv(RESULTS_DIR / "physionet_refinement_vif.csv", index=False)
    return df_vif


def run_multilag_iaaft_check(df_win_q: pd.DataFrame) -> pd.DataFrame:
    """40-surrogate IAAFT audit on single quietest window for 40 subjects (lag=1 vs lag=2)."""
    picks: list[tuple[str, int, str, str]] = []
    # Pick first 15 NSR, 15 CHF, 5 Young, 5 Elderly using their top quiescent window.
    top1 = (
        df_win_q.sort_values(["subject_id", "mean_rr"], ascending=[True, False])
        .groupby("subject_id", as_index=False)
        .first()
    )
    for grp, target_n in [("NSR", 15), ("CHF", 15), ("Young", 5), ("Elderly", 5)]:
        sub = top1[top1["group"] == grp].sort_values("subject_id").head(target_n)
        for r in sub.itertuples():
            picks.append((str(r.subject_id), int(r.window_idx), str(r.dataset), str(r.group)))

    rng = np.random.default_rng(142)
    rows = []
    for sid, widx, ds, grp in picks:
        loaded = load_wfdb_rr(DATA_DIR / ds / sid, annotator="ecg")
        wins = extract_clean_windows(
            loaded["rr_ms"], is_nn=loaded["is_nn"], window_sec=900.0, max_artifact_frac=0.05, min_beats=550, max_windows=12
        )
        match = [w for w in wins if int(w["window_idx"]) == widx]
        if not match:
            continue
        rr = match[0]["rr_ms"]
        p1 = pfc_with_iaaft(rr, n_surrogates=40, rng=rng, lag=1)
        p2 = pfc_with_iaaft(rr, n_surrogates=40, rng=rng, lag=2)
        pac = lhpac_with_iaaft(rr, n_iaaft=40, rng=rng)
        rows.append(
            {
                "subject_id": sid,
                "dataset": ds,
                "group": grp,
                "fs_hz": loaded["fs"],
                "pfc_lag1": p1["pfc_rms"],
                "pfc_lag1_z_iaaft": p1["pfc_z_iaaft"],
                "pfc_lag1_reject": float(p1["pfc_p_iaaft"] < 0.05),
                "pfc_lag2": p2["pfc_rms"],
                "pfc_lag2_z_iaaft": p2["pfc_z_iaaft"],
                "pfc_lag2_reject": float(p2["pfc_p_iaaft"] < 0.05),
                "lhpac_z_shift": float(pac["lhpac_z_shift"]),
                "lhpac_z_iaaft": float(pac["lhpac_z_iaaft"]),
                "lhpac_reject": float(float(pac["lhpac_p_iaaft"]) < 0.05),
            }
        )
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS_DIR / "physionet_multilag_iaaft.csv", index=False)
    return df


def run_ablation_models(df_all: pd.DataFrame, df_q: pd.DataFrame) -> pd.DataFrame:
    f_linear = ["mean_rr", "sdnn", "rmssd", "lf_hf_ratio"]
    f_nl = ["ccm", "porta_pi", "guzik_gi", "sampen", "dfa_alpha1", "dc"]
    f_old = ["lhpac_mi", "pfc_rms", "sbf_contrast"]
    f_new = ["lhpac_z_shift", "pfc_rms_multi", "sf_lf"]
    f_new_sbf = ["lhpac_z_shift", "pfc_rms_lag2", "sbf_contrast"]

    all_rows = []
    for view_name, df_s in [("Step3_All12_Median", df_all), ("Step4_Quiescent_Top3", df_q)]:
        tasks = [
            ("NSR_vs_CHF", df_s[df_s["group"].isin(["NSR", "CHF"])].copy(), [], "CHF"),
            ("NSR_vs_CHF_AgeAdj", df_s[df_s["group"].isin(["NSR", "CHF"])].dropna(subset=["age"]).copy(), ["age"], "CHF"),
            ("Young_vs_Elderly", df_s[df_s["group"].isin(["Young", "Elderly"])].copy(), [], "Elderly"),
        ]
        for task_name, sub_raw, covs, pos_grp in tasks:
            sub = sub_raw.reset_index(drop=True)
            sub["target"] = (sub["group"] == pos_grp).astype(int)
            base_lin = covs + f_linear
            feature_sets = {
                "M0_Linear": base_lin,
                "M1_LinPlusNonlinBase": base_lin + f_nl,
                "M2_Step3_Old": base_lin + f_old,
                "M2_Step4_Refined": base_lin + f_new,
                "M2_Step4_Lag2SBF": base_lin + f_new_sbf,
                "M3_Step4_Full": base_lin + f_nl + f_new,
            }
            compare_pairs = [
                ("M2_Step3_Old", "M0_Linear"),
                ("M2_Step4_Refined", "M0_Linear"),
                ("M2_Step4_Lag2SBF", "M0_Linear"),
                ("M3_Step4_Full", "M1_LinPlusNonlinBase"),
            ]
            single_df, _ = evaluate_nested_cv(sub, feature_sets, "target", compare_pairs, n_splits=5, n_boot=1000, seed=42)
            rep_df = evaluate_repeated_nested_cv(sub, feature_sets, "target", compare_pairs, n_splits=5, n_repeats=10, seed=42)
            merged = single_df.merge(
                rep_df[["model", "mean_auc", "sd_auc", "mean_delta_auc", "sd_delta_auc", "median_delong_p", "frac_positive_delta", "mean_continuous_nri"]],
                on="model",
                how="left",
            )
            merged.insert(0, "task", task_name)
            merged.insert(0, "window_view", view_name)
            all_rows.append(merged)

    df_out = pd.concat(all_rows, ignore_index=True)
    df_out.to_csv(RESULTS_DIR / "physionet_refinement_ablation.csv", index=False)
    return df_out


def make_ablation_figure(
    df_par: pd.DataFrame,
    df_uni: pd.DataFrame,
    df_ia: pd.DataFrame,
    df_abl: pd.DataFrame,
    df_vif: pd.DataFrame,
) -> None:
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.3})
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.2))

    # Panel A: 125 Hz Parabolic Proof (RR MAE and Tie Rate)
    ax = axes[0, 0]
    p_sum = df_par.groupby("pipeline")[["rr_mae_ms", "otia_tie_rate"]].mean()
    pipes = ["ecg_125hz_integer", "ecg_125hz_parabolic", "ground_truth_continuous"]
    lbls = ["125 Hz\nInteger", "125 Hz\nParabolic", "Ground Truth\n(Continuous)"]
    x = np.arange(len(pipes))
    mae_vals = [float(p_sum.loc[p, "rr_mae_ms"]) for p in pipes]
    tie_pct = [100.0 * float(p_sum.loc[p, "otia_tie_rate"]) for p in pipes]
    w = 0.36
    b1 = ax.bar(x - w / 2, mae_vals, width=w, color="#2563eb", label="RR MAE (ms)")
    b2 = ax.bar(x + w / 2, tie_pct, width=w, color="#f59e0b", label="Exact Tie Rate (%)")
    for rect, val in zip(b1, mae_vals):
        ax.text(rect.get_x() + rect.get_width() / 2, val + 0.3, f"{val:.2f} ms", ha="center", va="bottom", fontsize=8)
    for rect, val in zip(b2, tie_pct):
        ax.text(rect.get_x() + rect.get_width() / 2, val + 0.3, f"{val:.1f}%", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(x, lbls)
    ax.set_ylabel("Error / Tie Rate")
    ax.set_ylim(0, max(max(mae_vals), max(tie_pct)) * 1.25 + 1.0)
    ax.set_title("(A) 125 Hz Parabolic R-Peak Refinement (10 Synthetic ECGs)")
    ax.legend(framealpha=0.9, fontsize=8.5)

    # Panel B: Real PhysioNet Multi-Lag PFC (NSR vs CHF AUC + IAAFT z)
    ax = axes[0, 1]
    combos = [
        ("Step3_All12_Median", "pfc_rms", "All-24h\nLag 1"),
        ("Step3_All12_Median", "pfc_rms_lag2", "All-24h\nLag 2"),
        ("Step4_Quiescent_Top3", "pfc_rms", "Quiescent\nLag 1"),
        ("Step4_Quiescent_Top3", "pfc_rms_lag2", "Quiescent\nLag 2"),
        ("Step4_Quiescent_Top3", "pfc_rms_multi", "Quiescent\nMulti (1+2)"),
    ]
    aucs, qlbls, colors = [], [], []
    for vw, met, lb in combos:
        row = df_uni[(df_uni["window_view"] == vw) & (df_uni["task"] == "NSR_vs_CHF") & (df_uni["metric"] == met)].iloc[0]
        aucs.append(float(row["univar_auc"]))
        qlbls.append(lb)
        colors.append("#94a3b8" if "All" in lb else ("#0d9488" if "Lag" in lb else "#1d4ed8"))
    xb = np.arange(len(combos))
    bars = ax.bar(xb, aucs, color=colors, width=0.55)
    for rect, val in zip(bars, aucs):
        ax.text(rect.get_x() + rect.get_width() / 2, val + 0.015, f"{val:.3f}", ha="center", va="bottom", fontsize=8.5)
    z1_med = float(df_ia["pfc_lag1_z_iaaft"].median())
    z2_med = float(df_ia["pfc_lag2_z_iaaft"].median())
    ax.axhline(0.5, ls="--", color="#64748b", lw=1.0)
    ax.set_xticks(xb, qlbls)
    ax.set_ylim(0.4, 1.0)
    ax.set_ylabel("Univariate ROC AUC (NSR vs. CHF)")
    ax.set_title(f"(B) Real-ECG Multi-Lag & Quiescent PFC (IAAFT z_med: L1={z1_med:.2f}, L2={z2_med:.2f})")

    # Panel C: Nested CV Ablation (Single-Split & 10-Repeat Mean AUC on Quiescent)
    ax = axes[1, 0]
    sub_q = df_abl[(df_abl["window_view"] == "Step4_Quiescent_Top3") & (df_abl["task"].isin(["NSR_vs_CHF", "Young_vs_Elderly"]))]
    models_show = ["M0_Linear", "M1_LinPlusNonlinBase", "M2_Step3_Old", "M2_Step4_Refined", "M3_Step4_Full"]
    short_m = ["M0\nLinear", "M1\nLin+NL", "M2 (Step 3)\nOld Panel", "M2 (Step 4)\nRefined", "M3 (Step 4)\nFull"]
    xm = np.arange(len(models_show))
    mw = 0.36
    chf_aucs = [float(sub_q[(sub_q["task"] == "NSR_vs_CHF") & (sub_q["model"] == m)]["mean_auc"].iloc[0]) for m in models_show]
    age_aucs = [float(sub_q[(sub_q["task"] == "Young_vs_Elderly") & (sub_q["model"] == m)]["mean_auc"].iloc[0]) for m in models_show]
    bc = ax.bar(xm - mw / 2, chf_aucs, width=mw, color="#dc2626", alpha=0.85, label="NSR vs. CHF (10x5-CV)")
    ba = ax.bar(xm + mw / 2, age_aucs, width=mw, color="#2563eb", alpha=0.85, label="Young vs. Elderly (10x5-CV)")
    for rect, val in zip(bc, chf_aucs):
        ax.text(rect.get_x() + rect.get_width() / 2, val + 0.008, f"{val:.3f}", ha="center", va="bottom", fontsize=7.5)
    for rect, val in zip(ba, age_aucs):
        ax.text(rect.get_x() + rect.get_width() / 2, val + 0.008, f"{val:.3f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(xm, short_m)
    ax.set_ylim(0.75, 1.03)
    ax.set_ylabel("10-Repeat 5-Fold Nested CV Mean AUC")
    ax.set_title("(C) Quiescent Top-3 Windows: Model Hierarchy Ablation")
    ax.legend(loc="lower right", framealpha=0.9, fontsize=8.5)

    # Panel D: Real-Data VIF of Refined Panel (Quiescent Top-3)
    ax = axes[1, 1]
    vq = df_vif[df_vif["window_view"] == "Step4_Quiescent_Top3"].sort_values("vif")
    yb = np.arange(len(vq))
    vcols = ["#0d9488" if v < 5.0 else "#dc2626" for v in vq["vif"]]
    ax.barh(yb, vq["vif"], color=vcols, height=0.55)
    ax.axvline(5.0, ls="--", color="#b91c1c", lw=1.2, label="Collinearity threshold (VIF = 5)")
    for yi, r in enumerate(vq.itertuples()):
        ax.text(r.vif + 0.1, yi, f"VIF={r.vif:.2f} (|rho|_max={r.max_abs_spearman:.2f}, {r.closest_baseline})", va="center", fontsize=8)
    ax.set_yticks(yb, vq["candidate"])
    ax.set_xlim(0, max(5.8, float(vq["vif"].max()) * 1.45))
    ax.set_xlabel("Variance Inflation Factor (vs. 11 Classical/NL Baselines)")
    ax.set_title("(D) Real-Data Independence & Orthogonality (Quiescent Windows)")
    ax.legend(loc="lower right", framealpha=0.9, fontsize=8.5)

    fig.suptitle("Step 4 Engineering Refinements: Sub-Sample ECG, Multi-Lag PFC & Panel Validation", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig9_refinement_ablation.png", dpi=200)
    plt.close(fig)


def main() -> None:
    df_par = run_parabolic_125hz_validation(n_trials=10)
    print("=== 125 HZ PARABOLIC VALIDATION SUMMARY ===")
    print(
        df_par.groupby("pipeline")[
            ["rpeak_rmse_ms", "rr_mae_ms", "otia_tie_rate", "abs_err_pfc_rms", "abs_err_pfc_rms_lag2", "abs_err_otia_naive_jsd", "abs_err_lhpac_z_shift"]
        ]
        .mean()
        .round(4)
        .to_string()
    )

    df_all, df_q, df_win_q = load_cached_physionet_windows()
    df_uni = compute_univariate_ablation(df_all, df_q)
    print("\n=== UNIVARIATE ABLATION (SELECTED METRICS) ===")
    print(
        df_uni[df_uni["metric"].isin(["pfc_rms", "pfc_rms_lag2", "pfc_rms_multi", "lhpac_mi", "lhpac_z_shift", "sbf_contrast", "sf_lf"])][
            ["window_view", "task", "metric", "cliffs_delta", "univar_auc", "fdr_q"]
        ]
        .round(4)
        .to_string(index=False)
    )

    df_vif = compute_refined_vif(df_all, df_q)
    print("\n=== REFINED VIF CHECK ===")
    print(df_vif.round(4).to_string(index=False))

    df_ia = run_multilag_iaaft_check(df_win_q)
    print("\n=== REAL-ECG MULTI-LAG IAAFT SUMMARY (N=40) ===")
    print(
        df_ia.groupby("group")[["pfc_lag1", "pfc_lag1_z_iaaft", "pfc_lag1_reject", "pfc_lag2", "pfc_lag2_z_iaaft", "pfc_lag2_reject", "lhpac_z_iaaft", "lhpac_reject"]]
        .median()
        .round(3)
        .to_string()
    )
    print("Mean reject rates (lag1, lag2, lhpac):", df_ia[["pfc_lag1_reject", "pfc_lag2_reject", "lhpac_reject"]].mean().round(3).to_dict())

    df_abl = run_ablation_models(df_all, df_q)
    print("\n=== NESTED CV & 10-REPEAT ABLATION ===")
    print(
        df_abl[
            ["window_view", "task", "model", "auc", "delta_auc", "delong_p", "continuous_nri", "mean_auc", "sd_auc", "mean_delta_auc", "frac_positive_delta", "mean_continuous_nri"]
        ]
        .round(4)
        .to_string(index=False)
    )

    make_ablation_figure(df_par, df_uni, df_ia, df_abl, df_vif)
    print(f"\nSaved figure -> {FIGURES_DIR / 'fig9_refinement_ablation.png'}")


if __name__ == "__main__":
    main()
