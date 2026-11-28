"""Reproducible synthetic & surrogate validation tournament for candidate HRV indices."""

from __future__ import annotations

from pathlib import Path
import time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from hrv_dynamics.baselines import compute_all_metrics
from hrv_dynamics.ert import compute_ert
from hrv_dynamics.lhpac import compute_lhpac, lhpac_with_iaaft
from hrv_dynamics.otia import compute_otia
from hrv_dynamics.pfc import compute_pfc, pfc_with_iaaft
from hrv_dynamics.sbf import compute_sbf
from hrv_dynamics.surrogates import iaaft_surrogate
from hrv_dynamics.synthetic import (
    gen_asymmetric_autonomic,
    gen_coupled_lhpac,
    gen_linear_ar2,
    gen_spurious_harmonic_lf,
    gen_white_noise,
    inject_ectopics,
    quantize_rr,
)

ROOT = Path("/Volumes/KIOXIA/Projects/new-hrv-indices")
RESULTS_DIR = ROOT / "results"
FIGURES_DIR = ROOT / "figures"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)


def _cohens_d(x: np.ndarray, y: np.ndarray) -> float:
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    if x.size < 2 or y.size < 2:
        return float("nan")
    vx = float(np.var(x, ddof=1))
    vy = float(np.var(y, ddof=1))
    pooled = np.sqrt(((x.size - 1) * vx + (y.size - 1) * vy) / (x.size + y.size - 2))
    return float((np.mean(x) - np.mean(y)) / pooled) if pooled > 1e-12 else 0.0


def run_experiment_1_surrogates(rng: np.random.Generator) -> pd.DataFrame:
    """Experiment 1: IAAFT surrogate nonlinearity & false-positive audit (G1-G5)."""
    n_beats = 900
    n_runs = 10
    n_iaaft = 40

    generators = {
        "G1_WhiteNoise": lambda r: gen_white_noise(n_beats, rng=r),
        "G2_LinearAR2": lambda r: gen_linear_ar2(n_beats, rng=r),
        "G3_AsymAutonomic": lambda r: gen_asymmetric_autonomic(n_beats, rng=r),
        "G4_CoupledLHPAC": lambda r: gen_coupled_lhpac(n_beats, mod_depth=0.65, rng=r),
        "G5_HarmonicSaw": lambda r: gen_spurious_harmonic_lf(n_beats, rng=r),
    }

    rows = []
    for gname, gfn in generators.items():
        for run_idx in range(n_runs):
            rr = gfn(rng)
            pfc_res = pfc_with_iaaft(rr, n_surrogates=n_iaaft, rng=rng)
            pac_res = lhpac_with_iaaft(rr, n_iaaft=n_iaaft, rng=rng)
            obs_otia = compute_otia(rr)
            obs_sbf = compute_sbf(rr)
            obs_ert = compute_ert(rr)

            # Evaluate OTIA, SBF, and ERT against the same 40 IAAFT surrogates.
            s_otia = np.empty(n_iaaft)
            s_sbf = np.empty(n_iaaft)
            s_ert = np.empty(n_iaaft)
            for k in range(n_iaaft):
                s_rr = iaaft_surrogate(rr, rng=rng)
                s_otia[k] = compute_otia(s_rr)["otia_jsd"]
                s_sbf[k] = compute_sbf(s_rr)["sbf_contrast"]
                s_ert[k] = compute_ert(s_rr)["ert_median"]

            def _z_p(obs_val: float, surr: np.ndarray, two_sided: bool = False) -> tuple[float, float]:
                valid = surr[np.isfinite(surr)]
                if not np.isfinite(obs_val) or valid.size < 5:
                    return float("nan"), float("nan")
                mu = float(np.mean(valid))
                sd = float(np.std(valid, ddof=1))
                z = (obs_val - mu) / sd if sd > 1e-12 else 0.0
                if two_sided:
                    p = float((np.sum(np.abs(valid - mu) >= abs(obs_val - mu)) + 1.0) / (valid.size + 1.0))
                    z = abs(z)
                else:
                    p = float((np.sum(valid >= obs_val) + 1.0) / (valid.size + 1.0))
                return z, p

            z_otia, p_otia = _z_p(obs_otia["otia_jsd"], s_otia, two_sided=False)
            z_sbf, p_sbf = _z_p(obs_sbf["sbf_contrast"], s_sbf, two_sided=True)
            z_ert, p_ert = _z_p(obs_ert["ert_median"], s_ert, two_sided=True)

            rows.append(
                {
                    "generator": gname,
                    "run": run_idx,
                    "pfc_rms": pfc_res["pfc_rms"],
                    "pfc_z_iaaft": pfc_res["pfc_z_iaaft"],
                    "pfc_reject": float(pfc_res["pfc_p_iaaft"] < 0.05),
                    "pfc_naive_curl": pfc_res["pfc_naive_curl"],
                    "pfc_naive_z_iaaft": pfc_res["pfc_naive_z_iaaft"],
                    "lhpac_mi": float(pac_res["lhpac_mi"]),
                    "lhpac_z_shift": float(pac_res["lhpac_z_shift"]),
                    "lhpac_z_iaaft": float(pac_res["lhpac_z_iaaft"]),
                    "lhpac_reject_shift": float(float(pac_res["lhpac_p_shift"]) < 0.05),
                    "lhpac_reject_iaaft": float(float(pac_res["lhpac_p_iaaft"]) < 0.05),
                    "lhpac_harmonic_flag": float(bool(pac_res["lhpac_harmonic_flag"])),
                    "otia_jsd": obs_otia["otia_jsd"],
                    "otia_z_iaaft": z_otia,
                    "otia_reject": float(p_otia < 0.05) if np.isfinite(p_otia) else float("nan"),
                    "sbf_contrast": obs_sbf["sbf_contrast"],
                    "sbf_z_iaaft": z_sbf,
                    "sbf_reject": float(p_sbf < 0.05) if np.isfinite(p_sbf) else float("nan"),
                    "ert_median": obs_ert["ert_median"],
                    "ert_z_iaaft": z_ert,
                    "ert_reject": float(p_ert < 0.05) if np.isfinite(p_ert) else float("nan"),
                }
            )

    df = pd.DataFrame(rows)
    df.to_csv(RESULTS_DIR / "surrogate_validation.csv", index=False)
    return df


def run_experiment_2_lhpac_dose(rng: np.random.Generator) -> pd.DataFrame:
    """Experiment 2: LH-PAC modulation-depth dose response and harmonic control."""
    rows = []
    for depth in [0.0, 0.2, 0.4, 0.6, 0.8]:
        for run_idx in range(10):
            rr = gen_coupled_lhpac(900, mod_depth=depth, rng=rng)
            res = compute_lhpac(rr, n_surrogates=200, rng=rng)
            rows.append(
                {
                    "condition": f"G4_m={depth:.1f}",
                    "mod_depth": depth,
                    "is_spurious": False,
                    "run": run_idx,
                    **res,
                }
            )
    for run_idx in range(10):
        rr = gen_spurious_harmonic_lf(900, f_lf=0.09, rng=rng)
        res = compute_lhpac(rr, n_surrogates=200, rng=rng)
        rows.append(
            {
                "condition": "G5_HarmonicSaw",
                "mod_depth": float("nan"),
                "is_spurious": True,
                "run": run_idx,
                **res,
            }
        )
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS_DIR / "lhpac_dose_response.csv", index=False)
    return df


def run_experiment_3_windows(rng: np.random.Generator) -> pd.DataFrame:
    """Experiment 3: Window-length stability & effect size (Cohen's d vs G2 AR2)."""
    windows = [120, 300, 900, 1800]
    n_runs = 15
    metrics = ["pfc_rms", "lhpac_mi", "lhpac_z_shift", "otia_jsd", "sbf_contrast", "ert_median"]

    rows = []
    for n_beats in windows:
        ar2_vals: dict[str, list[float]] = {m: [] for m in metrics}
        g3_vals: dict[str, list[float]] = {m: [] for m in metrics}
        g4_vals: dict[str, list[float]] = {m: [] for m in metrics}

        for _ in range(n_runs):
            r_ar2 = gen_linear_ar2(n_beats, rng=rng)
            r_g3 = gen_asymmetric_autonomic(n_beats, rng=rng)
            r_g4 = gen_coupled_lhpac(n_beats, mod_depth=0.65, rng=rng)

            for store, rr in ((ar2_vals, r_ar2), (g3_vals, r_g3), (g4_vals, r_g4)):
                pfc = compute_pfc(rr)
                pac = compute_lhpac(rr, n_surrogates=100, rng=rng)
                otia = compute_otia(rr)
                sbf = compute_sbf(rr)
                ert = compute_ert(rr)
                store["pfc_rms"].append(pfc["pfc_rms"])
                store["lhpac_mi"].append(float(pac["lhpac_mi"]))
                store["lhpac_z_shift"].append(float(pac["lhpac_z_shift"]))
                store["otia_jsd"].append(otia["otia_jsd"])
                store["sbf_contrast"].append(sbf["sbf_contrast"])
                store["ert_median"].append(ert["ert_median"])

        for m in metrics:
            # Target signal regime: G4 for LH-PAC/SBF, G3 for PFC/OTIA/ERT.
            sig_label = "G4_CoupledLHPAC" if m in {"lhpac_mi", "lhpac_z_shift", "sbf_contrast"} else "G3_AsymAutonomic"
            sig_arr = np.asarray(g4_vals[m] if sig_label == "G4_CoupledLHPAC" else g3_vals[m], dtype=np.float64)
            null_arr = np.asarray(ar2_vals[m], dtype=np.float64)

            valid_sig = sig_arr[np.isfinite(sig_arr)]
            mean_v = float(np.mean(valid_sig)) if valid_sig.size > 0 else float("nan")
            sd_v = float(np.std(valid_sig, ddof=1)) if valid_sig.size > 1 else float("nan")
            cv = abs(sd_v / mean_v) if (np.isfinite(mean_v) and abs(mean_v) > 1e-12) else float("nan")
            d_val = _cohens_d(sig_arr, null_arr)
            rows.append(
                {
                    "n_beats": n_beats,
                    "approx_min": round(n_beats * 0.85 / 60.0, 1),
                    "metric": m,
                    "target_signal": sig_label,
                    "mean": mean_v,
                    "sd": sd_v,
                    "cv": cv,
                    "cohens_d_vs_ar2": d_val,
                }
            )

    df = pd.DataFrame(rows)
    df.to_csv(RESULTS_DIR / "window_stability.csv", index=False)
    return df


def run_experiment_4_orthogonality(rng: np.random.Generator) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Experiment 4: Orthogonality & VIF across 120 heterogeneous synthetic subjects."""
    n_subjects = 120
    records = []
    for idx in range(n_subjects):
        regime = idx % 4
        mean_rr = float(rng.uniform(700.0, 1020.0))
        if regime == 0:
            rr = gen_linear_ar2(
                900,
                phi1=float(rng.uniform(0.75, 1.25)),
                phi2=float(rng.uniform(-0.55, -0.25)),
                mean_rr=mean_rr,
                sd_rr=float(rng.uniform(25.0, 65.0)),
                rng=rng,
            )
        elif regime == 1:
            rr = gen_asymmetric_autonomic(
                900, mean_rr=mean_rr, sd_rr=float(rng.uniform(25.0, 70.0)), rng=rng
            )
        elif regime == 2:
            rr = gen_coupled_lhpac(
                900,
                mod_depth=float(rng.uniform(0.0, 0.85)),
                f_lf=float(rng.uniform(0.06, 0.105)),
                f_hf=float(rng.uniform(0.20, 0.32)),
                mean_rr=mean_rr,
                rng=rng,
            )
        else:
            # Hybrid subject combining nonlinear autonomic bursts + LF-HF coupling.
            r1 = gen_asymmetric_autonomic(900, mean_rr=mean_rr, sd_rr=25.0, rng=rng) - mean_rr
            r2 = gen_coupled_lhpac(
                900, mod_depth=float(rng.uniform(0.2, 0.75)), mean_rr=mean_rr, rng=rng
            )
            rr = r2 + 0.65 * r1

        m = compute_all_metrics(rr, include_iaaft=False, rng=rng)
        records.append(m)

    cohort_df = pd.DataFrame(records)
    candidates = ["pfc_rms", "lhpac_mi", "lhpac_z_shift", "otia_jsd", "sbf_contrast", "ert_median"]
    baselines = [
        "mean_rr", "sdnn", "rmssd", "pnn50", "lf_power", "hf_power", "lf_hf_ratio",
        "sd1", "sd2", "sd1_sd2", "ccm", "ccm_signed", "porta_pi", "guzik_gi", "yan_ai",
        "sampen", "pe_d3", "dfa_alpha1", "dc",
    ]
    corr_full = cohort_df[candidates + baselines].corr(method="spearman")
    corr_sub = corr_full.loc[candidates, baselines]
    corr_sub.to_csv(RESULTS_DIR / "correlation_matrix.csv")

    # Compute R^2 and VIF of each candidate regressed on key non-collinear baseline predictors.
    vif_predictors = [
        "sdnn", "rmssd", "lf_hf_ratio", "ccm", "porta_pi", "guzik_gi", "yan_ai",
        "sampen", "pe_d3", "dfa_alpha1", "dc",
    ]
    vif_rows = []
    for cand in candidates:
        sub = cohort_df[[cand] + vif_predictors].dropna()
        X = sub[vif_predictors].to_numpy(dtype=np.float64)
        X = (X - np.mean(X, axis=0)) / np.where(np.std(X, axis=0) > 1e-12, np.std(X, axis=0), 1.0)
        X_design = np.column_stack([np.ones(X.shape[0]), X])
        y = sub[cand].to_numpy(dtype=np.float64)
        beta, *_ = np.linalg.lstsq(X_design, y, rcond=None)
        y_hat = X_design @ beta
        ss_res = float(np.sum((y - y_hat) ** 2))
        ss_tot = float(np.sum((y - np.mean(y)) ** 2))
        r2 = max(0.0, 1.0 - ss_res / ss_tot) if ss_tot > 1e-12 else 0.0
        vif = 1.0 / max(1e-6, 1.0 - r2)
        max_abs_rho = float(corr_sub.loc[cand].abs().max())
        top_corr_base = str(corr_sub.loc[cand].abs().idxmax())
        vif_rows.append(
            {
                "candidate": cand,
                "r2_on_baselines": r2,
                "vif": vif,
                "max_abs_spearman": max_abs_rho,
                "closest_baseline": top_corr_base,
            }
        )
    vif_df = pd.DataFrame(vif_rows)
    vif_df.to_csv(RESULTS_DIR / "vif_scores.csv", index=False)
    return corr_sub, vif_df


def run_experiment_5_ties_and_ectopics(rng: np.random.Generator) -> pd.DataFrame:
    """Experiment 5: 125 Hz quantization ties (CHF-like low HRV) & 1% ectopic sensitivity."""
    n_runs = 20
    rows = []
    for run_idx in range(n_runs):
        # 5A: Low-HRV reversible AR(2) (sd=15 ms) -> 125 Hz quantization creates high tie rate.
        rr_rev = gen_linear_ar2(900, sd_rr=15.0, rng=rng)
        rr_rev_q = quantize_rr(rr_rev, fs_ecg=125.0)
        o_cont = compute_otia(rr_rev)
        o_q = compute_otia(rr_rev_q)

        # 5B: Nonlinear asymmetric / coupled signal under clean vs 125 Hz quant vs 1% ectopics.
        rr_sig = 0.55 * gen_coupled_lhpac(900, mod_depth=0.65, rng=rng) + 0.45 * gen_asymmetric_autonomic(
            900, sd_rr=30.0, rng=rng
        )
        rr_sig_q = quantize_rr(rr_sig, fs_ecg=125.0)
        rr_sig_ect = inject_ectopics(rr_sig_q, rate=0.01, rng=rng)

        for cond_label, series in [("clean", rr_sig), ("quant_125Hz", rr_sig_q), ("quant_1pct_ect", rr_sig_ect)]:
            pfc = compute_pfc(series)
            pac = compute_lhpac(series, n_surrogates=100, rng=rng)
            otia = compute_otia(series)
            sbf = compute_sbf(series)
            ert = compute_ert(series)
            rows.append(
                {
                    "run": run_idx,
                    "regime": "G6_MixedSignal",
                    "condition": cond_label,
                    "pfc_rms": pfc["pfc_rms"],
                    "lhpac_mi": float(pac["lhpac_mi"]),
                    "lhpac_z_shift": float(pac["lhpac_z_shift"]),
                    "otia_jsd": otia["otia_jsd"],
                    "otia_naive_jsd": otia["otia_naive_jsd"],
                    "otia_tie_rate": otia["otia_tie_rate"],
                    "sbf_contrast": sbf["sbf_contrast"],
                    "ert_median": ert["ert_median"],
                }
            )

        rows.append(
            {
                "run": run_idx,
                "regime": "G6_LowHRV_Reversible",
                "condition": "clean",
                "pfc_rms": compute_pfc(rr_rev)["pfc_rms"],
                "lhpac_mi": float("nan"),
                "lhpac_z_shift": float("nan"),
                "otia_jsd": o_cont["otia_jsd"],
                "otia_naive_jsd": o_cont["otia_naive_jsd"],
                "otia_tie_rate": o_cont["otia_tie_rate"],
                "sbf_contrast": float("nan"),
                "ert_median": float("nan"),
            }
        )
        rows.append(
            {
                "run": run_idx,
                "regime": "G6_LowHRV_Reversible",
                "condition": "quant_125Hz",
                "pfc_rms": compute_pfc(rr_rev_q)["pfc_rms"],
                "lhpac_mi": float("nan"),
                "lhpac_z_shift": float("nan"),
                "otia_jsd": o_q["otia_jsd"],
                "otia_naive_jsd": o_q["otia_naive_jsd"],
                "otia_tie_rate": o_q["otia_tie_rate"],
                "sbf_contrast": float("nan"),
                "ert_median": float("nan"),
            }
        )

    df = pd.DataFrame(rows)
    df.to_csv(RESULTS_DIR / "quantization_tie_test.csv", index=False)
    return df


def make_figures(
    df_surr: pd.DataFrame,
    df_dose: pd.DataFrame,
    df_win: pd.DataFrame,
    corr_sub: pd.DataFrame,
    vif_df: pd.DataFrame,
    df_ties: pd.DataFrame,
) -> None:
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # Fig 1: PFC Naive vs Repaired across G1, G2, G3.
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
    gens = ["G1_WhiteNoise", "G2_LinearAR2", "G3_AsymAutonomic"]
    labels = ["G1\n(White Noise)", "G2\n(Linear AR2)", "G3\n(Asym. Auton.)"]
    sub = df_surr[df_surr["generator"].isin(gens)]

    naive_means = [sub[sub["generator"] == g]["pfc_naive_curl"].mean() for g in gens]
    naive_sds = [sub[sub["generator"] == g]["pfc_naive_curl"].std() for g in gens]
    axes[0].bar(labels, naive_means, yerr=naive_sds, capsize=4, color=["#64748b", "#94a3b8", "#f97316"])
    axes[0].axhline(-1.0, color="crimson", linestyle="--", linewidth=1.2, label="Analytical White-Noise Bias (-1)")
    axes[0].set_title("Naive Poincaré Flow Curl (Bias Collapse)")
    axes[0].set_ylabel("Mean Weighted Curl")
    axes[0].legend(fontsize=8)

    rep_means = [sub[sub["generator"] == g]["pfc_z_iaaft"].mean() for g in gens]
    rep_sds = [sub[sub["generator"] == g]["pfc_z_iaaft"].std() for g in gens]
    axes[1].bar(labels, rep_means, yerr=rep_sds, capsize=4, color=["#64748b", "#94a3b8", "#0d9488"])
    axes[1].axhline(1.645, color="crimson", linestyle="--", linewidth=1.2, label="IAAFT 95% Threshold (z = 1.645)")
    axes[1].set_title("Repaired PFC_rms (IAAFT Z-Score)")
    axes[1].set_ylabel("IAAFT Surrogate Z-Score")
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig1_pfc_naive_vs_repaired.png", dpi=200)
    plt.close(fig)

    # Fig 2: LH-PAC Dose Response & Harmonic Trap.
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
    dose_only = df_dose[~df_dose["is_spurious"]].groupby("mod_depth")
    depths = sorted(df_dose[~df_dose["is_spurious"]]["mod_depth"].unique())
    z_m = [dose_only.get_group(d)["lhpac_z_shift"].mean() for d in depths]
    z_sd = [dose_only.get_group(d)["lhpac_z_shift"].std() for d in depths]
    axes[0].errorbar(depths, z_m, yerr=z_sd, marker="o", capsize=4, color="#2563eb", linewidth=2)
    axes[0].axhline(1.645, color="crimson", linestyle="--", linewidth=1.2, label="p = 0.05 Null Cutoff")
    axes[0].set_title("LH-PAC Dose-Response (G4 Coupled LF->HF)")
    axes[0].set_xlabel("LF->HF Modulation Depth (m)")
    axes[0].set_ylabel("Circular-Shift Z-Score")
    axes[0].legend(fontsize=8)

    c_labels = ["G4 True PAC\n(m = 0.6)", "G5 Spurious\n(Sawtooth LF)"]
    g4_06 = df_dose[df_dose["condition"] == "G4_m=0.6"]
    g5 = df_dose[df_dose["condition"] == "G5_HarmonicSaw"]
    x_pos = np.arange(2)
    w = 0.35
    axes[1].bar(
        x_pos - w / 2,
        [g4_06["lhpac_mi"].mean(), g5["lhpac_mi"].mean()],
        width=w,
        label="Tort MI",
        color="#3b82f6",
    )
    axes[1].bar(
        x_pos + w / 2,
        [g4_06["lhpac_harmonic_ppl"].mean(), g5["lhpac_harmonic_ppl"].mean()],
        width=w,
        label="1:k Harmonic PPL (Aru Flag)",
        color="#ef4444",
    )
    axes[1].axhline(0.35, color="#991b1b", linestyle="--", linewidth=1.1, label="Harmonic Flag Threshold (0.35)")
    axes[1].set_xticks(x_pos, c_labels)
    axes[1].set_title("True Coupling vs. Non-Sinusoidal Harmonic Trap")
    axes[1].set_ylabel("Metric Value")
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig2_lhpac_dose_response_and_harmonics.png", dpi=200)
    plt.close(fig)

    # Fig 3: Window Stability (CV) & 125 Hz Tie False Positives.
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    for m_name, lbl, col in [
        ("pfc_rms", "PFC_rms", "#0d9488"),
        ("lhpac_mi", "LH-PAC MI", "#2563eb"),
        ("otia_jsd", "OTIA JSD", "#9333ea"),
        ("sbf_contrast", "SBF Contrast", "#ea580c"),
        ("ert_median", "ERT Median", "#65a30d"),
    ]:
        sub_w = df_win[df_win["metric"] == m_name].sort_values("n_beats")
        axes[0].plot(sub_w["n_beats"], sub_w["cv"], marker="o", label=lbl, color=col, linewidth=1.8)
    axes[0].set_title("Window-Length Relative Variability (CV)")
    axes[0].set_xlabel("Window Length (beats)")
    axes[0].set_ylabel("Coefficient of Variation (|SD / Mean|)")
    axes[0].set_xticks([120, 300, 900, 1800])
    axes[0].legend(fontsize=8)

    rev_sub = df_ties[df_ties["regime"] == "G6_LowHRV_Reversible"]
    conds = ["clean", "quant_125Hz"]
    x2 = np.arange(2)
    naive_j = [rev_sub[rev_sub["condition"] == c]["otia_naive_jsd"].mean() for c in conds]
    naive_js = [rev_sub[rev_sub["condition"] == c]["otia_naive_jsd"].std() for c in conds]
    tie_j = [rev_sub[rev_sub["condition"] == c]["otia_jsd"].mean() for c in conds]
    tie_js = [rev_sub[rev_sub["condition"] == c]["otia_jsd"].std() for c in conds]
    axes[1].bar(x2 - 0.18, naive_j, yerr=naive_js, width=0.35, capsize=4, label="Naive Bandt-Pompe (Tie-Breaking)", color="#ef4444")
    axes[1].bar(x2 + 0.18, tie_j, yerr=tie_js, width=0.35, capsize=4, label="Tie-Aware OTIA (13-State)", color="#0d9488")
    axes[1].set_xticks(x2, ["Continuous RR\n(Low-HRV AR2)", "125 Hz Quantized\n(8 ms ties)"])
    axes[1].set_title("Quantization-Tie False Positive Bias (Reversible AR2)")
    axes[1].set_ylabel("Transition Irreversibility JSD (bits)")
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig3_window_stability_and_ties.png", dpi=200)
    plt.close(fig)

    # Fig 4: Spearman Correlation Heatmap + VIF bar chart.
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.8), gridspec_kw={"width_ratios": [2.4, 1.0]})
    show_bases = ["sdnn", "rmssd", "lf_hf_ratio", "ccm", "porta_pi", "guzik_gi", "yan_ai", "sampen", "pe_d3", "dfa_alpha1", "dc"]
    mat = corr_sub[show_bases].to_numpy(dtype=np.float64)
    im = axes[0].imshow(mat, cmap="coolwarm", vmin=-1.0, vmax=1.0, aspect="auto")
    axes[0].set_yticks(np.arange(len(corr_sub.index)), corr_sub.index)
    axes[0].set_xticks(np.arange(len(show_bases)), show_bases, rotation=35, ha="right")
    axes[0].set_title("Spearman Correlation: Candidates vs. 11 Key Baselines (M=120)")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            axes[0].text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=7.5, color="black")
    fig.colorbar(im, ax=axes[0], fraction=0.035, pad=0.02)

    axes[1].barh(vif_df["candidate"], vif_df["vif"], color="#0284c7")
    axes[1].axvline(5.0, color="crimson", linestyle="--", linewidth=1.2, label="VIF = 5 Cutoff")
    axes[1].set_title("Multicollinearity vs. Baselines (VIF)")
    axes[1].set_xlabel("Variance Inflation Factor (VIF)")
    axes[1].invert_yaxis()
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig4_correlation_heatmap.png", dpi=200)
    plt.close(fig)


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(42)

    print("Running Exp 1: IAAFT Surrogate Nonlinearity...")
    df_surr = run_experiment_1_surrogates(rng)
    print("Running Exp 2: LH-PAC Dose Response & Harmonics...")
    df_dose = run_experiment_2_lhpac_dose(rng)
    print("Running Exp 3: Window-Length Stability...")
    df_win = run_experiment_3_windows(rng)
    print("Running Exp 4: Orthogonality & VIF (M=120)...")
    corr_sub, vif_df = run_experiment_4_orthogonality(rng)
    print("Running Exp 5: 125 Hz Quantization Ties & 1% Ectopics...")
    df_ties = run_experiment_5_ties_and_ectopics(rng)
    print("Rendering 4 PNG figures...")
    make_figures(df_surr, df_dose, df_win, corr_sub, vif_df, df_ties)

    elapsed = time.perf_counter() - t0
    print(f"DONE in {elapsed:.1f}s")

    print("\n=== SUMMARY: EXP 1 (SURROGATES) ===")
    print(
        df_surr.groupby("generator")[
            [
                "pfc_rms", "pfc_z_iaaft", "pfc_reject",
                "pfc_naive_curl",
                "lhpac_z_shift", "lhpac_reject_shift", "lhpac_reject_iaaft", "lhpac_harmonic_flag",
                "otia_jsd", "otia_z_iaaft", "otia_reject",
                "sbf_contrast", "sbf_reject",
                "ert_median", "ert_reject",
            ]
        ].mean().round(3).to_string()
    )
    print("\n=== SUMMARY: EXP 2 (LHPAC DOSE) ===")
    print(
        df_dose.groupby("condition")[
            ["lhpac_mi", "lhpac_z_shift", "lhpac_harmonic_ppl", "lhpac_harmonic_flag"]
        ].mean().round(3).to_string()
    )
    print("\n=== SUMMARY: EXP 3 (WINDOWS) ===")
    print(df_win.round(3).to_string(index=False))
    print("\n=== SUMMARY: EXP 4 (VIF) ===")
    print(vif_df.round(3).to_string(index=False))
    print("\n=== SUMMARY: EXP 5 (TIES & ECTOPICS) ===")
    print(
        df_ties.groupby(["regime", "condition"])[
            ["pfc_rms", "lhpac_mi", "otia_jsd", "otia_naive_jsd", "otia_tie_rate", "sbf_contrast", "ert_median"]
        ].mean().round(4).to_string()
    )


if __name__ == "__main__":
    main()
