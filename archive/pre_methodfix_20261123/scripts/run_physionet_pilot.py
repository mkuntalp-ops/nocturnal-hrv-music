"""Full 123-subject PhysioNet real-ECG pilot validation for hrv_dynamics."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import time
import urllib.error
import urllib.request

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score, roc_curve

from hrv_dynamics.cohorts import process_wfdb_cohort
from hrv_dynamics.lhpac import lhpac_with_iaaft
from hrv_dynamics.otia import compute_otia
from hrv_dynamics.pfc import pfc_with_iaaft
from hrv_dynamics.preprocessing import extract_clean_windows, load_wfdb_rr
from hrv_dynamics.stats import (
    bh_fdr,
    cliffs_delta,
    compute_icc_1_1,
    evaluate_nested_cv,
)

ROOT = Path("/Volumes/KIOXIA/Projects/new-hrv-indices")
DATA_DIR = ROOT / "data" / "physionet"
RESULTS_DIR = ROOT / "results"
FIGURES_DIR = ROOT / "figures"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

DATASETS = {
    "nsr2db": "https://physionet.org/files/nsr2db/1.0.0",
    "chf2db": "https://physionet.org/files/chf2db/1.0.0",
    "fantasia": "https://physionet.org/files/fantasia/1.0.0",
}


def _download_file(url: str, dest: Path, retries: int = 3) -> bool:
    if dest.exists() and dest.stat().st_size > 0:
        return True
    dest.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "hrv-dynamics-pilot/0.1"})
            with urllib.request.urlopen(req, timeout=25) as resp:
                data = resp.read()
            if data:
                dest.write_bytes(data)
                return True
        except (urllib.error.URLError, TimeoutError):
            if attempt == retries - 1:
                return False
            time.sleep(1.0 + attempt)
    return False


def download_physionet_annotations() -> list[dict[str, str]]:
    """Download RECORDS, .hea, and .ecg files (no .dat waveforms) idempotently."""
    manifest: list[dict[str, str]] = []
    tasks: list[tuple[str, Path]] = []
    records_by_db: dict[str, list[str]] = {}

    for db_name, base_url in DATASETS.items():
        db_dir = DATA_DIR / db_name
        rec_file = db_dir / "RECORDS"
        ok = _download_file(f"{base_url}/RECORDS", rec_file)
        if not ok:
            raise RuntimeError(f"Failed to download RECORDS for {db_name}")
        recs = [line.strip() for line in rec_file.read_text(encoding="utf-8").splitlines() if line.strip()]
        records_by_db[db_name] = recs
        for rec in recs:
            tasks.append((f"{base_url}/{rec}.hea", db_dir / f"{rec}.hea"))
            tasks.append((f"{base_url}/{rec}.ecg", db_dir / f"{rec}.ecg"))

    failures: list[str] = []
    with ThreadPoolExecutor(max_workers=8) as pool:
        fut_map = {pool.submit(_download_file, url, dst): (url, dst) for url, dst in tasks}
        for fut in as_completed(fut_map):
            url, dst = fut_map[fut]
            if not fut.result():
                failures.append(url)
    if failures:
        raise RuntimeError(f"Failed downloading {len(failures)} files, e.g.: {failures[:5]}")

    for db_name, recs in records_by_db.items():
        db_dir = DATA_DIR / db_name
        for rec in recs:
            if db_name == "nsr2db":
                group = "NSR"
            elif db_name == "chf2db":
                group = "CHF"
            else:
                group = "Young" if "y" in rec.lower() else "Elderly"
            manifest.append(
                {
                    "subject_id": rec,
                    "dataset": db_name,
                    "group": group,
                    "record_prefix": str(db_dir / rec),
                    "annotator": "ecg",
                }
            )
    return manifest


def compute_reliability_icc(df_win: pd.DataFrame) -> pd.DataFrame:
    cols = [
        "lhpac_mi", "lhpac_z_shift", "pfc_rms", "pfc_net", "sbf_contrast",
        "otia_jsd", "ert_median", "sdnn", "rmssd", "lf_hf_ratio",
        "ccm", "guzik_gi", "porta_pi", "sampen", "dfa_alpha1", "dc",
    ]
    rows = []
    for c in cols:
        res_all = compute_icc_1_1(df_win, "subject_id", c)
        res_holter = compute_icc_1_1(df_win[df_win["dataset"].isin(["nsr2db", "chf2db"])], "subject_id", c)
        rows.append(
            {
                "metric": c,
                "icc_all_subjects": res_all["icc_1_1"],
                "n_subjects_all": int(res_all["n_subjects"]),
                "mean_windows_all": res_all["mean_k"],
                "icc_24h_holter": res_holter["icc_1_1"],
            }
        )
    df_icc = pd.DataFrame(rows)
    df_icc.to_csv(RESULTS_DIR / "physionet_reliability_icc.csv", index=False)
    return df_icc


def compute_real_orthogonality(df_subj: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    candidates = ["pfc_rms", "lhpac_mi", "lhpac_z_shift", "sbf_contrast", "otia_jsd", "ert_median"]
    baselines = [
        "mean_rr", "sdnn", "rmssd", "pnn50", "lf_power", "hf_power", "lf_hf_ratio",
        "sd1", "sd2", "sd1_sd2", "ccm", "ccm_signed", "porta_pi", "guzik_gi", "yan_ai",
        "sampen", "pe_d3", "dfa_alpha1", "dc",
    ]
    corr_sub = df_subj[candidates + baselines].corr(method="spearman").loc[candidates, baselines]
    corr_sub.to_csv(RESULTS_DIR / "physionet_correlation_matrix.csv")

    vif_preds = [
        "sdnn", "rmssd", "lf_hf_ratio", "ccm", "porta_pi", "guzik_gi",
        "yan_ai", "sampen", "pe_d3", "dfa_alpha1", "dc",
    ]
    vif_rows = []
    for cand in candidates:
        sub = df_subj[[cand] + vif_preds].dropna()
        X = sub[vif_preds].to_numpy(dtype=np.float64)
        X = (X - np.mean(X, axis=0)) / np.where(np.std(X, axis=0) > 1e-12, np.std(X, axis=0), 1.0)
        Xd = np.column_stack([np.ones(X.shape[0]), X])
        y = sub[cand].to_numpy(dtype=np.float64)
        beta, *_ = np.linalg.lstsq(Xd, y, rcond=None)
        ss_res = float(np.sum((y - Xd @ beta) ** 2))
        ss_tot = float(np.sum((y - np.mean(y)) ** 2))
        r2 = max(0.0, 1.0 - ss_res / ss_tot) if ss_tot > 1e-12 else 0.0
        vif = 1.0 / max(1e-6, 1.0 - r2)
        vif_rows.append(
            {
                "candidate": cand,
                "r2_on_baselines": r2,
                "vif": vif,
                "max_abs_spearman": float(corr_sub.loc[cand].abs().max()),
                "closest_baseline": str(corr_sub.loc[cand].abs().idxmax()),
            }
        )
    df_vif = pd.DataFrame(vif_rows)
    df_vif.to_csv(RESULTS_DIR / "physionet_vif.csv", index=False)
    return corr_sub, df_vif


def compute_group_comparisons(df_subj: pd.DataFrame) -> pd.DataFrame:
    metrics = [
        "lhpac_mi", "lhpac_mvl", "lhpac_z_shift", "pfc_rms", "pfc_net", "pfc_naive_curl",
        "sbf_contrast", "sf_lf", "sf_hf", "otia_jsd", "otia_naive_jsd", "otia_tie_rate",
        "ert_median", "sdnn", "rmssd", "lf_hf_ratio", "ccm", "guzik_gi", "porta_pi",
        "yan_ai", "sampen", "dfa_alpha1", "dc",
    ]
    tasks = [
        ("NSR_vs_CHF", "NSR", "CHF"),
        ("Young_vs_Elderly", "Young", "Elderly"),
    ]
    all_rows = []
    for task_name, g0, g1 in tasks:
        d0 = df_subj[df_subj["group"] == g0]
        d1 = df_subj[df_subj["group"] == g1]
        task_rows = []
        for m in metrics:
            x0 = d0[m].dropna().to_numpy(dtype=np.float64)
            x1 = d1[m].dropna().to_numpy(dtype=np.float64)
            if x0.size < 3 or x1.size < 3:
                continue
            u_stat, p_val = stats.mannwhitneyu(x1, x0, alternative="two-sided")
            cd = cliffs_delta(x1, x0)
            y_bin = np.concatenate([np.zeros(x0.size, dtype=int), np.ones(x1.size, dtype=int)])
            vals = np.concatenate([x0, x1])
            raw_auc = float(roc_auc_score(y_bin, vals))
            dir_auc = max(raw_auc, 1.0 - raw_auc)
            task_rows.append(
                {
                    "task": task_name,
                    "metric": m,
                    "group_ref": g0,
                    "n_ref": int(x0.size),
                    "med_ref": float(np.median(x0)),
                    "iqr_ref": float(np.percentile(x0, 75) - np.percentile(x0, 25)),
                    "group_case": g1,
                    "n_case": int(x1.size),
                    "med_case": float(np.median(x1)),
                    "iqr_case": float(np.percentile(x1, 75) - np.percentile(x1, 25)),
                    "cliffs_delta": cd,
                    "univar_auc": dir_auc,
                    "p_value": float(p_val),
                }
            )
        tdf = pd.DataFrame(task_rows)
        tdf["fdr_q"] = bh_fdr(tdf["p_value"].to_numpy())
        all_rows.append(tdf)

    df_comp = pd.concat(all_rows, ignore_index=True)
    df_comp.to_csv(RESULTS_DIR / "physionet_group_comparison.csv", index=False)
    return df_comp


def run_incremental_auc_eval(df_subj: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, dict[str, np.ndarray]], dict[str, np.ndarray]]:
    f_linear = ["mean_rr", "sdnn", "rmssd", "lf_hf_ratio"]
    f_nonlin_base = ["ccm", "porta_pi", "guzik_gi", "sampen", "dfa_alpha1", "dc"]
    f_prop3 = ["lhpac_mi", "pfc_rms", "sbf_contrast"]

    feature_sets = {
        "M0_Linear": f_linear,
        "M1_LinPlusNonlinBase": f_linear + f_nonlin_base,
        "M2_LinPlusProposed3": f_linear + f_prop3,
        "M3_FullCombined": f_linear + f_nonlin_base + f_prop3,
        "M2_with_OTIA": f_linear + ["lhpac_mi", "pfc_rms", "otia_jsd"],
    }
    compare_pairs = [
        ("M2_LinPlusProposed3", "M0_Linear"),
        ("M3_FullCombined", "M1_LinPlusNonlinBase"),
        ("M2_with_OTIA", "M0_Linear"),
    ]

    out_tables = []
    oof_store: dict[str, dict[str, np.ndarray]] = {}
    y_store: dict[str, np.ndarray] = {}

    # Task 1: NSR vs CHF
    sub_chf = df_subj[df_subj["group"].isin(["NSR", "CHF"])].copy().reset_index(drop=True)
    sub_chf["target"] = (sub_chf["group"] == "CHF").astype(int)
    res_chf, oof_chf = evaluate_nested_cv(sub_chf, feature_sets, "target", compare_pairs, n_splits=5, n_boot=1000, seed=42)
    res_chf.insert(0, "task", "NSR_vs_CHF")
    out_tables.append(res_chf)
    oof_store["NSR_vs_CHF"] = oof_chf
    y_store["NSR_vs_CHF"] = sub_chf["target"].to_numpy()

    # Age-adjusted Task 1 where age is non-NaN
    sub_chf_age = sub_chf.dropna(subset=["age"]).copy().reset_index(drop=True)
    if sub_chf_age["target"].sum() >= 5 and (1 - sub_chf_age["target"]).sum() >= 5:
        age_sets = {
            "M4_AgePlusLinear": ["age"] + f_linear,
            "M5_AgePlusLinProp3": ["age"] + f_linear + f_prop3,
            "M6_AgePlusNonlinBase": ["age"] + f_linear + f_nonlin_base,
            "M7_AgePlusFull": ["age"] + f_linear + f_nonlin_base + f_prop3,
        }
        age_pairs = [
            ("M5_AgePlusLinProp3", "M4_AgePlusLinear"),
            ("M7_AgePlusFull", "M6_AgePlusNonlinBase"),
        ]
        res_age, _ = evaluate_nested_cv(sub_chf_age, age_sets, "target", age_pairs, n_splits=5, n_boot=1000, seed=42)
        res_age.insert(0, "task", "NSR_vs_CHF_AgeAdj")
        out_tables.append(res_age)

    # Task 2: Young vs Elderly (Fantasia)
    sub_age = df_subj[df_subj["group"].isin(["Young", "Elderly"])].copy().reset_index(drop=True)
    sub_age["target"] = (sub_age["group"] == "Elderly").astype(int)
    res_yve, oof_yve = evaluate_nested_cv(sub_age, feature_sets, "target", compare_pairs, n_splits=5, n_boot=1000, seed=42)
    res_yve.insert(0, "task", "Young_vs_Elderly")
    out_tables.append(res_yve)
    oof_store["Young_vs_Elderly"] = oof_yve
    y_store["Young_vs_Elderly"] = sub_age["target"].to_numpy()

    df_auc = pd.concat(out_tables, ignore_index=True)
    df_auc.to_csv(RESULTS_DIR / "physionet_incremental_auc.csv", index=False)
    return df_auc, oof_store, y_store


def run_real_iaaft_audit(manifest: list[dict[str, str]], df_win: pd.DataFrame) -> pd.DataFrame:
    """Run 40-surrogate IAAFT audit + tie-bias check on 40 real subjects (lowest-artifact window)."""
    # Select 15 NSR, 15 CHF, 10 Fantasia (5 Young + 5 Elderly) that passed QC.
    passed_sids = set(df_win["subject_id"].unique())
    man_map = {m["subject_id"]: m for m in manifest if m["subject_id"] in passed_sids}

    picks: list[str] = []
    for grp, target_n in [("NSR", 15), ("CHF", 15), ("Young", 5), ("Elderly", 5)]:
        cand = sorted([sid for sid, m in man_map.items() if m["group"] == grp])[:target_n]
        picks.extend(cand)

    rows = []
    rng = np.random.default_rng(42)
    for sid in picks:
        m = man_map[sid]
        loaded = load_wfdb_rr(m["record_prefix"], annotator=m["annotator"])
        wins = extract_clean_windows(loaded["rr_ms"], is_nn=loaded["is_nn"], window_sec=900.0, max_artifact_frac=0.05, min_beats=550, max_windows=12)
        if not wins:
            continue
        best_w = min(wins, key=lambda w: w["artifact_frac"])
        rr = best_w["rr_ms"]
        pfc_res = pfc_with_iaaft(rr, n_surrogates=40, rng=rng)
        pac_res = lhpac_with_iaaft(rr, n_iaaft=40, rng=rng)
        otia_res = compute_otia(rr)
        rows.append(
            {
                "subject_id": sid,
                "dataset": m["dataset"],
                "group": m["group"],
                "fs_hz": loaded["fs"],
                "n_beats": best_w["n_beats"],
                "artifact_frac": best_w["artifact_frac"],
                "pfc_rms": pfc_res["pfc_rms"],
                "pfc_z_iaaft": pfc_res["pfc_z_iaaft"],
                "pfc_reject_iaaft": float(pfc_res["pfc_p_iaaft"] < 0.05),
                "lhpac_mi": float(pac_res["lhpac_mi"]),
                "lhpac_z_shift": float(pac_res["lhpac_z_shift"]),
                "lhpac_z_iaaft": float(pac_res["lhpac_z_iaaft"]),
                "lhpac_reject_iaaft": float(float(pac_res["lhpac_p_iaaft"]) < 0.05),
                "lhpac_harmonic_flag": float(bool(pac_res["lhpac_harmonic_flag"])),
                "otia_tie_rate": otia_res["otia_tie_rate"],
                "otia_jsd": otia_res["otia_jsd"],
                "otia_naive_jsd": otia_res["otia_naive_jsd"],
            }
        )

    df_iaaft = pd.DataFrame(rows)
    df_iaaft.to_csv(RESULTS_DIR / "physionet_real_iaaft.csv", index=False)
    return df_iaaft


def make_pilot_figures(
    df_subj: pd.DataFrame,
    df_comp: pd.DataFrame,
    corr_sub: pd.DataFrame,
    df_vif: pd.DataFrame,
    df_auc: pd.DataFrame,
    oof_store: dict[str, dict[str, np.ndarray]],
    y_store: dict[str, np.ndarray],
    df_iaaft: pd.DataFrame,
) -> None:
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # Fig 5: Group distributions (4 metrics x 2 tasks: top NSR vs CHF, bottom Young vs Elderly).
    fig, axes = plt.subplots(2, 4, figsize=(15, 7.6))
    show_metrics = [
        ("lhpac_mi", "LH-PAC MI"),
        ("pfc_rms", "PFC_rms"),
        ("sbf_contrast", "SBF Contrast"),
        ("otia_jsd", "OTIA JSD (bits)"),
    ]
    for row_idx, (task_name, g0, g1, cols_pair) in enumerate(
        [
            ("NSR_vs_CHF", "NSR", "CHF", ("#0d9488", "#dc2626")),
            ("Young_vs_Elderly", "Young", "Elderly", ("#2563eb", "#d97706")),
        ]
    ):
        for col_idx, (mcol, mtitle) in enumerate(show_metrics):
            ax = axes[row_idx, col_idx]
            x0 = df_subj[df_subj["group"] == g0][mcol].dropna().to_numpy()
            x1 = df_subj[df_subj["group"] == g1][mcol].dropna().to_numpy()
            bp = ax.boxplot([x0, x1], tick_labels=[f"{g0}\n(n={x0.size})", f"{g1}\n(n={x1.size})"], patch_artist=True, showfliers=False)
            for patch, c in zip(bp["boxes"], cols_pair):
                patch.set_facecolor(c)
                patch.set_alpha(0.45)
            rng_j = np.random.default_rng(10 + row_idx * 4 + col_idx)
            ax.scatter(1 + rng_j.normal(0, 0.06, size=x0.size), x0, s=16, alpha=0.65, color=cols_pair[0])
            ax.scatter(2 + rng_j.normal(0, 0.06, size=x1.size), x1, s=16, alpha=0.65, color=cols_pair[1])
            row_stat = df_comp[(df_comp["task"] == task_name) & (df_comp["metric"] == mcol)].iloc[0]
            ax.set_title(f"{mtitle}\nAUC={row_stat['univar_auc']:.2f}, q={row_stat['fdr_q']:.3g}", fontsize=9.5)
    axes[0, 0].set_ylabel("NSR (128 Hz) vs. CHF (128 Hz)")
    axes[1, 0].set_ylabel("Young (250 Hz) vs. Elderly (250 Hz)")
    fig.suptitle("PhysioNet Real-ECG Pilot: Subject-Level Distributions (15-min Median)", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig5_physionet_group_distributions.png", dpi=200)
    plt.close(fig)

    # Fig 6: Real-data Spearman Correlation Heatmap + VIF
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 4.9), gridspec_kw={"width_ratios": [2.4, 1.0]})
    show_bases = ["sdnn", "rmssd", "lf_hf_ratio", "ccm", "porta_pi", "guzik_gi", "yan_ai", "sampen", "pe_d3", "dfa_alpha1", "dc"]
    mat = corr_sub[show_bases].to_numpy(dtype=np.float64)
    im = axes[0].imshow(mat, cmap="coolwarm", vmin=-1.0, vmax=1.0, aspect="auto")
    axes[0].set_yticks(np.arange(len(corr_sub.index)), corr_sub.index)
    axes[0].set_xticks(np.arange(len(show_bases)), show_bases, rotation=35, ha="right")
    axes[0].set_title(f"Real PhysioNet Subjects Spearman Correlation (N={len(df_subj)})")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            axes[0].text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=7.5, color="black")
    fig.colorbar(im, ax=axes[0], fraction=0.035, pad=0.02)

    axes[1].barh(df_vif["candidate"], df_vif["vif"], color="#0284c7")
    axes[1].axvline(5.0, color="crimson", linestyle="--", linewidth=1.2, label="VIF = 5 Cutoff")
    axes[1].set_title("Real-Data Multicollinearity (VIF)")
    axes[1].set_xlabel("Variance Inflation Factor (VIF)")
    axes[1].invert_yaxis()
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig6_physionet_correlation_and_vif.png", dpi=200)
    plt.close(fig)

    # Fig 7: Subject-level Out-of-Fold ROC Curves (NSR vs CHF & Young vs Elderly)
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 5.0))
    model_styles = [
        ("M0_Linear", "M0: Linear HRV", "#64748b", "--"),
        ("M1_LinPlusNonlinBase", "M1: Linear + Nonlin. Baselines", "#f59e0b", "-."),
        ("M2_LinPlusProposed3", "M2: Linear + Proposed 3", "#0d9488", "-"),
        ("M3_FullCombined", "M3: Combined (M1 + Proposed 3)", "#2563eb", "-"),
    ]
    for ax, task_name, title_str in [
        (axes[0], "NSR_vs_CHF", "NSR vs. CHF (5-Fold Nested CV)"),
        (axes[1], "Young_vs_Elderly", "Young vs. Elderly (5-Fold Nested CV)"),
    ]:
        y_true = y_store[task_name]
        for mkey, mlbl, col, ls in model_styles:
            probs = oof_store[task_name][mkey]
            fpr, tpr, _ = roc_curve(y_true, probs)
            row_a = df_auc[(df_auc["task"] == task_name) & (df_auc["model"] == mkey)].iloc[0]
            lbl_full = f"{mlbl} (AUC={row_a['auc']:.3f})"
            ax.plot(fpr, tpr, label=lbl_full, color=col, linestyle=ls, linewidth=2.0)
        ax.plot([0, 1], [0, 1], color="#cbd5e1", linestyle=":", linewidth=1.0)
        ax.set_title(title_str)
        ax.set_xlabel("False Positive Rate")
        ax.set_ylabel("True Positive Rate")
        ax.legend(loc="lower right", fontsize=8.2)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig7_physionet_roc_incremental.png", dpi=200)
    plt.close(fig)

    # Fig 8: Real-ECG IAAFT Rejection & 128 Hz vs 250 Hz Quantization-Tie Bias
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6))
    groups = ["NSR", "CHF", "Young", "Elderly"]
    pfc_rej = [df_iaaft[df_iaaft["group"] == g]["pfc_reject_iaaft"].mean() * 100.0 for g in groups]
    pac_rej = [df_iaaft[df_iaaft["group"] == g]["lhpac_reject_iaaft"].mean() * 100.0 for g in groups]
    harm_pct = [df_iaaft[df_iaaft["group"] == g]["lhpac_harmonic_flag"].mean() * 100.0 for g in groups]
    xp = np.arange(len(groups))
    w = 0.26
    axes[0].bar(xp - w, pfc_rej, width=w, label="PFC_rms IAAFT Reject %", color="#0d9488")
    axes[0].bar(xp, pac_rej, width=w, label="LH-PAC IAAFT Reject %", color="#2563eb")
    axes[0].bar(xp + w, harm_pct, width=w, label="Harmonic Flag %", color="#ef4444")
    axes[0].set_xticks(xp, groups)
    axes[0].set_ylim(0, 112)
    axes[0].set_ylabel("Subjects (%)")
    axes[0].set_title(f"Real-ECG IAAFT Nonlinearity & Harmonic Audit (n={len(df_iaaft)})")
    axes[0].legend(fontsize=8)

    fs_labels = ["128 Hz\n(NSR + CHF)", "250 Hz\n(Fantasia)"]
    sub_128 = df_iaaft[df_iaaft["fs_hz"] < 200]
    sub_250 = df_iaaft[df_iaaft["fs_hz"] >= 200]
    naive_m = [sub_128["otia_naive_jsd"].mean(), sub_250["otia_naive_jsd"].mean()]
    naive_s = [sub_128["otia_naive_jsd"].std(), sub_250["otia_naive_jsd"].std()]
    tie_m = [sub_128["otia_jsd"].mean(), sub_250["otia_jsd"].mean()]
    tie_s = [sub_128["otia_jsd"].std(), sub_250["otia_jsd"].std()]
    x2 = np.arange(2)
    axes[1].bar(x2 - 0.18, naive_m, yerr=naive_s, width=0.35, capsize=4, label="Naive Bandt-Pompe", color="#ef4444")
    axes[1].bar(x2 + 0.18, tie_m, yerr=tie_s, width=0.35, capsize=4, label="Tie-Aware OTIA (13-State)", color="#0d9488")
    axes[1].set_xticks(x2, fs_labels)
    axes[1].set_ylabel("Transition JSD (bits)")
    axes[1].set_title(
        f"Real ECG Tie Inflation: 128 Hz Tie Rate={sub_128['otia_tie_rate'].mean()*100:.1f}% vs. 250 Hz={sub_250['otia_tie_rate'].mean()*100:.1f}%"
    )
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig8_physionet_real_iaaft_and_ties.png", dpi=200)
    plt.close(fig)


def main() -> None:
    t0 = time.perf_counter()
    print("1/6 Downloading open PhysioNet .hea/.ecg annotations...")
    manifest = download_physionet_annotations()
    print(f"Prepared manifest with {len(manifest)} subjects.")

    print("2/6 Extracting clean 15-min windows and computing features...")
    df_win, df_subj, df_qc = process_wfdb_cohort(
        manifest, window_sec=900.0, max_artifact_frac=0.05, min_beats=550, max_windows=12
    )
    df_qc.to_csv(RESULTS_DIR / "physionet_qc_summary.csv", index=False)
    df_win.to_csv(RESULTS_DIR / "physionet_window_features.csv", index=False)
    df_subj.to_csv(RESULTS_DIR / "physionet_subject_features.csv", index=False)

    print("\n=== QC SUMMARY BY DATASET / GROUP ===")
    print(
        df_qc.groupby(["dataset", "group"])
        .agg(
            total_subjects=("subject_id", "count"),
            passed_qc=("passed_qc", "sum"),
            mean_clean_wins=("n_clean_windows", "mean"),
            mean_age=("age", "mean"),
        )
        .round(2)
        .to_string()
    )

    chf_pass_rate = float(df_qc[df_qc["dataset"] == "chf2db"]["passed_qc"].mean())
    if chf_pass_rate < 0.50:
        raise RuntimeError(f"REPLAN TRIGGERED: chf2db QC pass rate {chf_pass_rate:.2f} < 0.50")

    print("\n3/6 Computing ICC(1,1), real-data correlation/VIF, and group comparisons...")
    df_icc = compute_reliability_icc(df_win)
    corr_sub, df_vif = compute_real_orthogonality(df_subj)
    df_comp = compute_group_comparisons(df_subj)

    print("4/6 Running subject-level 5-fold nested CV + DeLong + NRI...")
    df_auc, oof_store, y_store = run_incremental_auc_eval(df_subj)

    print("5/6 Running real-ECG IAAFT & quantization-tie audit (40 subjects)...")
    df_iaaft = run_real_iaaft_audit(manifest, df_win)

    print("6/6 Rendering 4 real-data PNG figures...")
    make_pilot_figures(df_subj, df_comp, corr_sub, df_vif, df_auc, oof_store, y_store, df_iaaft)

    print(f"\nDONE in {time.perf_counter() - t0:.1f}s")
    print("\n=== ICC(1,1) ===")
    print(df_icc.round(3).to_string(index=False))
    print("\n=== REAL-DATA VIF ===")
    print(df_vif.round(3).to_string(index=False))
    print("\n=== GROUP COMPARISONS (CANDIDATES + KEY BASELINES) ===")
    show_m = ["lhpac_mi", "lhpac_z_shift", "pfc_rms", "pfc_naive_curl", "sbf_contrast", "otia_jsd", "ert_median", "sdnn", "rmssd", "lf_hf_ratio", "ccm", "guzik_gi", "porta_pi", "sampen", "dfa_alpha1", "dc"]
    print(df_comp[df_comp["metric"].isin(show_m)].round(4).to_string(index=False))
    print("\n=== INCREMENTAL NESTED CV (DELONG + NRI) ===")
    print(df_auc.round(4).to_string(index=False))
    print("\n=== REAL-ECG IAAFT & TIE AUDIT ===")
    print(
        df_iaaft.groupby("group")[
            ["pfc_z_iaaft", "pfc_reject_iaaft", "lhpac_z_iaaft", "lhpac_reject_iaaft", "lhpac_harmonic_flag", "otia_tie_rate", "otia_jsd", "otia_naive_jsd"]
        ]
        .mean()
        .round(4)
        .to_string()
    )


if __name__ == "__main__":
    main()
