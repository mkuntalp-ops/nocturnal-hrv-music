"""Reusable manifest-driven cohort processors for WFDB (MIMIC-III), EDF+XML (SHHS), and RR-CSV."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import wfdb

from .baselines import compute_all_metrics
from .preprocessing import (
    detect_rpeaks_from_ecg,
    extract_clean_windows,
    filter_windows_by_sleep_stage,
    load_wfdb_rr,
    parse_nsrr_xml_stages,
    parse_wfdb_header_meta,
    read_edf_channel,
    select_quiescent_windows,
)
from .stats import evaluate_nested_cv, harrell_c_index, paired_bootstrap_c_index

_WFDB_ECG_CANDIDATES = ("II", "MLII", "ECG", "ECG1", "V", "V5", "III", "I", "AVR")


def _select_wfdb_ecg_channel(sig_names: list[str] | None, preferred: str | None = None) -> int:
    """Pick the best ECG lead index from WFDB signal names."""
    if not sig_names:
        return 0
    if preferred and preferred.strip():
        needle = preferred.strip().lower()
        for i, name in enumerate(sig_names):
            if name.strip().lower() == needle:
                return i
        for i, name in enumerate(sig_names):
            if needle in name.strip().lower():
                return i
    for cand in _WFDB_ECG_CANDIDATES:
        cl = cand.lower()
        for i, name in enumerate(sig_names):
            if name.strip().lower() == cl:
                return i
    for cand in _WFDB_ECG_CANDIDATES:
        cl = cand.lower()
        for i, name in enumerate(sig_names):
            if cl in name.strip().lower():
                return i
    return 0


def process_wfdb_cohort(
    manifest: list[dict[str, Any]],
    window_sec: float = 900.0,
    max_artifact_frac: float = 0.05,
    min_beats: int = 550,
    max_windows: int = 12,
    n_pac_surrogates: int = 100,
    window_selection: str = "all",
    quiescent_top_k: int = 3,
    use_parabolic: bool = True,
    max_duration_sec: float | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Process a cohort of local WFDB records into window, subject, and QC tables.

    Each entry in ``manifest`` must provide ``subject_id``, ``record_prefix``,
    ``dataset``, and ``group``. When ``annotator`` is omitted or empty/None,
    R-peaks are detected directly from the raw WFDB ECG waveform (with optional
    parabolic sub-sample refinement, ideal for 125 Hz ``mimic3wdb/matched``).
    """
    _ = n_pac_surrogates  # Preserved in signature for backward compatibility.
    win_rows: list[dict[str, Any]] = []
    qc_rows: list[dict[str, Any]] = []
    extra_meta_rows: list[dict[str, Any]] = []
    reserved_keys = {"subject_id", "record_prefix", "dataset", "group", "annotator", "ecg_channel", "age", "sex"}

    for idx, entry in enumerate(manifest):
        sid = str(entry["subject_id"])
        rec_prefix = Path(entry["record_prefix"])
        ann_val = entry.get("annotator", "ecg")
        ann_ext = None if ann_val is None or (isinstance(ann_val, float) and np.isnan(ann_val)) or not str(ann_val).strip() else str(ann_val).strip()

        if ann_ext is not None:
            loaded = load_wfdb_rr(rec_prefix, annotator=ann_ext)
            rr_ms = loaded["rr_ms"]
            is_nn = loaded["is_nn"]
            fs_hz = loaded["fs"]
            meta = loaded["meta"]
            if max_duration_sec is not None and rr_ms.size > 0:
                cum_s = np.cumsum(np.clip(rr_ms, 150.0, 4000.0)) / 1000.0
                keep_n = int(np.searchsorted(cum_s, float(max_duration_sec), side="right"))
                rr_ms = rr_ms[:keep_n]
                if is_nn is not None:
                    is_nn = is_nn[:keep_n]
        else:
            hdr = wfdb.rdheader(str(rec_prefix))
            meta = parse_wfdb_header_meta(rec_prefix.with_suffix(".hea"))
            fs_raw = float(hdr.fs) if getattr(hdr, "fs", None) else float(meta.get("fs", float("nan")))
            if np.isfinite(fs_raw) and not np.isfinite(float(meta.get("fs", float("nan")))):
                meta["fs"] = fs_raw
            ch_idx = _select_wfdb_ecg_channel(getattr(hdr, "sig_name", None), entry.get("ecg_channel"))
            sampto = None
            if max_duration_sec is not None and np.isfinite(fs_raw) and fs_raw > 0:
                req_sampto = int(round(float(max_duration_sec) * fs_raw))
                sig_len = getattr(hdr, "sig_len", None)
                if sig_len is None or req_sampto < int(sig_len):
                    sampto = max(1, req_sampto)
            sig, fields = wfdb.rdsamp(str(rec_prefix), channels=[ch_idx], sampto=sampto)
            fs_hz = float(fields.get("fs", fs_raw))
            det = detect_rpeaks_from_ecg(sig[:, 0], fs=fs_hz, use_parabolic=use_parabolic)
            rr_ms = det["rr_ms"]
            is_nn = None

        age = entry.get("age", meta.get("age", float("nan")))
        sex = entry.get("sex", meta.get("sex", ""))

        ext_cap = 0 if window_selection == "quiescent" else max_windows
        windows = extract_clean_windows(
            rr_ms,
            is_nn=is_nn,
            window_sec=window_sec,
            max_artifact_frac=max_artifact_frac,
            min_beats=min_beats,
            max_windows=ext_cap,
        )
        n_clean_total = len(windows)
        if window_selection == "quiescent" and windows:
            windows = select_quiescent_windows(windows, top_k=quiescent_top_k)

        raw_duration_min = float(np.sum(np.clip(rr_ms, 150.0, 4000.0)) / 60000.0) if rr_ms.size else 0.0
        qc_rows.append(
            {
                "subject_id": sid,
                "dataset": entry["dataset"],
                "group": entry["group"],
                "age": age,
                "sex": sex,
                "fs_hz": fs_hz,
                "raw_beats": int(rr_ms.size),
                "raw_duration_min": round(raw_duration_min, 2),
                "n_clean_windows": n_clean_total,
                "n_selected_windows": len(windows),
                "window_selection": window_selection,
                "passed_qc": len(windows) > 0,
            }
        )

        extra = {k: v for k, v in entry.items() if k not in reserved_keys}
        if extra:
            extra["subject_id"] = sid
            extra_meta_rows.append(extra)

        for w in windows:
            rng = np.random.default_rng(10000 + idx * 100 + w["window_idx"])
            metrics = compute_all_metrics(w["rr_ms"], include_iaaft=False, rng=rng)
            row: dict[str, Any] = {
                "subject_id": sid,
                "dataset": entry["dataset"],
                "group": entry["group"],
                "age": age,
                "sex": sex,
                "fs_hz": fs_hz,
                "window_idx": w["window_idx"],
                "start_sec": w["start_sec"],
                "n_beats": w["n_beats"],
                "artifact_frac": w["artifact_frac"],
            }
            row.update(metrics)
            win_rows.append(row)

    df_win = pd.DataFrame(win_rows)
    df_qc = pd.DataFrame(qc_rows)
    if df_win.empty:
        return df_win, pd.DataFrame(), df_qc

    meta_cols = ["subject_id", "dataset", "group", "age", "sex", "fs_hz"]
    num_cols = [
        c
        for c in df_win.columns
        if c not in set(meta_cols) | {"window_idx", "start_sec", "n_beats"}
        and pd.api.types.is_numeric_dtype(df_win[c])
    ]
    agg_dict: dict[str, str] = {c: "median" for c in num_cols}
    agg_dict["window_idx"] = "count"
    df_subj = df_win.groupby(meta_cols, dropna=False, as_index=False).agg(agg_dict)
    df_subj = df_subj.rename(columns={"window_idx": "n_clean_windows", "artifact_frac": "median_artifact_frac"})
    if "lhpac_harmonic_flag" in df_win.columns:
        harm = df_win.groupby("subject_id", as_index=False)["lhpac_harmonic_flag"].mean().rename(
            columns={"lhpac_harmonic_flag": "harmonic_flag_frac"}
        )
        df_subj = df_subj.merge(harm, on="subject_id", how="left")
    if extra_meta_rows:
        df_extra = pd.DataFrame(extra_meta_rows).drop_duplicates(subset=["subject_id"])
        merge_cols = [c for c in df_extra.columns if c == "subject_id" or c not in df_subj.columns]
        df_subj = df_subj.merge(df_extra[merge_cols], on="subject_id", how="left")
    return df_win, df_subj, df_qc


def process_shhs_edf_manifest(
    manifest_csv: str | Path | pd.DataFrame,
    target_stages: tuple[str, ...] = ("N2", "N3"),
    min_stage_purity: float = 0.80,
    fallback_to_quiescent: bool = True,
    quiescent_top_k: int = 3,
    window_sec: float = 900.0,
    max_artifact_frac: float = 0.05,
    min_beats: int = 550,
    max_windows: int = 12,
    use_parabolic: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Process an NSRR EDF + XML PSG manifest (SHHS / MrOS / MESA Sleep)."""
    df_man = manifest_csv.copy() if isinstance(manifest_csv, pd.DataFrame) else pd.read_csv(manifest_csv)
    win_rows: list[dict[str, Any]] = []
    qc_rows: list[dict[str, Any]] = []
    extra_cols = [c for c in df_man.columns if c not in {"edf_path", "xml_path", "ecg_channel"}]

    for idx, rec in df_man.iterrows():
        sid = str(rec["subject_id"])
        ch = rec["ecg_channel"] if "ecg_channel" in rec and pd.notna(rec["ecg_channel"]) else None
        ecg_sig, fs_hz, matched_lbl = read_edf_channel(rec["edf_path"], channel=str(ch) if ch else None)
        det = detect_rpeaks_from_ecg(ecg_sig, fs=fs_hz, use_parabolic=use_parabolic)
        rr_ms = det["rr_ms"]

        xml_raw = rec.get("xml_path") if "xml_path" in rec else None
        has_xml = xml_raw is not None and pd.notna(xml_raw) and str(xml_raw).strip() != "" and Path(str(xml_raw)).exists()

        windows_all = extract_clean_windows(
            rr_ms,
            is_nn=None,
            window_sec=window_sec,
            max_artifact_frac=max_artifact_frac,
            min_beats=min_beats,
            max_windows=0 if has_xml or fallback_to_quiescent else max_windows,
        )
        n_clean_total = len(windows_all)

        selected: list[dict[str, Any]] = []
        sel_mode = "none"
        if windows_all:
            if has_xml:
                stages = parse_nsrr_xml_stages(str(xml_raw))
                staged = filter_windows_by_sleep_stage(
                    windows_all, stages, target_stages=target_stages, min_purity=min_stage_purity
                )
                if staged:
                    if max_windows > 0 and len(staged) > max_windows:
                        pick = np.linspace(0, len(staged) - 1, max_windows, dtype=int)
                        staged = [staged[int(p)] for p in pick]
                    selected = staged
                    sel_mode = "sleep_stage"
                elif fallback_to_quiescent:
                    selected = select_quiescent_windows(windows_all, top_k=quiescent_top_k)
                    sel_mode = "quiescent_fallback"
            else:
                selected = select_quiescent_windows(windows_all, top_k=quiescent_top_k) if fallback_to_quiescent else windows_all[:max_windows]
                sel_mode = "quiescent" if fallback_to_quiescent else "all"

        qc_rows.append(
            {
                "subject_id": sid,
                "fs_hz": fs_hz,
                "ecg_channel": matched_lbl,
                "n_raw_peaks": int(det["n_peaks"]),
                "n_clean_windows": n_clean_total,
                "n_selected_windows": len(selected),
                "selection_mode": sel_mode,
                "passed_qc": len(selected) > 0,
            }
        )

        for w in selected:
            rng = np.random.default_rng(30000 + int(idx) * 100 + w["window_idx"])
            metrics = compute_all_metrics(w["rr_ms"], include_iaaft=False, rng=rng)
            row: dict[str, Any] = {
                "subject_id": sid,
                "fs_hz": fs_hz,
                "selection_mode": sel_mode,
                "dominant_stage": w.get("dominant_stage", ""),
                "stage_purity": w.get("stage_purity", float("nan")),
                "window_idx": w["window_idx"],
                "start_sec": w["start_sec"],
                "n_beats": w["n_beats"],
                "artifact_frac": w["artifact_frac"],
            }
            row.update(metrics)
            win_rows.append(row)

    df_win = pd.DataFrame(win_rows)
    df_qc = pd.DataFrame(qc_rows)
    if df_win.empty:
        return df_win, pd.DataFrame(), df_qc

    num_cols = [
        c
        for c in df_win.columns
        if c not in {"subject_id", "window_idx", "start_sec", "n_beats", "fs_hz", "selection_mode", "dominant_stage"}
        and pd.api.types.is_numeric_dtype(df_win[c])
    ]
    agg_dict: dict[str, str] = {c: "median" for c in num_cols}
    agg_dict["window_idx"] = "count"
    df_subj = df_win.groupby(["subject_id", "fs_hz", "selection_mode"], as_index=False).agg(agg_dict)
    df_subj = df_subj.rename(columns={"window_idx": "n_clean_windows", "artifact_frac": "median_artifact_frac"})
    if "lhpac_harmonic_flag" in df_win.columns:
        harm = df_win.groupby("subject_id", as_index=False)["lhpac_harmonic_flag"].mean().rename(
            columns={"lhpac_harmonic_flag": "harmonic_flag_frac"}
        )
        df_subj = df_subj.merge(harm, on="subject_id", how="left")

    df_meta = df_man[extra_cols].copy()
    df_meta["subject_id"] = df_meta["subject_id"].astype(str)
    merge_cols = [c for c in extra_cols if c == "subject_id" or c not in df_subj.columns]
    df_subj = df_subj.merge(df_meta[merge_cols].drop_duplicates(subset=["subject_id"]), on="subject_id", how="left")
    return df_win, df_subj, df_qc


def evaluate_cohort_hierarchy(
    df_subj: pd.DataFrame,
    outcome_col: str,
    covariates: list[str] | None = None,
    time_col: str | None = None,
    n_splits: int = 5,
    n_boot: int = 1000,
    seed: int = 42,
) -> tuple[pd.DataFrame, dict[str, NDArray[np.float64]]]:
    """Evaluate the locked Step 4 hierarchical models (AUC, DeLong, NRI, optional C-index)."""
    sub = df_subj.dropna(subset=[outcome_col]).copy().reset_index(drop=True)
    sub[outcome_col] = sub[outcome_col].astype(int)

    covs = [c for c in (covariates or []) if c in sub.columns]
    f_lin = covs + ["mean_rr", "sdnn", "rmssd", "lf_hf_ratio"]
    f_nl = ["ccm", "porta_pi", "guzik_gi", "sampen", "dfa_alpha1", "dc"]
    f_prop = ["lhpac_z_shift", "pfc_rms_multi", "sf_lf"]
    f_sens = ["lhpac_z_shift", "pfc_rms_multi", "sbf_contrast", "otia_jsd"]

    feature_sets = {
        "M0_ClinLinear": f_lin,
        "M1_ClinLinNonlin": f_lin + f_nl,
        "M2_ClinLinProposed": f_lin + f_prop,
        "M3_FullCombined": f_lin + f_nl + f_prop,
        "M2_Sensitivity_SBF_OTIA": f_lin + f_sens,
    }
    compare_pairs = [
        ("M2_ClinLinProposed", "M0_ClinLinear"),
        ("M3_FullCombined", "M1_ClinLinNonlin"),
        ("M2_Sensitivity_SBF_OTIA", "M0_ClinLinear"),
    ]

    min_cls = int(np.min(np.bincount(sub[outcome_col].to_numpy(dtype=np.int64))))
    eff_splits = max(2, min(n_splits, min_cls))
    df_res, oof = evaluate_nested_cv(
        sub,
        feature_sets=feature_sets,
        target_col=outcome_col,
        compare_pairs=compare_pairs,
        n_splits=eff_splits,
        n_boot=n_boot,
        seed=seed,
    )

    if time_col and time_col in sub.columns:
        ev_t = sub[time_col].to_numpy(dtype=np.float64)
        ev_y = sub[outcome_col].to_numpy(dtype=np.int64)
        base_map = {ext: base for ext, base in compare_pairs}
        c_vals, dc_vals, dc_lo, dc_hi, cp_vals = [], [], [], [], []
        for model_name in df_res["model"]:
            c_m = harrell_c_index(ev_t, ev_y, oof[model_name])
            c_vals.append(c_m)
            if model_name in base_map:
                cmp = paired_bootstrap_c_index(
                    ev_t, ev_y, oof[base_map[model_name]], oof[model_name], n_boot=n_boot, seed=seed
                )
                dc_vals.append(cmp["delta_c"])
                dc_lo.append(cmp["ci_low"])
                dc_hi.append(cmp["ci_high"])
                cp_vals.append(cmp["p_value"])
            else:
                dc_vals.append(float("nan"))
                dc_lo.append(float("nan"))
                dc_hi.append(float("nan"))
                cp_vals.append(float("nan"))
        df_res["c_index"] = c_vals
        df_res["delta_c_index"] = dc_vals
        df_res["c_ci_low"] = dc_lo
        df_res["c_ci_high"] = dc_hi
        df_res["c_p_value"] = cp_vals

    return df_res, oof


def process_rr_csv_manifest(
    manifest_csv: str | Path,
    window_sec: float = 900.0,
    max_artifact_frac: float = 0.05,
    min_beats: int = 550,
    max_windows: int = 12,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Process an RR-CSV manifest (e.g., SHHS / MrOS / MESA EDF-extracted tachograms)."""
    df_man = pd.read_csv(manifest_csv)
    win_rows: list[dict[str, Any]] = []
    qc_rows: list[dict[str, Any]] = []

    for idx, rec in df_man.iterrows():
        sid = str(rec["subject_id"])
        rr_df = pd.read_csv(rec["rr_csv_path"])
        rr_ms = rr_df["rr_ms"].to_numpy(dtype=np.float64)
        is_nn = rr_df["is_nn"].to_numpy(dtype=bool) if "is_nn" in rr_df.columns else None

        windows = extract_clean_windows(
            rr_ms,
            is_nn=is_nn,
            window_sec=window_sec,
            max_artifact_frac=max_artifact_frac,
            min_beats=min_beats,
            max_windows=max_windows,
        )
        qc_rows.append(
            {
                "subject_id": sid,
                "dataset": rec.get("dataset", "SHHS"),
                "group": rec.get("group", ""),
                "n_clean_windows": len(windows),
                "passed_qc": len(windows) > 0,
            }
        )
        for w in windows:
            rng = np.random.default_rng(20000 + int(idx) * 100 + w["window_idx"])
            metrics = compute_all_metrics(w["rr_ms"], include_iaaft=False, rng=rng)
            row: dict[str, Any] = {
                "subject_id": sid,
                "dataset": rec.get("dataset", "SHHS"),
                "group": rec.get("group", ""),
                "window_idx": w["window_idx"],
                "n_beats": w["n_beats"],
                "artifact_frac": w["artifact_frac"],
            }
            row.update(metrics)
            win_rows.append(row)

    df_win = pd.DataFrame(win_rows)
    df_qc = pd.DataFrame(qc_rows)
    if df_win.empty:
        return df_win, pd.DataFrame(), df_qc
    num_cols = [c for c in df_win.columns if pd.api.types.is_numeric_dtype(df_win[c]) and c not in {"window_idx", "n_beats"}]
    agg_dict = {c: "median" for c in num_cols}
    agg_dict["window_idx"] = "count"
    df_subj = df_win.groupby(["subject_id", "dataset", "group"], as_index=False).agg(agg_dict)
    df_subj = df_subj.rename(columns={"window_idx": "n_clean_windows"})
    return df_win, df_subj, df_qc
