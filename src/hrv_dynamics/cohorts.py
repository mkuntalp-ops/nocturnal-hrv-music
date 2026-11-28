"""Reusable manifest-driven cohort processors for WFDB (MIMIC-III), EDF+XML (SHHS), and RR-CSV."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray
import pandas as pd
import wfdb

from .baselines import compute_all_metrics
from .preprocessing import (
    detect_rpeaks_from_ecg,
    extract_clean_windows,
    filter_windows_by_sleep_stage,
    load_wfdb_ecg_rr_runs,
    load_wfdb_rr,
    parse_nsrr_xml_stages,
    parse_wfdb_header_meta,
    read_edf_channel,
    select_quiescent_windows,
)
from .stats import evaluate_nested_cv
from .survival import evaluate_nested_cv_cox

# Step 4 panel (selected on the PhysioNet pilot itself; exploratory, see
# docs/metodolojik_duzeltmeler_raporu.md). Kept as default only for reproducibility.
LEGACY_STEP4_PANEL: tuple[str, ...] = ("lhpac_z_shift", "pfc_rms_multi", "sf_lf")

# Protocol v1 (docs/metodolojik_duzeltmeler_raporu.md, section 9): decisions taken by
# pre-set rules on synthetic validation and prior-art screening, without cohort data.
#  * proposed: PFC only (LH-PAC failed 4/7 pre-specified synthetic criteria).
#  * sf_lf moved to the established nonlinear baselines (band-wise spectral entropy
#    prior art: Shao et al. 2019, Entropy, doi:10.3390/e21080812).
#  * secondary/exploratory: lhpac_robust_mi and single-lag pfc_rms.
PANELS: dict[str, dict[str, tuple[str, ...]]] = {
    "legacy_step4": {
        "proposed": LEGACY_STEP4_PANEL,
        "extra_baselines": (),
        "sensitivity": ("lhpac_z_shift", "pfc_rms_multi", "sbf_contrast", "otia_jsd"),
    },
    "protocol_v1": {
        "proposed": ("pfc_rms_multi",),
        "extra_baselines": ("sf_lf",),
        "sensitivity": ("pfc_rms_multi", "lhpac_robust_mi"),
    },
}

_WFDB_ECG_CANDIDATES = ("II", "MLII", "ECG", "ECG1", "V", "V5", "III", "I", "AVR")


def _finite_or(value: Any, default: float | None) -> float | None:
    """``float(value)`` when it is a finite number, otherwise ``default`` (handles None/NaN/'')."""
    try:
        v = float(value)
    except (TypeError, ValueError):
        return default
    return v if np.isfinite(v) else default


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
    quiescent_rank_by: str = "drift",
    use_parabolic: bool = True,
    max_duration_sec: float | None = None,
    wfdb_reader: str = "rdsamp",
    rng_index_offset: int = 0,
    lead_fallback_min_windows: int = 2,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Process a cohort of local WFDB records into window, subject, and QC tables.

    Each entry in ``manifest`` must provide ``subject_id``, ``record_prefix``,
    ``dataset``, and ``group``. When ``annotator`` is omitted or empty/None,
    R-peaks are detected directly from the raw WFDB ECG waveform (with optional
    parabolic sub-sample refinement, ideal for 125 Hz ``mimic3wdb/matched``).

    ``wfdb_reader="multifreq"`` (MIMIC-IV Waveform) reads the lead named by ``ecg_channel``
    (default ``"II"``, no fallback to other leads) at its native rate with
    ``smooth_frames=False`` and splits it at gaps, so no window spans missing signal. Optional
    entry keys ``read_start_sec`` / ``read_duration_sec`` restrict the analysed span (seconds from
    the record start; ``read_duration_sec`` overrides ``max_duration_sec``). The default
    ``"rdsamp"`` path is unchanged.

    With ``wfdb_reader="multifreq"`` the entry's ``ecg_channel`` may list several leads separated
    by ``|`` (e.g. ``"X|Y|Z"``, MUSIC protocol v2 section 6): the first lead yielding at least
    ``lead_fallback_min_windows`` clean windows is used; if none does, the first lead is kept
    (QC ``lead_fallback_exhausted``). The choice uses signal quality only. A single lead name
    behaves exactly as before.

    ``rng_index_offset`` shifts the manifest index used in the per-window surrogate seeds, so a
    cohort processed one entry at a time (``offset=i``) reproduces the single-call seeds.
    """
    _ = n_pac_surrogates  # Preserved in signature for backward compatibility.
    if wfdb_reader not in ("rdsamp", "multifreq"):
        raise ValueError(f"wfdb_reader must be 'rdsamp' or 'multifreq', got {wfdb_reader!r}")
    win_rows: list[dict[str, Any]] = []
    qc_rows: list[dict[str, Any]] = []
    extra_meta_rows: list[dict[str, Any]] = []
    reserved_keys = {
        "subject_id", "record_prefix", "dataset", "group", "annotator", "ecg_channel", "age", "sex",
        "read_start_sec", "read_duration_sec",
    }

    for idx, entry in enumerate(manifest):
        sid = str(entry["subject_id"])
        rec_prefix = Path(entry["record_prefix"])
        ann_val = entry.get("annotator", "ecg")
        ann_ext = None if ann_val is None or (isinstance(ann_val, float) and np.isnan(ann_val)) or not str(ann_val).strip() else str(ann_val).strip()

        offset_sec = 0.0
        read_qc: dict[str, Any] = {}
        if wfdb_reader == "multifreq" and ann_ext is None:
            chan_raw = entry.get("ecg_channel")
            chan_spec = str(chan_raw).strip() if isinstance(chan_raw, str) and chan_raw.strip() else "II"
            leads = [c.strip() for c in chan_spec.split("|") if c.strip()]
            r_start = _finite_or(entry.get("read_start_sec"), 0.0)
            r_dur = _finite_or(entry.get("read_duration_sec"), max_duration_sec)
            loaded_runs = None
            first_runs = None
            lead_counts: list[str] = []
            for lead in leads:
                cand = load_wfdb_ecg_rr_runs(
                    rec_prefix, channel=lead, start_sec=r_start, duration_sec=r_dur,
                    min_run_sec=0.90 * window_sec, use_parabolic=use_parabolic,
                )
                if first_runs is None:
                    first_runs = cand
                if len(leads) == 1:
                    loaded_runs = cand
                    break
                n_ok = sum(
                    len(extract_clean_windows(r["rr_ms"], window_sec=window_sec, max_artifact_frac=max_artifact_frac,
                                              min_beats=min_beats, max_windows=0))
                    for r in cand["runs"]
                )
                lead_counts.append(f"{lead}:{n_ok}")
                if n_ok >= lead_fallback_min_windows:
                    loaded_runs = cand
                    break
            exhausted = loaded_runs is None
            if exhausted:
                loaded_runs = first_runs
            chan = loaded_runs["channel"]
            fs_hz = loaded_runs["fs"]
            meta = parse_wfdb_header_meta(rec_prefix.with_suffix(".hea"))
            runs = [(r["offset_sec"], r["rr_ms"], None) for r in loaded_runs["runs"]]
            read_qc = {
                "ecg_channel": chan,
                "read_sec": round(loaded_runs["read_sec"], 1),
                "finite_sec": round(loaded_runs["finite_sec"], 1),
                "n_gap_free_runs": len(runs),
            }
            if len(leads) > 1:
                read_qc["lead_clean_windows"] = ";".join(lead_counts)
                read_qc["lead_fallback_exhausted"] = bool(exhausted)
        elif ann_ext is not None:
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
        if not (wfdb_reader == "multifreq" and ann_ext is None):
            runs = [(offset_sec, rr_ms, is_nn)]

        age = entry.get("age", meta.get("age", float("nan")))
        sex = entry.get("sex", meta.get("sex", ""))

        # Windows are extracted within each gap-free run (a single run on the default path),
        # then capped/selected over the whole record exactly as before.
        windows = []
        for run_offset, run_rr, run_nn in runs:
            for w in extract_clean_windows(
                run_rr,
                is_nn=run_nn,
                window_sec=window_sec,
                max_artifact_frac=max_artifact_frac,
                min_beats=min_beats,
                max_windows=0,
            ):
                w["start_sec"] = float(run_offset) + w["start_sec"]
                w["end_sec"] = float(run_offset) + w["end_sec"]
                w["window_idx"] = len(windows)
                windows.append(w)
        if window_selection != "quiescent" and max_windows > 0 and len(windows) > max_windows:
            pick_idx = np.linspace(0, len(windows) - 1, max_windows, dtype=int)
            windows = [windows[i] for i in pick_idx]
        n_clean_total = len(windows)
        if window_selection == "quiescent" and windows:
            windows = select_quiescent_windows(windows, top_k=quiescent_top_k, rank_by=quiescent_rank_by)

        all_rr = np.concatenate([np.asarray(r[1], dtype=np.float64) for r in runs]) if runs else np.array([])
        rr_ms = all_rr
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
                **read_qc,
            }
        )

        extra = {k: v for k, v in entry.items() if k not in reserved_keys}
        if extra:
            extra["subject_id"] = sid
            extra_meta_rows.append(extra)

        for w in windows:
            rng = np.random.default_rng(10000 + (idx + rng_index_offset) * 100 + w["window_idx"])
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
                "end_sec": w.get("end_sec", float("nan")),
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
        if c not in set(meta_cols) | {"window_idx", "start_sec", "end_sec", "n_beats"}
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
    quiescent_rank_by: str = "drift",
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
                    selected = select_quiescent_windows(windows_all, top_k=quiescent_top_k, rank_by=quiescent_rank_by)
                    sel_mode = "quiescent_fallback"
            else:
                selected = select_quiescent_windows(windows_all, top_k=quiescent_top_k, rank_by=quiescent_rank_by) if fallback_to_quiescent else windows_all[:max_windows]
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


def _encode_covariates(sub: pd.DataFrame, covs: list[str]) -> pd.DataFrame:
    """Encode non-numeric binary covariates (e.g. sex M/F) as 0/1; reject others."""
    out = sub.copy()
    for c in covs:
        if pd.api.types.is_numeric_dtype(out[c]):
            continue
        levels = sorted(str(v) for v in out[c].dropna().unique())
        if len(levels) > 2:
            raise ValueError(f"Covariate {c!r} has {len(levels)} non-numeric levels; one-hot encode it upstream")
        mapping = {lvl: float(i) for i, lvl in enumerate(levels)}
        out[c] = out[c].map(lambda v, m=mapping: m.get(str(v), np.nan) if pd.notna(v) else np.nan)
    return out


def build_model_hierarchy(
    df_subj: pd.DataFrame,
    outcome_col: str,
    covariates: list[str] | None,
    cfg: dict[str, tuple[str, ...]],
    proposed_features: list[str] | tuple[str, ...] | None = None,
) -> tuple[pd.DataFrame, dict[str, list[str]], list[tuple[str, str]]]:
    """Return (encoded subject table, feature sets M0-M3 + sensitivity, comparison pairs)."""
    sub = df_subj.dropna(subset=[outcome_col]).copy().reset_index(drop=True)
    sub[outcome_col] = sub[outcome_col].astype(int)

    covs = [c for c in (covariates or []) if c in sub.columns]
    missing_covs = sorted(set(covariates or []) - set(covs))
    if missing_covs:
        raise KeyError(f"Covariates not found in subject table: {missing_covs}")
    sub = _encode_covariates(sub, covs)
    f_lin = covs + ["mean_rr", "sdnn", "rmssd", "lf_hf_ratio"]
    f_nl = ["ccm", "porta_pi", "guzik_gi", "sampen", "dfa_alpha1", "dc"] + list(cfg["extra_baselines"])
    f_prop = list(proposed_features) if proposed_features is not None else list(cfg["proposed"])
    f_sens = list(cfg["sensitivity"])

    feature_sets = {
        "M0_ClinLinear": f_lin,
        "M1_ClinLinNonlin": f_lin + f_nl,
        "M2_ClinLinProposed": f_lin + f_prop,
        "M3_FullCombined": f_lin + f_nl + f_prop,
        "M2_Sensitivity": f_lin + f_sens,
    }
    compare_pairs = [
        ("M2_ClinLinProposed", "M0_ClinLinear"),
        ("M3_FullCombined", "M1_ClinLinNonlin"),
        ("M2_Sensitivity", "M0_ClinLinear"),
    ]

    return sub, feature_sets, compare_pairs


def evaluate_cohort_hierarchy(
    df_subj: pd.DataFrame,
    outcome_col: str,
    covariates: list[str] | None = None,
    time_col: str | None = None,
    n_splits: int = 5,
    n_boot: int = 1000,
    seed: int = 42,
    proposed_features: list[str] | tuple[str, ...] | None = None,
    panel: str = "legacy_step4",
    alphas: tuple[float, ...] | None = None,
) -> tuple[pd.DataFrame, dict[str, NDArray[np.float64]]]:
    """Evaluate the hierarchical models M0-M3.

    Without ``time_col``: binary outcome, logistic nested CV (AUC, DeLong, NRI).
    This is valid only for a fixed-horizon outcome with complete follow-up.
    With ``time_col``: time-to-event outcome (``outcome_col`` = event indicator),
    ridge Cox nested CV with Harrell C and paired bootstrap delta-C. The logistic
    AUC is not reported in that case because it ignores censoring.
    ``panel`` selects a named configuration from ``PANELS`` (``"protocol_v1"`` is
    the pre-registered confirmatory panel; ``"legacy_step4"`` reproduces Step 4).
    ``proposed_features``, if given, overrides the panel's proposed metrics.
    ``alphas`` (Cox path only) overrides the ridge penalty grid; default ``DEFAULT_ALPHAS``.
    """
    if panel not in PANELS:
        raise ValueError(f"panel must be one of {sorted(PANELS)}, got {panel!r}")
    cfg = PANELS[panel]
    sub, feature_sets, compare_pairs = build_model_hierarchy(
        df_subj, outcome_col, covariates, cfg, proposed_features
    )

    if time_col:
        if time_col not in sub.columns:
            raise KeyError(f"time_col {time_col!r} not in subject table")
        return evaluate_nested_cv_cox(
            sub,
            feature_sets=feature_sets,
            time_col=time_col,
            event_col=outcome_col,
            compare_pairs=compare_pairs,
            n_splits=n_splits,
            n_boot=n_boot,
            seed=seed,
            **({"alphas": tuple(alphas)} if alphas is not None else {}),
        )

    min_cls = int(np.min(np.bincount(sub[outcome_col].to_numpy(dtype=np.int64))))
    eff_splits = max(2, min(n_splits, min_cls))
    return evaluate_nested_cv(
        sub,
        feature_sets=feature_sets,
        target_col=outcome_col,
        compare_pairs=compare_pairs,
        n_splits=eff_splits,
        n_boot=n_boot,
        seed=seed,
    )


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
