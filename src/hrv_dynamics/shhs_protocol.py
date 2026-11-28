"""SHHS analysis protocol v1: outcome/covariate derivation, exclusions and primary criterion.

Researcher decisions recorded 2026-11-23 (docs/metodolojik_duzeltmeler_raporu.md, section 12).
Variable names and codings were checked against the public NSRR SHHS data dictionary
(sleepdata.org/datasets/shhs/variables) on 2026-11-23:

* ``vital``      0 = Dead, 1 = Alive (NOTE: inverted relative to an event indicator)
* ``censdate``   days from the SHHS1 sleep study to last contact or death
* ``age_s1`` (years), ``gender`` (1 = Male, 2 = Female), ``bmi_s1`` (kg/m^2)
* ``ahi_a0h3a``  AHI, hypopneas with >=3% desaturation or arousal
* ``smokstat_s1`` 0 = Never, 1 = Current, 2 = Former
* ``htnderv_s1`` derived hypertension (coding 0/1 assumed; validated at run time)
* ``parrptdiab`` history of diabetes (coding 0/1 assumed; validated at run time)
* ``prev_mi``, ``prev_chf``, ``prev_stk`` counts of events prior to baseline
* ``beta1`` / ``betad1`` beta-blockers without / with diuretics (0 = No, 1 = Yes)
* ``afibprevalent`` prevalent AF at SHHS visit 1 (coding 0/1 assumed; validated)
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

ID_COL = "nsrrid"
EVENT_COL = "event_death"
TIME_COL = "time_days"

# M0 clinical covariates of protocol v1 (full adjustment). Smoking: "never" is reference.
PROTOCOL_V1_COVARIATES: tuple[str, ...] = (
    "age_s1",
    "female",
    "bmi_s1",
    "ahi_a0h3a",
    "smoke_current",
    "smoke_former",
    "htnderv_s1",
    "parrptdiab",
    "prev_cvd",
    "beta_blocker",
)
MIN_N2N3_WINDOWS = 2
MI_SENSITIVITY_MISSING_FRAC = 0.05
CLINICAL_DELTA_C = 0.01

_REQUIRED_RAW = (
    ID_COL, "vital", "censdate", "age_s1", "gender", "bmi_s1", "ahi_a0h3a", "smokstat_s1",
    "htnderv_s1", "parrptdiab", "prev_mi", "prev_chf", "prev_stk", "beta1", "betad1", "afibprevalent",
)


def _check_codes(s: pd.Series, allowed: set[float], name: str) -> None:
    bad = set(pd.unique(s.dropna())) - allowed
    if bad:
        raise ValueError(f"{name}: unexpected codes {sorted(bad)} (allowed {sorted(allowed)})")


def derive_shhs_analysis_table(df_raw: pd.DataFrame) -> pd.DataFrame:
    """Map raw NSRR SHHS columns to the protocol-v1 outcome and covariates.

    Codes are validated; any unexpected value raises instead of being silently mapped.
    Missing values stay NaN (handled by the complete-case rule in ``apply_shhs_exclusions``).
    """
    missing = [c for c in _REQUIRED_RAW if c not in df_raw.columns]
    if missing:
        raise KeyError(f"Missing NSRR columns: {missing}")
    d = df_raw.copy()
    _check_codes(d["vital"], {0, 1}, "vital")
    _check_codes(d["gender"], {1, 2}, "gender")
    _check_codes(d["smokstat_s1"], {0, 1, 2}, "smokstat_s1")
    for c in ("htnderv_s1", "parrptdiab", "beta1", "betad1", "afibprevalent"):
        _check_codes(d[c], {0, 1}, c)
    if (d["censdate"].dropna() < 0).any():
        raise ValueError("censdate contains negative values")

    out = pd.DataFrame({"subject_id": d[ID_COL].astype(str)})
    out[EVENT_COL] = np.where(d["vital"].isna(), np.nan, 1.0 - d["vital"].astype(float))  # 0 = Dead
    out[TIME_COL] = d["censdate"].astype(float)
    out["age_s1"] = d["age_s1"].astype(float)
    out["female"] = np.where(d["gender"].isna(), np.nan, (d["gender"] == 2).astype(float))
    out["bmi_s1"] = d["bmi_s1"].astype(float)
    out["ahi_a0h3a"] = d["ahi_a0h3a"].astype(float)
    smk = d["smokstat_s1"]
    out["smoke_current"] = np.where(smk.isna(), np.nan, (smk == 1).astype(float))
    out["smoke_former"] = np.where(smk.isna(), np.nan, (smk == 2).astype(float))
    out["htnderv_s1"] = d["htnderv_s1"].astype(float)
    out["parrptdiab"] = d["parrptdiab"].astype(float)
    prev = d[["prev_mi", "prev_chf", "prev_stk"]].astype(float)
    out["prev_cvd"] = np.where(prev.isna().all(axis=1), np.nan, (prev.fillna(0) > 0).any(axis=1).astype(float))
    bb = d[["beta1", "betad1"]].astype(float)
    out["beta_blocker"] = np.where(bb.isna().all(axis=1), np.nan, (bb.fillna(0) > 0).any(axis=1).astype(float))
    out["afibprevalent"] = d["afibprevalent"].astype(float)
    return out


def exclusions_before_complete_case(
    df_subj: pd.DataFrame,
    df_clin: pd.DataFrame,
    min_windows: int = MIN_N2N3_WINDOWS,
) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    """Protocol-v1 eligibility steps up to (not including) the complete-case rule.

    This table is the input of the multiple-imputation sensitivity analysis.
    """
    flow: list[dict[str, Any]] = []
    d = df_clin.copy()
    flow.append({"step": "clinical_cohort", "n": len(d), "n_events": int(np.nansum(d[EVENT_COL]))})

    subj = df_subj.copy()
    subj["subject_id"] = subj["subject_id"].astype(str)
    d = d.merge(subj, on="subject_id", how="inner", suffixes=("", "_psg"))
    flow.append({"step": "has_hrv_features", "n": len(d), "n_events": int(np.nansum(d[EVENT_COL]))})

    d = d[d["afibprevalent"] != 1]
    flow.append({"step": "exclude_prevalent_af", "n": len(d), "n_events": int(np.nansum(d[EVENT_COL]))})

    if "selection_mode" in d.columns:
        d = d[d["selection_mode"] == "sleep_stage"]
    d = d[d["n_clean_windows"] >= min_windows]
    flow.append({"step": f"min_{min_windows}_n2n3_windows", "n": len(d), "n_events": int(np.nansum(d[EVENT_COL]))})
    return d.reset_index(drop=True), flow


def apply_shhs_exclusions(
    df_subj: pd.DataFrame,
    df_clin: pd.DataFrame,
    hrv_features: list[str],
    min_windows: int = MIN_N2N3_WINDOWS,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Merge HRV subject features with clinical data and apply the protocol-v1 flow.

    Steps: clinical cohort -> has HRV features -> exclude prevalent AF -> >= ``min_windows``
    clean N2/N3 windows (sleep-stage selection only) -> complete case for outcome,
    covariates and HRV features. Returns (analysis table, flow table, missingness info).
    """
    d, flow = exclusions_before_complete_case(df_subj, df_clin, min_windows=min_windows)
    needed = [EVENT_COL, TIME_COL, *PROTOCOL_V1_COVARIATES, *hrv_features]
    miss_frac = {c: float(d[c].isna().mean()) for c in needed if c in d.columns}
    absent = [c for c in needed if c not in d.columns]
    if absent:
        raise KeyError(f"Columns missing after merge: {absent}")
    n_before = len(d)
    d = d.dropna(subset=needed)
    flow.append({"step": "complete_case", "n": len(d), "n_events": int(np.nansum(d[EVENT_COL]))})

    frac_dropped = 1.0 - len(d) / n_before if n_before else 0.0
    info = {
        "missing_fraction_by_column": miss_frac,
        "complete_case_drop_fraction": frac_dropped,
        "requires_mi_sensitivity": frac_dropped > MI_SENSITIVITY_MISSING_FRAC,
    }
    return d.reset_index(drop=True), pd.DataFrame(flow), info


def assess_primary(df_res: pd.DataFrame) -> dict[str, Any]:
    """Primary criterion of protocol v1 on M3_FullCombined vs M1_ClinLinNonlin.

    Statistical success: lower 95% CI bound of delta-C > 0.
    Clinical relevance (reported separately): point estimate delta-C >= 0.01.
    """
    row = df_res.set_index("model").loc["M3_FullCombined"]
    if row["compared_vs"] != "M1_ClinLinNonlin":
        raise ValueError("M3_FullCombined must be compared against M1_ClinLinNonlin")
    return {
        "delta_c": float(row["delta_c"]),
        "delta_c_ci_low": float(row["delta_c_ci_low"]),
        "delta_c_ci_high": float(row["delta_c_ci_high"]),
        "statistical_success": bool(row["delta_c_ci_low"] > 0),
        "clinically_meaningful_point_estimate": bool(row["delta_c"] >= CLINICAL_DELTA_C),
    }


# ---------------------------------------------------------------------------
# Secondary outcome: cardiovascular death (protocol v1, amendment 1,
# docs/shhs_protokol_v1_ek1_cvd_death.md, approved 2026-11-24).
# ---------------------------------------------------------------------------
CVD_EVENT_COL = "event_cvd"
CVD_TIME_COL = "time_cvd"
CVD_S1_EVENT_COL = "event_cvd_s1"
CVD_S1_TIME_COL = "time_cvd_s1"
CVD_MAX_INCONSISTENT_FRAC = 0.01
CVD_CELLS = ("dead_cvd", "dead_noncvd", "dead_unknown_cause", "alive", "inconsistent", "vital_missing")


def derive_cvd_outcomes(df_raw: pd.DataFrame) -> pd.DataFrame:
    """Cause-specific CVD-death coding of amendment 1 (one row per ``nsrrid``).

    Main analysis: CVD death is the event (time ``cvd_dthdt``, or ``censdate`` when
    ``cvd_dthdt`` is missing); non-CVD deaths, unknown-cause deaths and survivors are
    censored at ``censdate``. S1 (upper bound): unknown-cause deaths are events at
    ``censdate``. S2 (exclusion) is obtained by dropping ``cvd_cell == "dead_unknown_cause"``.
    Inconsistent records (alive with CVD death, or ``cvd_dthdt`` > ``censdate``) get NaN
    outcomes and ``cvd_cell == "inconsistent"``; the stopping rule is applied by
    ``apply_cvd_secondary`` on the analysis cohort.
    """
    missing = [c for c in (ID_COL, "vital", "censdate", "cvd_death", "cvd_dthdt") if c not in df_raw.columns]
    if missing:
        raise KeyError(f"Missing NSRR columns for the CVD-death outcome: {missing}")
    d = df_raw.copy()
    _check_codes(d["vital"], {0, 1}, "vital")
    _check_codes(d["cvd_death"], {0, 1}, "cvd_death")
    dth = d["cvd_dthdt"].astype(float)
    if (dth.dropna() <= 0).any():
        raise ValueError("cvd_dthdt contains zero or negative values")
    if (d["censdate"].dropna() < 0).any():
        raise ValueError("censdate contains negative values")

    vital = d["vital"].astype(float)
    cvd = d["cvd_death"].astype(float)
    cens = d["censdate"].astype(float)
    dead = vital == 0
    alive = vital == 1
    late = dth.notna() & cens.notna() & (dth > cens)
    inconsistent = (alive & (cvd == 1)) | (dead & (cvd == 1) & late)

    cell = np.select(
        [vital.isna(), inconsistent, dead & (cvd == 1), dead & (cvd == 0), dead & cvd.isna(), alive],
        ["vital_missing", "inconsistent", "dead_cvd", "dead_noncvd", "dead_unknown_cause", "alive"],
        default="vital_missing",
    )
    is_event = cell == "dead_cvd"
    event_time = np.where(dth.notna(), dth, cens)
    ok = ~np.isin(cell, ["inconsistent", "vital_missing"])

    out = pd.DataFrame({"subject_id": d[ID_COL].astype(str), "cvd_cell": cell})
    out[CVD_EVENT_COL] = np.where(ok, is_event.astype(float), np.nan)
    out[CVD_TIME_COL] = np.where(ok, np.where(is_event, event_time, cens), np.nan)
    out["cvd_time_from_censdate"] = is_event & dth.isna().to_numpy()
    s1_event = is_event | (cell == "dead_unknown_cause")
    out[CVD_S1_EVENT_COL] = np.where(ok, s1_event.astype(float), np.nan)
    out[CVD_S1_TIME_COL] = np.where(ok, np.where(is_event, event_time, cens), np.nan)
    return out


def apply_cvd_secondary(
    analysis: pd.DataFrame, cvd: pd.DataFrame
) -> tuple[dict[str, pd.DataFrame], pd.DataFrame, dict[str, Any]]:
    """Attach CVD outcomes to the primary analysis cohort and build main/S1/S2 tables.

    The cohort is the primary complete-case analysis table. Inconsistent records are
    excluded; if they exceed ``CVD_MAX_INCONSISTENT_FRAC`` of the cohort the analysis
    stops (``RuntimeError``), as pre-specified. Returns ({"main", "s1", "s2"} tables, cell
    counts, summary info).
    """
    a = analysis.copy()
    a["subject_id"] = a["subject_id"].astype(str)
    c = cvd.copy()
    c["subject_id"] = c["subject_id"].astype(str)
    if c["subject_id"].duplicated().any():
        raise ValueError("Duplicate subject_id in CVD outcome table")
    m = a.merge(c, on="subject_id", how="left")
    m["cvd_cell"] = m["cvd_cell"].fillna("vital_missing")
    counts = m["cvd_cell"].value_counts().reindex(list(CVD_CELLS), fill_value=0)
    cells = pd.DataFrame({"cvd_cell": counts.index, "n": counts.to_numpy()})
    n = len(m)
    n_bad = int(counts["inconsistent"])
    frac_bad = n_bad / n if n else 0.0
    if frac_bad > CVD_MAX_INCONSISTENT_FRAC:
        raise RuntimeError(
            f"CVD stopping rule: {n_bad}/{n} inconsistent records ({frac_bad:.2%}) > "
            f"{CVD_MAX_INCONSISTENT_FRAC:.0%}; review coding and amendment 1 before continuing"
        )
    keep = m[~m["cvd_cell"].isin(["inconsistent", "vital_missing"])].reset_index(drop=True)
    tables = {
        "main": keep,
        "s1": keep,
        "s2": keep[keep["cvd_cell"] != "dead_unknown_cause"].reset_index(drop=True),
    }
    info = {
        "n_cohort": n,
        "n_inconsistent_excluded": n_bad,
        "inconsistent_fraction": frac_bad,
        "n_vital_missing_excluded": int(counts["vital_missing"]),
        "n_events_main": int(keep[CVD_EVENT_COL].sum()),
        "n_events_s1": int(keep[CVD_S1_EVENT_COL].sum()),
        "n_events_s2": int(tables["s2"][CVD_EVENT_COL].sum()),
        "n_event_time_from_censdate": int(keep["cvd_time_from_censdate"].sum()),
    }
    return tables, cells, info


def assess_cvd_robustness(results: dict[str, pd.DataFrame]) -> dict[str, Any]:
    """Amendment-1 interpretation rule on M3 vs M1 across main, S1 and S2.

    "insensitive" if the lower 95% CI bound of delta-C is on the same side of 0
    (all > 0 or all <= 0) in the three analyses; otherwise "sensitive_uninterpretable".
    Secondary/descriptive only: the primary success criterion is not applied.
    """
    rows = {}
    for k in ("main", "s1", "s2"):
        r = results[k].set_index("model").loc["M3_FullCombined"]
        if r["compared_vs"] != "M1_ClinLinNonlin":
            raise ValueError("M3_FullCombined must be compared against M1_ClinLinNonlin")
        rows[k] = {"delta_c": float(r["delta_c"]), "delta_c_ci_low": float(r["delta_c_ci_low"]),
                   "delta_c_ci_high": float(r["delta_c_ci_high"])}
    sides = {v["delta_c_ci_low"] > 0 for v in rows.values()}
    return {"analyses": rows,
            "unknown_cause_robustness": "insensitive" if len(sides) == 1 else "sensitive_uninterpretable"}
