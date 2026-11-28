"""Analysis stage of MUSIC protocol v2 (docs/music_protokol_v2.md, frozen 2026-11-24).

Pure functions on DataFrames; the runner is ``scripts/run_music_cohort.py --stage analyze``.
Order of operations (protocol sections 5, 7 and 13 clarification 3):

1. Eligibility steps 1-4 from the outcome-free manifest and the frozen processing QC.
2. NT-proBNP rule on that outcome-free cohort (``ntprobnp_rule``), before outcomes are merged.
3. Outcomes merged (``derive_music_outcomes``); inconsistent records excluded, > 1% stops.
4. Complete case on outcome, M0 covariates and the HRV panel; > 5% loss triggers MI (m = 20).
5. Primary M3 vs M1 (all-cause death), cardiac death main/S1/S2, D1, D2 (if applicable),
   exploratory SCD / PFD, descriptive HR for log(PFC) per SD.

Nothing here is tuned on the cohort; every choice is a protocol constant.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from .cohorts import PANELS, build_model_hierarchy, evaluate_cohort_hierarchy
from .mimic4wdb_analysis import fit_cox_model
from .music_protocol import (
    MAX_INCONSISTENT_FRAC,
    NTPROBNP_COVARIATE,
    OUTCOME_COLS,
    derive_music_outcomes,
    ntprobnp_rule,
)
from .shhs_protocol import assess_cvd_robustness, assess_primary
from .survival import evaluate_mi_sensitivity_cox

HRV_PANEL: tuple[str, ...] = (
    "mean_rr", "sdnn", "rmssd", "lf_hf_ratio", "ccm", "porta_pi", "guzik_gi", "sampen",
    "dfa_alpha1", "dc", "sf_lf", "pfc_rms_multi", "lhpac_robust_mi",
)
FOCUS = "pfc_rms_multi"
LOG_FOCUS = "log_pfc_rms_multi"
LINEAR_HRV = ("mean_rr", "sdnn", "rmssd", "lf_hf_ratio")
BINARY_COVARIATES = {"female", "nyha3", "ischemic", "diabetes", "beta_blocker", "amiodarone"}
MIN_WINDOWS = 2
TIME_COL = "time_days"
PRIMARY_EVENT = "event_death"
MI_TRIGGER_LOSS_FRAC = 0.05
N_IMPUTATIONS = 20
N_BOOT_DC = 1000
N_BOOT_HR = 2000
N_BOOT_MI = 500
EXPLORATORY_MIN_EVENTS = 10
SEED = 42


def outcome_free_cohort(manifest: pd.DataFrame, qc: pd.DataFrame, subjects: pd.DataFrame,
                        extra_features: tuple[str, ...] = ()) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    """Eligibility steps 1-4 (protocol section 5) without outcomes. Returns (cohort, flow)."""
    for name, df in (("manifest", manifest), ("qc", qc), ("subjects", subjects)):
        leaked = [c for c in df.columns if c in OUTCOME_COLS or c.startswith(("event_", "time_"))]
        if leaked:
            raise RuntimeError(f"{name} carries outcome columns before the merge: {leaked}")
    m = manifest.copy()
    m["subject_id"] = m["subject_id"].astype(str)
    steps: list[tuple[str, pd.Series]] = []
    ok = pd.Series(True, index=m.index)
    steps.append(("all_subjects", ok.copy()))
    ok &= (m["holter_available"] == 1) & m["has_record"].astype(bool)
    steps.append(("holter_available_and_record_present", ok.copy()))
    ok &= m["excl_rhythm"] == 0
    steps.append(("sinus_holter_rhythm", ok.copy()))
    ok &= m["excl_device"] == 0
    steps.append(("no_pacemaker_crt_unknown_device", ok.copy()))
    ok &= m["read_duration_sec"] > 0
    steps.append(("night_span_in_recording", ok.copy()))
    q = qc[["subject_id", "n_selected_windows", "ecg_channel"]].copy()
    q["subject_id"] = q["subject_id"].astype(str)
    if q["subject_id"].duplicated().any():
        raise ValueError("Duplicate subject_id in qc")
    m = m.merge(q.rename(columns={"ecg_channel": "lead_used"}), on="subject_id", how="left")
    ok &= m["n_selected_windows"].fillna(0).to_numpy() >= MIN_WINDOWS
    steps.append((f"min_{MIN_WINDOWS}_clean_night_windows", ok.copy()))
    flow = [{"step": s, "n": int(x.sum()), "mask": x.to_numpy()} for s, x in steps]

    s = subjects.copy()
    s["subject_id"] = s["subject_id"].astype(str)
    if s["subject_id"].duplicated().any():
        raise ValueError("Duplicate subject_id in subjects")
    feats = [*HRV_PANEL, *[c for c in extra_features if c not in HRV_PANEL]]
    missing_feat = [c for c in feats if c not in s.columns]
    if missing_feat:
        raise KeyError(f"HRV panel features missing: {missing_feat}")
    cohort = m[ok.to_numpy()].merge(s[["subject_id", *feats]], on="subject_id", how="left")
    return cohort.reset_index(drop=True), flow


def merge_outcomes(cohort: pd.DataFrame, outcome_raw: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Merge section-4 outcomes; exclude inconsistent / missing-outcome records (stop above 1%)."""
    out = derive_music_outcomes(outcome_raw)
    if out["subject_id"].duplicated().any():
        raise ValueError("Duplicate Patient ID in the outcome table")
    if cohort["subject_id"].duplicated().any():
        raise ValueError("Duplicate subject_id in the cohort")
    d = cohort.merge(out, on="subject_id", how="left", validate="one_to_one")
    d["cause_cell"] = d["cause_cell"].fillna("outcome_missing")
    cells = d["cause_cell"].value_counts().to_dict()
    n_incons = int((d["cause_cell"] == "inconsistent").sum())
    frac = n_incons / len(d) if len(d) else 0.0
    info = {"n_before_outcome_merge": int(len(d)), "cause_cells": {k: int(v) for k, v in cells.items()},
            "n_inconsistent": n_incons, "inconsistent_frac": frac,
            "n_outcome_missing": int((d["cause_cell"] == "outcome_missing").sum())}
    if frac > MAX_INCONSISTENT_FRAC:
        raise RuntimeError(f"Inconsistent outcome records {n_incons}/{len(d)} = {frac:.3%} exceed "
                           f"{MAX_INCONSISTENT_FRAC:.0%}; protocol v2 section 4 stopping rule")
    d = d[~d["cause_cell"].isin(["inconsistent", "outcome_missing"])].reset_index(drop=True)
    if not (np.isfinite(d[TIME_COL]).all() and (d[TIME_COL] > 0).all()):
        raise ValueError("Non-finite or non-positive follow-up time after the outcome merge")
    for c in ("event_death", "event_death_or_tx", "event_cardiac"):
        if not d[c].isin([0, 1]).all():
            raise ValueError(f"{c} is not 0/1 after the outcome merge")
    if ((d["event_cardiac"] == 1) & (d["event_death"] == 0)).any() or ((d["event_death"] == 1) & (d["event_death_or_tx"] == 0)).any():
        raise ValueError("Outcome indicators are not nested (cardiac ⊂ death ⊂ death or transplant)")
    info["n_time_zero_adjusted"] = int(d["time_zero_adjusted"].sum())
    info["n_exit_blank_read_as_survivor"] = int(d["exit_blank_read_as_survivor"].sum())
    tx = d[(d["event_death_or_tx"] == 1) & (d["event_death"] == 0)][TIME_COL]
    info["transplant_followup_days"] = {"n": int(len(tx)), "median": _f(tx.median()),
                                        "q1": _f(tx.quantile(0.25)), "q3": _f(tx.quantile(0.75)),
                                        "min": _f(tx.min()), "max": _f(tx.max())}
    return d, info


def _f(x: Any) -> float | None:
    return float(x) if pd.notna(x) else None


def complete_case(d: pd.DataFrame, covariates: list[str], event_col: str = PRIMARY_EVENT,
                  extra_features: tuple[str, ...] = ()) -> tuple[pd.DataFrame, dict[str, Any]]:
    need = [TIME_COL, event_col, *covariates, *HRV_PANEL, *[c for c in extra_features if c not in HRV_PANEL]]
    cc = d.dropna(subset=need).reset_index(drop=True)
    loss = 1.0 - len(cc) / len(d) if len(d) else 0.0
    per_col = {c: int(d[c].isna().sum()) for c in need if d[c].isna().any()}
    return cc, {"n_before": int(len(d)), "n_complete": int(len(cc)), "loss_frac": loss,
                "missing_by_column": per_col, "requires_mi": bool(loss > MI_TRIGGER_LOSS_FRAC)}


def _hier(df: pd.DataFrame, event: str, covs: list[str], n_boot: int,
          proposed: tuple[str, ...] | None = None) -> pd.DataFrame:
    res, _ = evaluate_cohort_hierarchy(df, outcome_col=event, covariates=covs, time_col=TIME_COL,
                                       n_boot=n_boot, seed=SEED, panel="protocol_v1",
                                       proposed_features=list(proposed) if proposed else None)
    if "n_events" not in res.columns:
        res.insert(0, "n_events", int(df[event].sum()))
    if "n" not in res.columns:
        res.insert(0, "n", int(len(df)))
    return res


def descriptive_hr(df: pd.DataFrame, covs: list[str], n_boot: int, focus: str = FOCUS) -> pd.DataFrame:
    """v2 section 9 / v3 section 7: log(focus) per SD adjusted for M0 (clinical + linear HRV);
    Wald + bootstrap CI.

    The log transform requires focus > 0 for every patient; a ValueError is raised otherwise.
    In MUSIC every patient median was positive (smallest OTIA 0.0037 bit), but OTIA can be
    exactly 0 (forward and reversed transition distributions equal), so reuse in another cohort
    needs a prespecified rule for zero values."""
    if (df[focus] <= 0).any():
        raise ValueError(f"{focus} must be > 0 for the log transform")
    log_focus = f"log_{focus}"
    x = df.copy()
    x[log_focus] = np.log(x[focus])
    cols = [*covs, *LINEAR_HRV, log_focus]
    return fit_cox_model(x, cols, TIME_COL, PRIMARY_EVENT, n_boot=n_boot, boot_terms=(log_focus,),
                         binary=BINARY_COVARIATES)


def run_music_analysis(manifest: pd.DataFrame, qc: pd.DataFrame, subjects: pd.DataFrame,
                       outcome_raw: pd.DataFrame, n_boot_dc: int = N_BOOT_DC, n_boot_hr: int = N_BOOT_HR,
                       n_imputations: int = N_IMPUTATIONS, n_boot_mi: int = N_BOOT_MI,
                       force_mi: bool = False) -> tuple[dict[str, pd.DataFrame], dict[str, Any]]:
    """Run every pre-specified analysis. Returns (tables, summary). ``force_mi`` is for testing."""
    cohort, flow_steps = outcome_free_cohort(manifest, qc, subjects)
    rule = ntprobnp_rule(cohort)  # outcome-blind (section 13, clarification 3)
    covs = list(rule["m0_covariates"])

    d, out_info = merge_outcomes(cohort, outcome_raw)
    cc, cc_info = complete_case(d, covs)

    # Flow table with event counts (computed after the merge; decisions above were outcome-free).
    ev = derive_music_outcomes(outcome_raw).set_index("subject_id")["event_death"]
    ids = manifest["subject_id"].astype(str).to_numpy()
    flow = [{"step": f["step"], "n": f["n"],
             "n_events": int(np.nansum(ev.reindex(ids[f["mask"]]).to_numpy()))} for f in flow_steps]
    flow.append({"step": "consistent_outcome", "n": int(len(d)), "n_events": int(d[PRIMARY_EVENT].sum())})
    flow.append({"step": "complete_case", "n": int(len(cc)), "n_events": int(cc[PRIMARY_EVENT].sum())})

    tables: dict[str, pd.DataFrame] = {"flow": pd.DataFrame(flow), "analysis_table": cc}
    lead = cohort["lead_used"].value_counts().rename_axis("lead").reset_index(name="n")
    tables["lead_used"] = lead

    prim = _hier(cc, PRIMARY_EVENT, covs, n_boot_dc)
    tables["primary"] = prim
    primary = assess_primary(prim)

    card = {"main": _hier(cc, "event_cardiac", covs, n_boot_dc),
            "s1": _hier(cc, "event_cardiac_s1", covs, n_boot_dc),
            "s2": _hier(cc[cc["cause_cell"] != "dead_unknown_cause"].reset_index(drop=True),
                        "event_cardiac", covs, n_boot_dc)}
    for k, v in card.items():
        tables[f"cardiac_{k}"] = v
    cardiac = assess_cvd_robustness(card)

    tables["d1_death_or_tx"] = _hier(cc, "event_death_or_tx", covs, n_boot_dc)
    d1 = assess_primary(tables["d1_death_or_tx"])

    d2: dict[str, Any] = {"run": False, "reason": "NT-proBNP already in M0"}
    if not rule["ntprobnp_in_m0"]:
        covs2 = [*covs, NTPROBNP_COVARIATE]
        cc2, cc2_info = complete_case(d, covs2)
        tables["d2_with_ntprobnp"] = _hier(cc2, PRIMARY_EVENT, covs2, n_boot_dc)
        d2 = {"run": True, **cc2_info, **assess_primary(tables["d2_with_ntprobnp"])}

    explo: dict[str, Any] = {}
    for name, evc in (("scd", "event_scd"), ("pfd", "event_pfd")):
        n_ev = int(cc[evc].sum())
        if n_ev >= EXPLORATORY_MIN_EVENTS:
            tables[f"exploratory_{name}"] = _hier(cc, evc, covs, n_boot_dc)
            r = tables[f"exploratory_{name}"].set_index("model").loc["M3_FullCombined"]
            explo[name] = {"run": True, "n_events": n_ev, "delta_c": float(r["delta_c"]),
                           "delta_c_ci_low": float(r["delta_c_ci_low"]), "delta_c_ci_high": float(r["delta_c_ci_high"])}
        else:
            explo[name] = {"run": False, "n_events": n_ev, "reason": f"< {EXPLORATORY_MIN_EVENTS} events"}

    tables["hr_log_pfc"] = descriptive_hr(cc, covs, n_boot_hr)

    mi: dict[str, Any] = {"run": False}
    if cc_info["requires_mi"] or force_mi:
        pre = d.dropna(subset=[TIME_COL, PRIMARY_EVENT]).reset_index(drop=True)
        sub, sets, pairs = build_model_hierarchy(pre, PRIMARY_EVENT, covs, PANELS["protocol_v1"])
        pooled, per_imp = evaluate_mi_sensitivity_cox(sub, sets, time_col=TIME_COL, event_col=PRIMARY_EVENT,
                                                      compare_pairs=pairs, n_imputations=n_imputations,
                                                      n_boot=n_boot_mi, seed=SEED)
        tables["mi_pooled"], tables["mi_per_imputation"] = pooled, per_imp
        mi = {"run": True, "forced": bool(force_mi and not cc_info["requires_mi"]), "n": int(len(pre))}

    hr_row = tables["hr_log_pfc"].set_index("term").loc[LOG_FOCUS]
    summary = {
        "protocol": "docs/music_protokol_v2.md (frozen 2026-11-24)",
        "ntprobnp_rule": rule, "outcomes": out_info, "complete_case": cc_info,
        "n_analysis": int(len(cc)), "n_events_death": int(cc[PRIMARY_EVENT].sum()),
        "primary_all_cause_death_M3_vs_M1": primary,
        "secondary_cardiac_death": cardiac,
        "d1_death_or_transplant": d1, "d2_ntprobnp": d2, "exploratory": explo,
        "descriptive_hr_log_pfc_per_sd": {k: _f(hr_row.get(k)) for k in
                                          ("hr", "hr_wald_low", "hr_wald_high", "hr_boot_low", "hr_boot_high", "ph_p")},
        "mi_sensitivity": mi,
    }
    return tables, summary


# ---------------------------------------------------------------------------
# Protocol v3 (docs/music_protokol_v3_otia.md, approved and frozen 2026-11-25).
# Same cohort, M1 base, folds and criterion as v2; the proposed index is OTIA and PFC enters no model.
# ---------------------------------------------------------------------------
V3_FOCUS = "otia_jsd"


def _m3_vs_m1(res: pd.DataFrame) -> dict[str, Any]:
    r = res.set_index("model").loc["M3_FullCombined"]
    return {"delta_c": float(r["delta_c"]), "delta_c_ci_low": float(r["delta_c_ci_low"]),
            "delta_c_ci_high": float(r["delta_c_ci_high"])}


def run_music_analysis_v3(manifest: pd.DataFrame, qc: pd.DataFrame, subjects: pd.DataFrame,
                          outcome_raw: pd.DataFrame, n_boot_dc: int = N_BOOT_DC, n_boot_hr: int = N_BOOT_HR,
                          n_imputations: int = N_IMPUTATIONS, n_boot_mi: int = N_BOOT_MI,
                          force_mi: bool = False) -> tuple[dict[str, pd.DataFrame], dict[str, Any]]:
    """Protocol v3 analyses (sections 6-7). In every hierarchy table ``M3_FullCombined`` is
    M1 + otia_jsd and ``M2_ClinLinProposed`` is M0 + otia_jsd; ``M2_Sensitivity`` (PFC + LH-PAC)
    is dropped because it is not part of protocol v3 (section 10)."""
    prop = (V3_FOCUS,)
    cohort, flow_steps = outcome_free_cohort(manifest, qc, subjects, extra_features=prop)
    rule = ntprobnp_rule(cohort)
    covs = list(rule["m0_covariates"])
    d, out_info = merge_outcomes(cohort, outcome_raw)
    cc, cc_info = complete_case(d, covs, extra_features=prop)

    ev = derive_music_outcomes(outcome_raw).set_index("subject_id")["event_death"]
    ids = manifest["subject_id"].astype(str).to_numpy()
    flow = [{"step": f["step"], "n": f["n"],
             "n_events": int(np.nansum(ev.reindex(ids[f["mask"]]).to_numpy()))} for f in flow_steps]
    flow.append({"step": "consistent_outcome", "n": int(len(d)), "n_events": int(d[PRIMARY_EVENT].sum())})
    flow.append({"step": "complete_case", "n": int(len(cc)), "n_events": int(cc[PRIMARY_EVENT].sum())})

    def hier(df: pd.DataFrame, event: str) -> pd.DataFrame:
        r = _hier(df, event, covs, n_boot_dc, proposed=prop)
        r = r[r["model"] != "M2_Sensitivity"].reset_index(drop=True)
        r.insert(1, "proposed", V3_FOCUS)
        return r

    tables: dict[str, pd.DataFrame] = {"flow": pd.DataFrame(flow), "analysis_table": cc}
    tables["primary"] = hier(cc, PRIMARY_EVENT)
    primary = assess_primary(tables["primary"])
    m2 = tables["primary"].set_index("model").loc["M2_ClinLinProposed"]
    m2_vs_m0 = {"delta_c": float(m2["delta_c"]), "delta_c_ci_low": float(m2["delta_c_ci_low"]),
                "delta_c_ci_high": float(m2["delta_c_ci_high"])}

    n_unknown = int((cc["cause_cell"] == "dead_unknown_cause").sum())
    tables["cardiac_main"] = hier(cc, "event_cardiac")
    cardiac: dict[str, Any] = {"main": _m3_vs_m1(tables["cardiac_main"]), "n_unknown_cause_deaths": n_unknown}
    if n_unknown == 0:
        cardiac["s1_s2"] = "identical to main (no deaths with unknown cause); not run"
    else:  # not expected (protocol v3 section 7); kept so the rule of v2 still applies
        tables["cardiac_s1"] = hier(cc, "event_cardiac_s1")
        tables["cardiac_s2"] = hier(cc[cc["cause_cell"] != "dead_unknown_cause"].reset_index(drop=True),
                                    "event_cardiac")
        cardiac.update(assess_cvd_robustness({"main": tables["cardiac_main"], "s1": tables["cardiac_s1"],
                                              "s2": tables["cardiac_s2"]}))

    tables["d1_death_or_tx"] = hier(cc, "event_death_or_tx")
    d1 = _m3_vs_m1(tables["d1_death_or_tx"])

    tables["hr_log_otia"] = descriptive_hr(cc, covs, n_boot_hr, focus=V3_FOCUS)

    mi: dict[str, Any] = {"run": False}
    if cc_info["requires_mi"] or force_mi:
        pre = d.dropna(subset=[TIME_COL, PRIMARY_EVENT]).reset_index(drop=True)
        sub, sets, pairs = build_model_hierarchy(pre, PRIMARY_EVENT, covs, PANELS["protocol_v1"],
                                                 proposed_features=list(prop))
        sets = {k: v for k, v in sets.items() if k != "M2_Sensitivity"}
        pairs = [p for p in pairs if "M2_Sensitivity" not in p]
        pooled, per_imp = evaluate_mi_sensitivity_cox(sub, sets, time_col=TIME_COL, event_col=PRIMARY_EVENT,
                                                      compare_pairs=pairs, n_imputations=n_imputations,
                                                      n_boot=n_boot_mi, seed=SEED)
        tables["mi_pooled"], tables["mi_per_imputation"] = pooled, per_imp
        mi = {"run": True, "forced": bool(force_mi and not cc_info["requires_mi"]), "n": int(len(pre))}

    hr_row = tables["hr_log_otia"].set_index("term").loc[f"log_{V3_FOCUS}"]
    summary = {
        "protocol": "docs/music_protokol_v3_otia.md (frozen 2026-11-25)",
        "proposed_index": V3_FOCUS,
        "ntprobnp_rule": rule, "outcomes": out_info, "complete_case": cc_info,
        "n_analysis": int(len(cc)), "n_events_death": int(cc[PRIMARY_EVENT].sum()),
        "primary_all_cause_death_M3_OTIA_vs_M1": primary,
        "descriptive_M2_OTIA_vs_M0": m2_vs_m0,
        "secondary_cardiac_death": cardiac,
        "d1_death_or_transplant": d1,
        "descriptive_hr_log_otia_per_sd": {k: _f(hr_row.get(k)) for k in
                                           ("hr", "hr_wald_low", "hr_wald_high", "hr_boot_low", "hr_boot_high", "ph_p")},
        "mi_sensitivity": mi,
    }
    return tables, summary
