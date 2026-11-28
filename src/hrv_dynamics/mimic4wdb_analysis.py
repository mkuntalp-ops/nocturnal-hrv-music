"""Analysis stage of the mimic4wdb x MIMIC-IV exploratory plan (docs/mimic4wdb_kesif_plani.md v1.0).

Pure functions on DataFrames (tested on synthetic data in tests/test_mimic4wdb_analysis.py).
The plan's choices are encoded as constants; nothing here is tuned on the cohort.

Outcome definition (plan section 5): landmark = ICU intime + 24 h; death time from the index
admission's ``deathtime`` when available (hour resolution), otherwise from ``patients.dod``
(day resolution: dod date - landmark date). Times <= 0 are set to 0.5 day. Subjects dead at the
landmark are excluded (section 4, step 3). Administrative censoring at the horizon.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats as st

from .survival import evaluate_nested_cv_cox, fit_cox_wald, schoenfeld_ph_test

FOCUS = "pfc_rms_multi"
COMPARATORS = ("mean_rr", "sdnn", "rmssd")
DESCRIPTIVE_ONLY = ("ccm", "porta_pi", "guzik_gi", "sampen", "dfa_alpha1", "dc", "sf_lf", "lhpac_robust_mi")
MODELS: dict[str, list[str]] = {
    "A": ["age", "female", FOCUS],
    "B": ["age", "female", FOCUS, "sdnn", "mean_rr"],
    "Comparator": ["age", "female", "sdnn"],
}
DELTA_C_SETS: dict[str, list[str]] = {
    "base": ["age", "female"],
    "base+pfc": ["age", "female", FOCUS],
    "conv": ["age", "female", "sdnn", "mean_rr"],
    "conv+pfc": ["age", "female", "sdnn", "mean_rr", FOCUS],
}
DELTA_C_PAIRS = [("base+pfc", "base"), ("conv+pfc", "conv")]
BINARY = {"female"}
PRIMARY_HORIZON_D = 365.0
SECONDARY_HORIZON_D = 30.0
MIN_WINDOWS = 2
EARLY_LAG_H = 6.0
EARLY_MIN_N, EARLY_MIN_EVENTS = 60, 15
N_BOOT_HR = 2000
N_BOOT_DC = 1000

# Small-cell suppression for published aggregate outputs (added 2026-11-28 before making the repository public).
# Counts of patients, records, events or windows from 1 to SMALL_CELL_MAX are shown as SMALL_CELL_LABEL; 0 is kept.
SMALL_CELL_MAX = 10
SMALL_CELL_LABEL = "<11"
COUNT_COLUMNS = ("n", "n_events", "n_subjects", "n_windows", "n_dead_before_landmark", "n_events_1y",
                 "n_events_30d", "n_in_hospital_deaths", "n_abs_diff_gt5")


def suppress_small_counts(df: pd.DataFrame, columns: tuple[str, ...] = COUNT_COLUMNS) -> pd.DataFrame:
    """Return a copy in which count cells from 1 to SMALL_CELL_MAX in ``columns`` read SMALL_CELL_LABEL.

    Columns not present are ignored; already-suppressed cells and non-numeric cells are left unchanged.
    Counted columns that contain a suppressed cell become text; other columns keep their dtype.
    """
    out = df.copy()
    for c in columns:
        if c not in out.columns:
            continue
        v = pd.to_numeric(out[c], errors="coerce")
        small = (v >= 1) & (v <= SMALL_CELL_MAX)
        if small.any():
            col = out[c].astype(object)
            whole = v.notna() & (v == v.round())
            col[whole] = v[whole].astype("int64").astype(object)
            col[small] = SMALL_CELL_LABEL
            out[c] = col
    return out


def derive_outcomes(df: pd.DataFrame) -> pd.DataFrame:
    """Add alive_at_landmark, death_t_days, event/time for 365 d and 30 d.

    Requires ``landmark_time``, ``deathtime`` (index admission, may be NaT) and ``dod`` (may be NaT).
    """
    d = df.copy()
    lm = pd.to_datetime(d["landmark_time"])
    dt = pd.to_datetime(d["deathtime"])
    dod = pd.to_datetime(d["dod"])
    has_dt = dt.notna()
    has_dod = dod.notna()
    t = pd.Series(np.nan, index=d.index)
    t[has_dt] = (dt[has_dt] - lm[has_dt]).dt.total_seconds() / 86400.0
    use_dod = ~has_dt & has_dod
    t[use_dod] = (dod[use_dod].dt.normalize() - lm[use_dod].dt.normalize()).dt.days.astype(float)
    died = has_dt | has_dod
    alive = pd.Series(True, index=d.index)
    alive[has_dt] = dt[has_dt] > lm[has_dt]
    alive[use_dod] = dod[use_dod].dt.normalize() >= lm[use_dod].dt.normalize()
    d["alive_at_landmark"] = alive
    d["death_time_adjusted"] = died & alive & (t <= 0)
    t = t.where(~(died & alive & (t <= 0)), 0.5)
    d["death_t_days"] = t.where(died)
    for tag, h in (("1y", PRIMARY_HORIZON_D), ("30d", SECONDARY_HORIZON_D)):
        ev = died & (d["death_t_days"] <= h)
        d[f"event_{tag}"] = ev.astype(int)
        d[f"time_{tag}"] = np.where(ev, d["death_t_days"], h)
    return d


def cohort_flow(d: pd.DataFrame, apply_rhythm_exclusion: bool = True) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Plan section 4 flow on the processed cohort. Returns (analysis cohort, flow table)."""
    rows: list[dict[str, Any]] = []

    def add(step: str, x: pd.DataFrame) -> None:
        a = x[x["alive_at_landmark"]]
        rows.append({"step": step, "n": len(x), "n_dead_before_landmark": int((~x["alive_at_landmark"]).sum()),
                     "n_events_1y": int(a["event_1y"].sum()), "n_events_30d": int(a["event_30d"].sum()),
                     "n_in_hospital_deaths": int(a["hospital_expire_flag"].fillna(0).sum())})

    x = d.copy()
    add("manifest_starts_within_24h", x)
    x = x[x["n_selected_windows"] >= MIN_WINDOWS]
    add(f"ge_{MIN_WINDOWS}_windows", x)
    x = x[x["alive_at_landmark"]]
    add("alive_at_landmark", x)
    if apply_rhythm_exclusion:
        x = x[(x["excl_af"] == 0) & (x["excl_device"] == 0)]
        add("exclude_af_flutter_or_device", x)
    need = ["age", "female", FOCUS, *COMPARATORS, "time_1y", "event_1y"]
    x = x.dropna(subset=need)
    add("complete_case", x)
    return x.reset_index(drop=True), pd.DataFrame(rows)


def _standardise(df: pd.DataFrame, cols: list[str], binary: set[str] | None = None
                 ) -> tuple[np.ndarray, dict[str, tuple[float, float]]]:
    binary = BINARY if binary is None else binary
    scale: dict[str, tuple[float, float]] = {}
    out = np.empty((len(df), len(cols)))
    for j, c in enumerate(cols):
        v = df[c].to_numpy(dtype=float)
        if c in binary:
            scale[c] = (0.0, 1.0)
        else:
            sd = float(np.std(v, ddof=1))
            if not np.isfinite(sd) or sd == 0:
                raise ValueError(f"{c}: zero or undefined SD")
            scale[c] = (float(np.mean(v)), sd)
        mu, sd = scale[c]
        out[:, j] = (v - mu) / sd
    return out, scale


def fit_cox_model(
    df: pd.DataFrame, cols: list[str], time_col: str, event_col: str,
    n_boot: int = N_BOOT_HR, seed: int = 20261124, boot_terms: tuple[str, ...] = (FOCUS,),
    binary: set[str] | None = None,
) -> pd.DataFrame:
    """Unpenalised Cox: HR per SD (binary terms: per unit) with Wald CI, Schoenfeld PH diagnostics,
    and subject-level percentile bootstrap CI for ``boot_terms`` (scaling fixed to the full cohort).
    ``binary`` lists terms kept on their 0/1 scale (default: this module's ``BINARY``).
    """
    X, scale = _standardise(df, cols, binary)
    t = df[time_col].to_numpy(dtype=float)
    e = df[event_col].to_numpy().astype(bool)
    fit = fit_cox_wald(X, t, e)
    ph = schoenfeld_ph_test(fit, t)
    z = st.norm.ppf(0.975)
    boot = {c: [] for c in boot_terms if c in cols}
    n_fail = 0
    if n_boot and boot:
        rng = np.random.default_rng(seed)
        for _ in range(n_boot):
            idx = rng.integers(0, len(df), len(df))
            if e[idx].sum() < 2:
                n_fail += 1
                continue
            try:
                fb = fit_cox_wald(X[idx], t[idx], e[idx])
            except ValueError:
                n_fail += 1
                continue
            if not fb["converged"]:
                n_fail += 1
                continue
            for c in boot:
                boot[c].append(fb["beta"][cols.index(c)])
    rows = []
    for j, c in enumerate(cols):
        b, se = float(fit["beta"][j]), float(fit["se"][j])
        r = {"term": c, "scale_sd": scale[c][1], "beta": b, "se": se, "hr": np.exp(b),
             "hr_wald_low": np.exp(b - z * se), "hr_wald_high": np.exp(b + z * se),
             "ph_rho": float(ph.loc[ph.term_index == j, "rho"].iloc[0]),
             "ph_chi2": float(ph.loc[ph.term_index == j, "chi2"].iloc[0]),
             "ph_p": float(ph.loc[ph.term_index == j, "p"].iloc[0])}
        if c in boot and boot[c]:
            r["hr_boot_low"], r["hr_boot_high"] = np.exp(np.percentile(boot[c], [2.5, 97.5]))
            r["n_boot_ok"] = len(boot[c])
        rows.append(r)
    g = ph[ph.term_index == -1].iloc[0]
    rows.append({"term": "_global_ph", "ph_chi2": float(g["chi2"]), "ph_p": float(g["p"])})
    out = pd.DataFrame(rows)
    out.insert(0, "n", len(df))
    out.insert(1, "n_events", int(e.sum()))
    out.insert(2, "events_per_term", e.sum() / len(cols))
    out["converged"] = bool(fit["converged"])
    out["n_boot_failed"] = n_fail
    return out


def spearman_boot(df: pd.DataFrame, a: str, b: str, n_boot: int = N_BOOT_HR, seed: int = 7) -> dict[str, float]:
    x, y = df[a].to_numpy(float), df[b].to_numpy(float)
    rho = float(st.spearmanr(x, y).statistic)
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(n_boot):
        i = rng.integers(0, x.size, x.size)
        r = st.spearmanr(x[i], y[i]).statistic
        if np.isfinite(r):
            bs.append(r)
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return {"x": a, "y": b, "n": int(x.size), "rho": rho, "ci_low": float(lo), "ci_high": float(hi)}


def describe(df: pd.DataFrame, cols: list[str], label: str) -> pd.DataFrame:
    rows = []
    for c in cols:
        v = df[c].astype(float)
        rows.append({"cohort": label, "metric": c, "n": int(v.notna().sum()), "median": v.median(),
                     "q1": v.quantile(0.25), "q3": v.quantile(0.75)})
    return pd.DataFrame(rows)


def run_models(df: pd.DataFrame, label: str, models: dict[str, list[str]], time_col: str, event_col: str,
               n_boot: int) -> pd.DataFrame:
    parts = []
    for name, cols in models.items():
        r = fit_cox_model(df, cols, time_col, event_col, n_boot=n_boot)
        r.insert(0, "model", name)
        r.insert(0, "analysis", label)
        parts.append(r)
    return pd.concat(parts, ignore_index=True)


def run_delta_c(df: pd.DataFrame, n_boot: int = N_BOOT_DC) -> pd.DataFrame:
    res, _ = evaluate_nested_cv_cox(df, DELTA_C_SETS, time_col="time_1y", event_col="event_1y",
                                    compare_pairs=DELTA_C_PAIRS, n_splits=5, n_boot=n_boot, seed=42)
    res = res.drop(columns=[c for c in ("delta_c_p",) if c in res.columns])  # plan 7.3: no p-values
    if "n_events" not in res.columns:
        res.insert(0, "n_events", int(df["event_1y"].sum()))
    if "n" not in res.columns:
        res.insert(0, "n", len(df))
    return res


def run_all(d_full: pd.DataFrame, n_boot_hr: int = N_BOOT_HR, n_boot_dc: int = N_BOOT_DC) -> dict[str, pd.DataFrame]:
    """Primary analyses (sections 7.1-7.3) and pre-specified sensitivity analyses (7.4)."""
    out: dict[str, pd.DataFrame] = {}
    prim, flow = cohort_flow(d_full, apply_rhythm_exclusion=True)
    nox, flow_nox = cohort_flow(d_full, apply_rhythm_exclusion=False)
    flow.insert(0, "cohort", "primary")
    flow_nox.insert(0, "cohort", "sens1_no_rhythm_exclusion")
    out["flow"] = pd.concat([flow, flow_nox], ignore_index=True)
    out["analysis_table"] = prim

    metrics = [FOCUS, *COMPARATORS, *[c for c in DESCRIPTIVE_ONLY if c in prim.columns]]
    out["descriptives"] = describe(prim, ["age", *metrics], "mimic4wdb_primary")
    out["correlations"] = pd.DataFrame([spearman_boot(prim, FOCUS, c) for c in ("sdnn", "rmssd", "mean_rr", "age")])
    out["cox"] = run_models(prim, "primary_1y", MODELS, "time_1y", "event_1y", n_boot_hr)
    out["delta_c"] = run_delta_c(prim, n_boot_dc)

    sens = [run_models(nox, "sens1_no_rhythm_exclusion_1y", MODELS, "time_1y", "event_1y", n_boot_hr),
            run_models(prim, "sens2_30d", {"A": MODELS["A"]}, "time_30d", "event_30d", n_boot_hr)]
    early = prim[prim["lag_h"] <= EARLY_LAG_H]
    n_ev = int(early["event_1y"].sum())
    if len(early) >= EARLY_MIN_N and n_ev >= EARLY_MIN_EVENTS:
        sens.append(run_models(early, "sens3_lag_le_6h_1y", MODELS, "time_1y", "event_1y", n_boot_hr))
    else:
        sens.append(pd.DataFrame([{"analysis": "sens3_lag_le_6h_1y", "model": "not_run", "n": len(early),
                                   "n_events": n_ev, "term": f"requires n>={EARLY_MIN_N} and events>={EARLY_MIN_EVENTS}"}]))
    out["sensitivity"] = pd.concat(sens, ignore_index=True)
    return out
