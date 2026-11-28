"""MUSIC protocol v2 (docs/music_protokol_v2.md, approved and frozen 2026-11-24).

Column names and codes follow ``subject-info.csv`` / ``subject-info_codes.csv`` of MUSIC v1.0.1
(PhysioNet, read 2026-11-24). The manifest stage never loads the outcome columns
(``OUTCOME_COLS``); outcomes are derived only in the analysis stage by ``derive_music_outcomes``.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ID_COL = "Patient ID"
FOLLOWUP_COL = "Follow-up period from enrollment (days)"
EXIT_COL = "Exit of the study"
CAUSE_COL = "Cause of death"
OUTCOME_COLS: tuple[str, ...] = (FOLLOWUP_COL, "days_4years", EXIT_COL, CAUSE_COL)

HOLTER_AVAILABLE_COL = "Holter available"
HOLTER_ONSET_COL = "Holter onset (hh:mm:ss)"
HOLTER_RHYTHM_COL = "Holter rhythm"
DEVICE_COL = "Prior implantable device"
EXCLUDED_DEVICE_CODES = {1, 2, 3, 4, 6, 8}  # pacemaker I-III, CRT-I, unknown device, CRT-II (ICD = 5 kept)

NIGHT_START_SEC = 0.0  # 00:00
NIGHT_END_SEC = 6.0 * 3600.0  # 06:00
DAY_SEC = 86400.0
LEADS = "X|Y|Z"
NTPROBNP_MAX_MISSING_FRAC = 0.10
MAX_INCONSISTENT_FRAC = 0.01

# M0 clinical covariates of protocol v2 section 7 (log_ntprobnp is conditional, see ntprobnp_rule).
CORE_COVARIATES: tuple[str, ...] = (
    "age", "female", "nyha3", "lvef", "ischemic", "diabetes", "log_creatinine", "sodium",
    "beta_blocker", "amiodarone",
)
NTPROBNP_COVARIATE = "log_ntprobnp"

_RAW_COVARIATE_COLS = {
    "Age": "age",
    "Gender (male=1)": "gender_male",
    "NYHA class": "nyha",
    "LVEF (%)": "lvef_raw",
    "HF etiology - Diagnosis": "etiology",
    "Diabetes (yes=1)": "diabetes_raw",
    "Creatinine (?mol/L)": "creatinine",
    "Sodium (mEq/L)": "sodium_raw",
    "Betablockers (yes=1)": "bb_raw",
    "Amiodarone (yes=1)": "amio_raw",
    "Pro-BNP (ng/L)": "ntprobnp",
}


# Frozen documents (protocols and post hoc definitions) are digested without the post-run Turkish log section that
# may be appended later ("\n---\n\n## ... kaydı"). Single implementation shared by every runner that checks a digest.
FROZEN_LOG_RE = re.compile(rb"\n---\n\n## [^\n]*kayd\xc4\xb1")


def frozen_part(p: str | Path) -> bytes:
    """Document bytes as frozen: everything before the appended post-run log section (whole file if absent)."""
    b = Path(p).read_bytes()
    m = FROZEN_LOG_RE.search(b)
    return b if m is None else b[:m.start()]


def _check_codes(s: pd.Series, allowed: set[float], name: str) -> None:
    bad = set(pd.unique(pd.to_numeric(s, errors="coerce").dropna())) - allowed
    if bad:
        raise ValueError(f"{name}: unexpected codes {sorted(bad)} (allowed {sorted(allowed)})")


def _norm_col(name: str) -> str:
    """Collapse runs of whitespace; the raw header has e.g. ``'Holter  rhythm '``."""
    return " ".join(str(name).split())


def read_subject_info_without_outcomes(csv_path: str | Path) -> pd.DataFrame:
    """Read ``subject-info.csv`` while never loading the outcome columns.

    Column names are whitespace-normalised (``_norm_col``) before outcome filtering.
    """
    path = Path(csv_path)
    last_err: Exception | None = None
    for enc in ("utf-8", "latin-1"):
        try:
            header = pd.read_csv(path, sep=";", nrows=0, encoding=enc).columns
            keep = [c for c in header if _norm_col(c) not in OUTCOME_COLS]
            df = pd.read_csv(path, sep=";", usecols=keep, encoding=enc, dtype=str)
            break
        except UnicodeDecodeError as e:  # pragma: no cover - depends on file encoding
            last_err = e
    else:  # pragma: no cover
        raise ValueError(f"Cannot decode {path}") from last_err
    df.columns = [_norm_col(c) for c in df.columns]
    leaked = [c for c in df.columns if c in OUTCOME_COLS]
    if leaked:
        raise RuntimeError(f"Outcome columns loaded at the manifest stage: {leaked}")
    return df


def read_subject_outcomes(csv_path: str | Path) -> pd.DataFrame:
    """Analysis stage only: ``Patient ID`` and the section-4 outcome columns (names normalised)."""
    path = Path(csv_path)
    last_err: Exception | None = None
    for enc in ("utf-8", "latin-1"):
        try:
            header = pd.read_csv(path, sep=";", nrows=0, encoding=enc).columns
            keep = [c for c in header if _norm_col(c) in (ID_COL, *OUTCOME_COLS)]
            df = pd.read_csv(path, sep=";", usecols=keep, encoding=enc, dtype=str)
            break
        except UnicodeDecodeError as e:  # pragma: no cover - depends on file encoding
            last_err = e
    else:  # pragma: no cover
        raise ValueError(f"Cannot decode {path}") from last_err
    df.columns = [_norm_col(c) for c in df.columns]
    missing = [c for c in (ID_COL, *OUTCOME_COLS) if c not in df.columns]
    if missing:
        raise KeyError(f"Outcome columns not found: {missing}")
    return df


def _num(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s.astype(str).str.strip().str.replace(",", ".", regex=False).replace({"": np.nan}),
                         errors="coerce")


def parse_onset_sec(value: Any) -> float:
    """``hh:mm:ss`` (or ``hh:mm``) clock time -> seconds after midnight; NaN if unparsable."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return float("nan")
    parts = str(value).strip().strip("'\"").strip().split(":")  # raw CSV wraps times in quotes, e.g. "'9:05:30'"
    try:
        nums = [float(p) for p in parts]
    except ValueError:
        return float("nan")
    if len(nums) == 2:
        nums.append(0.0)
    if len(nums) != 3:
        return float("nan")
    h, m, sec = nums
    if not (0 <= h < 24 and 0 <= m < 60 and 0 <= sec < 60):
        return float("nan")
    return h * 3600.0 + m * 60.0 + sec


def night_window(onset_sec: float, record_sec: float) -> tuple[float, float]:
    """(read_start_sec, read_duration_sec) of the first 00:00-06:00 span inside the recording.

    Partial coverage is allowed (protocol v2 section 6). Returns (nan, 0.0) when the recording
    does not reach any part of the night span or the onset is unknown.
    """
    if not np.isfinite(onset_sec) or not np.isfinite(record_sec) or record_sec <= 0:
        return float("nan"), 0.0
    if onset_sec < NIGHT_END_SEC:  # recording starts during the night span
        start, end = 0.0, NIGHT_END_SEC - onset_sec
    else:
        start = DAY_SEC - onset_sec + NIGHT_START_SEC
        end = start + (NIGHT_END_SEC - NIGHT_START_SEC)
    end = min(end, record_sec)
    if end <= start:
        return float("nan"), 0.0
    return start, end - start


def record_prefix_for_id(music_dir: Path, patient_id: str) -> Path:
    """Holter record path for a ``Patient ID`` (``P0001`` style; numeric IDs are zero-padded)."""
    pid = str(patient_id).strip()
    name = pid if pid.upper().startswith("P") else f"P{int(float(pid)):04d}"
    return music_dir / "Holter_ECG" / name


def derive_covariates(info: pd.DataFrame) -> pd.DataFrame:
    """Protocol v2 section 7 covariates and section 5 eligibility flags (no outcomes)."""
    missing = [c for c in (ID_COL, HOLTER_AVAILABLE_COL, HOLTER_ONSET_COL, HOLTER_RHYTHM_COL, DEVICE_COL,
                           *_RAW_COVARIATE_COLS) if c not in info.columns]
    if missing:
        raise KeyError(f"Missing MUSIC columns: {missing}")
    d = pd.DataFrame({"subject_id": info[ID_COL].astype(str).str.strip()})
    if d["subject_id"].duplicated().any():
        raise ValueError("Duplicate Patient ID")
    raw = {v: _num(info[k]) for k, v in _RAW_COVARIATE_COLS.items()}
    hav, rhy, dev = _num(info[HOLTER_AVAILABLE_COL]), _num(info[HOLTER_RHYTHM_COL]), _num(info[DEVICE_COL])
    _check_codes(hav, {0, 1}, HOLTER_AVAILABLE_COL)
    _check_codes(rhy, {0, 1, 2, 3, 4}, HOLTER_RHYTHM_COL)  # 4 is undocumented in subject-info_codes.csv; excluded by the ≠ 0 rule (§13)
    _check_codes(dev, {0, 1, 2, 3, 4, 5, 6, 8}, DEVICE_COL)
    _check_codes(raw["gender_male"], {0, 1}, "Gender (male=1)")
    _check_codes(raw["nyha"], {2, 3}, "NYHA class")
    _check_codes(raw["etiology"], set(range(1, 10)), "HF etiology - Diagnosis")
    for k in ("diabetes_raw", "bb_raw", "amio_raw"):
        _check_codes(raw[k], {0, 1}, k)
    for k in ("creatinine", "ntprobnp"):
        if (raw[k].dropna() <= 0).any():
            raise ValueError(f"{k}: non-positive values cannot be log-transformed")

    def flag(s: pd.Series, cond: pd.Series) -> np.ndarray:
        return np.where(s.isna(), np.nan, cond.astype(float))

    d["holter_available"] = hav.to_numpy()
    d["holter_onset_sec"] = info[HOLTER_ONSET_COL].map(parse_onset_sec).to_numpy()
    d["holter_rhythm"] = rhy.to_numpy()
    d["prior_device"] = dev.to_numpy()
    d["excl_rhythm"] = flag(rhy, rhy != 0)
    d["excl_device"] = flag(dev, dev.isin(EXCLUDED_DEVICE_CODES))
    d["age"] = raw["age"].to_numpy()
    d["female"] = flag(raw["gender_male"], raw["gender_male"] == 0)
    d["nyha3"] = flag(raw["nyha"], raw["nyha"] == 3)
    d["lvef"] = raw["lvef_raw"].to_numpy()
    d["ischemic"] = flag(raw["etiology"], raw["etiology"].isin({2, 6}))
    d["diabetes"] = raw["diabetes_raw"].to_numpy()
    d["log_creatinine"] = np.log(raw["creatinine"]).to_numpy()
    d["sodium"] = raw["sodium_raw"].to_numpy()
    d["beta_blocker"] = raw["bb_raw"].to_numpy()
    d["amiodarone"] = raw["amio_raw"].to_numpy()
    d[NTPROBNP_COVARIATE] = np.log(raw["ntprobnp"]).to_numpy()
    return d


def ntprobnp_rule(cohort: pd.DataFrame) -> dict[str, Any]:
    """Section 7: NT-proBNP enters M0 iff its missing fraction in the cohort is <= 10%.

    Must be called on an outcome-free table, before outcomes are merged.
    """
    leaked = [c for c in cohort.columns if c in OUTCOME_COLS or c.startswith("event_") or c.startswith("time_")]
    if leaked:
        raise RuntimeError(f"ntprobnp_rule must run outcome-blind; found {leaked}")
    frac = float(cohort[NTPROBNP_COVARIATE].isna().mean()) if len(cohort) else float("nan")
    include = bool(np.isfinite(frac) and frac <= NTPROBNP_MAX_MISSING_FRAC)
    covs = [*CORE_COVARIATES, NTPROBNP_COVARIATE] if include else list(CORE_COVARIATES)
    return {"n": int(len(cohort)), "ntprobnp_missing_frac": frac, "ntprobnp_in_m0": include, "m0_covariates": covs}


def derive_music_outcomes(df: pd.DataFrame) -> pd.DataFrame:
    """Protocol v2 section 4 outcomes (analysis stage only).

    Primary: all-cause death (``Exit`` = 3); transplant (2), loss to follow-up (1) and survivors (0)
    censored at the follow-up time. D1: death or transplant. Secondary: cardiac death
    (``Cause`` in {3, 6, 7}) with non-cardiac death censored; deaths with missing cause are
    ``cause_cell == "dead_unknown_cause"`` (main: censored; S1: event; S2: excluded).
    Inconsistent rows (death with cause 0, or non-death with a death cause) get NaN outcomes.
    A follow-up time of exactly 0 days is set to 0.5 day and flagged.
    """
    for c in (ID_COL, FOLLOWUP_COL, EXIT_COL, CAUSE_COL):
        if c not in df.columns:
            raise KeyError(f"Missing outcome column {c!r}")
    ex, cause, t = _num(df[EXIT_COL]), _num(df[CAUSE_COL]), _num(df[FOLLOWUP_COL])
    # MUSIC v1.0.1 leaves ``Exit`` blank for survivors (blank <=> Cause = 0; 695 rows = the
    # documented survivor count). A blank Exit with Cause = 0 is read as 0 (survivor); a blank
    # Exit with any other or missing cause stays missing (protocol v2 section 13.4).
    exit_blank_survivor = ex.isna() & (cause == 0)
    ex = ex.where(~exit_blank_survivor, 0.0)
    _check_codes(ex, {0, 1, 2, 3}, EXIT_COL)
    _check_codes(cause, {0, 1, 3, 6, 7}, CAUSE_COL)
    if (t.dropna() < 0).any():
        raise ValueError("Negative follow-up time")
    dead = ex == 3
    inconsistent = (dead & (cause == 0)) | (~dead & ex.notna() & cause.notna() & (cause != 0))
    cell = np.select(
        [ex.isna() | t.isna(), inconsistent, dead & cause.isin({3, 6, 7}), dead & (cause == 1),
         dead & cause.isna(), ~dead],
        ["outcome_missing", "inconsistent", "dead_cardiac", "dead_noncardiac", "dead_unknown_cause", "not_dead"],
        default="outcome_missing",
    )
    ok = ~np.isin(cell, ["inconsistent", "outcome_missing"])
    tt = t.to_numpy(dtype=float)
    zero = ok & (tt == 0)
    tt = np.where(zero, 0.5, tt)
    out = pd.DataFrame({"subject_id": df[ID_COL].astype(str).str.strip(), "cause_cell": cell})
    out["time_days"] = np.where(ok, tt, np.nan)
    out["time_zero_adjusted"] = zero
    out["exit_blank_read_as_survivor"] = exit_blank_survivor.to_numpy()
    out["event_death"] = np.where(ok, dead.astype(float), np.nan)
    out["event_death_or_tx"] = np.where(ok, ex.isin({2, 3}).astype(float), np.nan)
    out["event_cardiac"] = np.where(ok, (cell == "dead_cardiac").astype(float), np.nan)
    out["event_cardiac_s1"] = np.where(ok, np.isin(cell, ["dead_cardiac", "dead_unknown_cause"]).astype(float), np.nan)
    out["event_scd"] = np.where(ok, (dead & (cause == 3)).astype(float), np.nan)
    out["event_pfd"] = np.where(ok, (dead & cause.isin({6, 7})).astype(float), np.nan)
    return out
