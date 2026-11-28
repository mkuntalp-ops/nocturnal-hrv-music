"""MUSIC protocol v2 (docs/music_protokol_v2.md): night window, outcome-blind reading, coding, lead fallback."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import wfdb

from hrv_dynamics.cohorts import process_wfdb_cohort
from hrv_dynamics.music_protocol import (
    CORE_COVARIATES,
    NTPROBNP_COVARIATE,
    OUTCOME_COLS,
    derive_covariates,
    derive_music_outcomes,
    night_window,
    ntprobnp_rule,
    parse_onset_sec,
    read_subject_info_without_outcomes,
)
from tests.test_mimic4wdb_reader import _render_ecg

H = 3600.0


def test_parse_onset_and_night_window() -> None:
    assert parse_onset_sec("10:15:30") == 10 * H + 15 * 60 + 30
    assert parse_onset_sec("09:05") == 9 * H + 5 * 60
    assert np.isnan(parse_onset_sec("25:00:00")) and np.isnan(parse_onset_sec(None)) and np.isnan(parse_onset_sec("x"))
    assert night_window(10 * H, 24 * H) == (14 * H, 6 * H)  # 10:00 start -> midnight after 14 h
    assert night_window(22.5 * H, 23 * H) == (1.5 * H, 6 * H)
    assert night_window(2 * H, 24 * H) == (0.0, 4 * H)  # starts inside the night span
    assert night_window(10 * H, 15 * H) == (14 * H, 1 * H)  # partial coverage
    s, dur = night_window(10 * H, 12 * H)  # ends before midnight
    assert np.isnan(s) and dur == 0.0
    s, dur = night_window(float("nan"), 24 * H)
    assert np.isnan(s) and dur == 0.0


def _info(n: int = 6) -> pd.DataFrame:
    base = {
        "Patient ID": [f"P{i:04d}" for i in range(1, n + 1)],
        "Follow-up period from enrollment (days)": [100, 200, 300, 400, 500, 600][:n],
        "days_4years": [1] * n,
        "Exit of the study": [3, 0, 2, 1, 3, 0][:n],
        "Cause of death": [3, 0, 0, 0, 1, 0][:n],
        "Age": [70, 65, 58, 80, 72, 61][:n],
        "Gender (male=1)": [1, 0, 1, 1, 0, 1][:n],
        "NYHA class": [2, 3, 2, 3, 2, 2][:n],
        "LVEF (%)": ["35", "40,5", "25", "", "50", "30"][:n],
        "HF etiology - Diagnosis": [1, 2, 6, 9, 3, 2][:n],
        "Diabetes (yes=1)": [0, 1, 0, 1, 0, 0][:n],
        "Creatinine (?mol/L)": [90, 110, 150, 80, 100, 95][:n],
        "Sodium (mEq/L)": [140, 138, 135, 141, 139, 137][:n],
        "Betablockers (yes=1)": [1, 1, 0, 1, 1, 0][:n],
        "Amiodarone (yes=1)": [0, 0, 1, 0, 0, 0][:n],
        "Pro-BNP (ng/L)": [500, np.nan, 1200, 300, 800, 950][:n],
        "Holter available": [1, 1, 1, 1, 0, 1][:n],
        "Holter onset (hh:mm:ss)": ["10:00:00", "11:30:00", "", "09:15:00", "10:00:00", "12:00:00"][:n],
        "Holter  rhythm ": [0, 1, 0, 0, 0, 3][:n],  # double space as in the raw header
        "Prior implantable device": [0, 0, 5, 1, 0, 0][:n],
    }
    return pd.DataFrame(base)


def test_outcome_columns_never_loaded(tmp_path: Path) -> None:
    p = tmp_path / "subject-info.csv"
    _info().to_csv(p, sep=";", index=False)
    info = read_subject_info_without_outcomes(p)
    assert not set(OUTCOME_COLS) & set(info.columns)
    assert "Holter rhythm" in info.columns  # irregular spacing in the raw header is normalised
    d = derive_covariates(info)
    assert list(d.excl_rhythm) == [0, 1, 0, 0, 0, 1]
    assert list(d.excl_device) == [0, 0, 0, 1, 0, 0]  # ICD (5) kept, pacemaker (1) excluded
    assert list(d.female) == [0, 1, 0, 0, 1, 0] and list(d.nyha3) == [0, 1, 0, 1, 0, 0]
    assert list(d.ischemic) == [0, 1, 1, 0, 0, 1]
    assert d.lvef[1] == 40.5 and np.isnan(d.lvef[3])
    assert np.isclose(d.log_creatinine[0], np.log(90)) and np.isnan(d[NTPROBNP_COVARIATE][1])
    assert np.isnan(d.holter_onset_sec[2])


@pytest.mark.parametrize("col,val", [("NYHA class", 4), ("Holter  rhythm ", 5), ("Prior implantable device", 7),
                                     ("Gender (male=1)", 2)])
def test_unexpected_codes_raise(tmp_path: Path, col: str, val: int) -> None:
    raw = _info()
    raw.loc[0, col] = val
    p = tmp_path / "s.csv"
    raw.to_csv(p, sep=";", index=False)
    with pytest.raises(ValueError):
        derive_covariates(read_subject_info_without_outcomes(p))


def test_ntprobnp_rule() -> None:
    d = pd.DataFrame({NTPROBNP_COVARIATE: [1.0] * 9 + [np.nan]})  # 10% missing -> included
    r = ntprobnp_rule(d)
    assert r["ntprobnp_in_m0"] and r["m0_covariates"][-1] == NTPROBNP_COVARIATE
    d.loc[0, NTPROBNP_COVARIATE] = np.nan  # 20%
    assert ntprobnp_rule(d)["m0_covariates"] == list(CORE_COVARIATES)
    with pytest.raises(RuntimeError):
        ntprobnp_rule(d.assign(event_death=0))


def test_music_outcomes_hand_cases() -> None:
    df = pd.DataFrame({
        "Patient ID": ["a", "b", "c", "d", "e", "f", "g", "h", "i"],
        "Follow-up period from enrollment (days)": [100, 200, 300, 400, 0, 600, 700, 800, 900],
        "Exit of the study": [3, 3, 3, 3, 0, 2, 1, 3, 0],
        "Cause of death": [3, 6, 1, np.nan, 0, 0, 0, 0, 3],
    })
    o = derive_music_outcomes(df)
    assert list(o.cause_cell) == ["dead_cardiac", "dead_cardiac", "dead_noncardiac", "dead_unknown_cause",
                                  "not_dead", "not_dead", "not_dead", "inconsistent", "inconsistent"]
    assert list(o.event_death[:7]) == [1, 1, 1, 1, 0, 0, 0]
    assert list(o.event_death_or_tx[:7]) == [1, 1, 1, 1, 0, 1, 0]  # transplant is a D1 event
    assert list(o.event_cardiac[:7]) == [1, 1, 0, 0, 0, 0, 0]
    assert list(o.event_cardiac_s1[:7]) == [1, 1, 0, 1, 0, 0, 0]
    assert list(o.event_scd[:7]) == [1, 0, 0, 0, 0, 0, 0] and list(o.event_pfd[:7]) == [0, 1, 0, 0, 0, 0, 0]
    assert o.time_days[4] == 0.5 and bool(o.time_zero_adjusted[4])
    assert o.time_days[5] == 600  # transplant censored at follow-up time
    assert o.iloc[7:][["time_days", "event_death"]].isna().all().all()
    bad = df.copy()
    bad.loc[0, "Cause of death"] = 5
    with pytest.raises(ValueError):
        derive_music_outcomes(bad)


def _write_xyz(tmp: Path, total_sec: float, good_lead: str, seed: int = 0) -> Path:
    fs = 200.0
    rng = np.random.default_rng(seed)
    n = int(total_sec * fs)
    k = np.arange(int(total_sec / 0.6) + 10)
    rr = 820.0 + 40.0 * np.sin(2 * np.pi * 0.25 * k * 0.8)
    r_times = 0.5 + np.concatenate([[0.0], np.cumsum(rr / 1000.0)])
    r_times = r_times[r_times < total_sec - 0.5]
    ecg = _render_ecg(r_times, n, fs, rng)
    sigs = {lead: (ecg if lead == good_lead else rng.normal(0, 0.3, n)) for lead in "XYZ"}
    wfdb.wrsamp("P0001", fs=fs, units=["mV"] * 3, sig_name=["X", "Y", "Z"],
                p_signal=np.column_stack([sigs[c] for c in "XYZ"]), fmt=["16"] * 3,
                adc_gain=[100.0] * 3, baseline=[0] * 3, write_dir=str(tmp))
    return tmp / "P0001"


def test_lead_fallback_picks_first_lead_with_two_clean_windows(tmp_path: Path) -> None:
    prefix = _write_xyz(tmp_path, total_sec=2 * 900 + 60, good_lead="Y")
    entry = {"subject_id": "P0001", "record_prefix": str(prefix), "dataset": "music", "group": "chf",
             "annotator": "", "ecg_channel": "X|Y|Z", "read_start_sec": 0.0, "read_duration_sec": 1860.0}
    _, df_subj, df_qc = process_wfdb_cohort([entry], wfdb_reader="multifreq")
    qc = df_qc.iloc[0]
    assert qc.ecg_channel == "Y" and not qc.lead_fallback_exhausted
    assert qc.lead_clean_windows.startswith("X:0;Y:2")
    assert qc.n_clean_windows == 2 and np.isclose(qc.fs_hz, 200.0)
    # Single-lead spec keeps the previous behaviour (no fallback columns).
    _, _, qc1 = process_wfdb_cohort([{**entry, "ecg_channel": "X"}], wfdb_reader="multifreq")
    assert "lead_clean_windows" not in qc1.columns and qc1.iloc[0].n_clean_windows == 0


def test_parse_onset_quoted_and_unpadded() -> None:
    from hrv_dynamics.music_protocol import parse_onset_sec
    assert parse_onset_sec("'9:5:3'") == 9 * 3600 + 5 * 60 + 3
    assert parse_onset_sec("'23:59:59'") == 86399
    assert parse_onset_sec("10:00:00") == 36000
    assert np.isnan(parse_onset_sec("'25:00:00'")) and np.isnan(parse_onset_sec(""))


def test_runner_eligible_entries_filter() -> None:
    import importlib.util
    spec = importlib.util.spec_from_file_location("run_music_cohort", Path(__file__).parents[1] / "scripts" / "run_music_cohort.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    man = pd.DataFrame({
        "subject_id": ["a", "b", "c", "d", "e", "f"], "record_prefix": ["p"] * 6, "dataset": "music", "group": "chf",
        "ecg_channel": "X|Y|Z", "read_start_sec": [0.0] * 6,
        "holter_available": [1, 1, 1, 1, 0, 1], "has_record": [True, True, True, True, True, False],
        "excl_rhythm": [0, 1, 0, 0, 0, 0], "excl_device": [0, 0, 1, 0, 0, 0],
        "read_duration_sec": [21600.0, 21600.0, 21600.0, 0.0, 21600.0, 21600.0],
        "event_death": [1] * 6,  # must never be passed through
    })
    ents = mod.eligible_entries(man)
    assert [e["subject_id"] for e in ents] == ["a"]
    assert "event_death" not in ents[0] and ents[0]["annotator"] is None


def test_blank_exit_with_cause_zero_is_survivor() -> None:
    from hrv_dynamics.music_protocol import derive_music_outcomes
    raw = pd.DataFrame({"Patient ID": ["a", "b", "c", "d"],
                        "Follow-up period from enrollment (days)": [1500, 1400, 300, 200],
                        "Exit of the study": ["", "", "", "3"], "Cause of death": ["0", "", "3", "6"]})
    out = derive_music_outcomes(raw).set_index("subject_id")
    assert out.loc["a", "cause_cell"] == "not_dead" and out.loc["a", "event_death"] == 0
    assert bool(out.loc["a", "exit_blank_read_as_survivor"])
    assert out.loc["b", "cause_cell"] == "outcome_missing" and np.isnan(out.loc["b", "event_death"])
    assert out.loc["c", "cause_cell"] == "outcome_missing"  # blank exit with a death cause is not guessed
    assert out.loc["d", "cause_cell"] == "dead_cardiac" and not out.loc["d", "exit_blank_read_as_survivor"]
