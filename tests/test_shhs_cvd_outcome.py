"""Amendment 1 of SHHS protocol v1: CVD-death secondary outcome coding (hand-checked cases)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from hrv_dynamics.shhs_protocol import (
    CVD_EVENT_COL,
    CVD_S1_EVENT_COL,
    CVD_S1_TIME_COL,
    CVD_TIME_COL,
    apply_cvd_secondary,
    assess_cvd_robustness,
    derive_cvd_outcomes,
)


def _raw() -> pd.DataFrame:
    # rows: CVD death; CVD death w/o cvd_dthdt; non-CVD death; unknown-cause death;
    # alive (cvd missing); alive (cvd 0); alive+CVD (inconsistent); CVD death after censdate (inconsistent)
    return pd.DataFrame({
        "nsrrid": [1, 2, 3, 4, 5, 6, 7, 8],
        "vital": [0, 0, 0, 0, 1, 1, 1, 0],
        "censdate": [1000, 2000, 3000, 2500, 5000, 4800, 4000, 1500],
        "cvd_death": [1, 1, 0, np.nan, np.nan, 0, 1, 1],
        "cvd_dthdt": [990, np.nan, np.nan, np.nan, np.nan, np.nan, 3000, 1600],
    })


def test_cvd_coding_hand_cases() -> None:
    d = derive_cvd_outcomes(_raw())
    assert list(d.cvd_cell) == ["dead_cvd", "dead_cvd", "dead_noncvd", "dead_unknown_cause",
                                "alive", "alive", "inconsistent", "inconsistent"]
    assert list(d[CVD_EVENT_COL][:6]) == [1, 1, 0, 0, 0, 0]
    assert list(d[CVD_TIME_COL][:6]) == [990, 2000, 3000, 2500, 5000, 4800]
    assert list(d.cvd_time_from_censdate[:6]) == [False, True, False, False, False, False]
    assert list(d[CVD_S1_EVENT_COL][:6]) == [1, 1, 0, 1, 0, 0]  # unknown-cause death becomes an event
    assert list(d[CVD_S1_TIME_COL][:6]) == [990, 2000, 3000, 2500, 5000, 4800]
    assert d[CVD_EVENT_COL][6:].isna().all() and d[CVD_TIME_COL][6:].isna().all()


@pytest.mark.parametrize("col,val", [("cvd_death", 2), ("vital", 3), ("cvd_dthdt", 0)])
def test_cvd_invalid_codes_raise(col: str, val: float) -> None:
    raw = _raw()
    raw.loc[0, col] = val
    with pytest.raises(ValueError):
        derive_cvd_outcomes(raw)


def test_cvd_missing_columns_raise() -> None:
    with pytest.raises(KeyError):
        derive_cvd_outcomes(_raw().drop(columns=["cvd_dthdt"]))


def _cohort(n: int, n_bad: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    raw = pd.DataFrame({
        "nsrrid": np.arange(n), "vital": np.r_[np.zeros(n // 2), np.ones(n - n // 2)].astype(int),
        "censdate": np.full(n, 3000.0), "cvd_death": np.nan, "cvd_dthdt": np.nan,
    })
    raw.loc[: n // 2 - 1, "cvd_death"] = 0  # deaths default to non-CVD
    raw.loc[: n // 4, "cvd_death"] = 1
    raw.loc[: n // 4, "cvd_dthdt"] = 2000.0
    raw.loc[n // 4 + 1: n // 4 + 5, "cvd_death"] = np.nan  # unknown-cause deaths
    raw.loc[n - n_bad:, "cvd_death"] = 1  # alive + CVD death -> inconsistent
    analysis = pd.DataFrame({"subject_id": raw.nsrrid.astype(str), "x": 1.0})
    return analysis, derive_cvd_outcomes(raw)


def test_cvd_secondary_tables_and_stopping_rule() -> None:
    analysis, cvd = _cohort(200, 2)  # 1% inconsistent -> allowed (rule is "> 1%")
    tables, cells, info = apply_cvd_secondary(analysis, cvd)
    assert info["n_inconsistent_excluded"] == 2 and len(tables["main"]) == 198
    n_unknown = int(cells.set_index("cvd_cell").loc["dead_unknown_cause", "n"])
    assert n_unknown == 5 and len(tables["s2"]) == 198 - n_unknown
    assert info["n_events_s1"] == info["n_events_main"] + n_unknown
    assert cells.n.sum() == 200
    analysis, cvd = _cohort(200, 3)  # 1.5% -> stop
    with pytest.raises(RuntimeError, match="stopping rule"):
        apply_cvd_secondary(analysis, cvd)


def test_cvd_robustness_rule() -> None:
    def res(lo: float) -> pd.DataFrame:
        return pd.DataFrame({"model": ["M3_FullCombined"], "compared_vs": ["M1_ClinLinNonlin"],
                             "delta_c": [0.02], "delta_c_ci_low": [lo], "delta_c_ci_high": [0.05]})
    assert assess_cvd_robustness({"main": res(0.01), "s1": res(0.002), "s2": res(0.03)})[
        "unknown_cause_robustness"] == "insensitive"
    assert assess_cvd_robustness({"main": res(0.01), "s1": res(-0.01), "s2": res(0.03)})[
        "unknown_cause_robustness"] == "sensitive_uninterpretable"
