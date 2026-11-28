"""Tests for SHHS protocol v1 derivation, exclusions and primary criterion."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from hrv_dynamics.shhs_protocol import (
    EVENT_COL,
    TIME_COL,
    apply_shhs_exclusions,
    assess_primary,
    derive_shhs_analysis_table,
)


def _raw(n: int = 6) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "nsrrid": [str(200000 + i) for i in range(n)],
            "vital": [0, 1, 1, 0, 1, 1][:n],  # NSRR: 0 = Dead, 1 = Alive
            "censdate": [100, 4000, 5000, 2000, 4500, 4300][:n],
            "age_s1": [70, 60, 55, 80, 65, 50][:n],
            "gender": [1, 2, 2, 1, 1, 2][:n],
            "bmi_s1": [27.0] * n,
            "ahi_a0h3a": [5.0] * n,
            "smokstat_s1": [0, 1, 2, 0, 1, 2][:n],
            "htnderv_s1": [1, 0, 0, 1, 0, 0][:n],
            "parrptdiab": [0, 0, 1, 0, 0, 0][:n],
            "prev_mi": [0, 0, 0, 2, 0, np.nan][:n],
            "prev_chf": [0, 0, 0, 0, 0, np.nan][:n],
            "prev_stk": [0, 1, 0, 0, 0, np.nan][:n],
            "beta1": [0, 0, 1, 0, 0, 0][:n],
            "betad1": [1, 0, 0, 0, 0, 0][:n],
            "afibprevalent": [0, 0, 0, 0, 1, 0][:n],
        }
    )


def test_derivation_inverts_vital_and_codes_covariates() -> None:
    d = derive_shhs_analysis_table(_raw())
    assert d[EVENT_COL].tolist() == [1, 0, 0, 1, 0, 0]
    assert d[TIME_COL].tolist() == [100, 4000, 5000, 2000, 4500, 4300]
    assert d["female"].tolist() == [0, 1, 1, 0, 0, 1]
    assert d["smoke_current"].tolist() == [0, 1, 0, 0, 1, 0]
    assert d["smoke_former"].tolist() == [0, 0, 1, 0, 0, 1]
    assert d["prev_cvd"].tolist()[:5] == [0, 1, 0, 1, 0] and np.isnan(d["prev_cvd"].iloc[5])
    assert d["beta_blocker"].tolist() == [1, 0, 1, 0, 0, 0]


def test_derivation_rejects_unexpected_codes_and_missing_columns() -> None:
    bad = _raw()
    bad.loc[0, "vital"] = 2
    with pytest.raises(ValueError):
        derive_shhs_analysis_table(bad)
    with pytest.raises(KeyError):
        derive_shhs_analysis_table(_raw().drop(columns=["censdate"]))


def test_exclusion_flow() -> None:
    clin = derive_shhs_analysis_table(_raw())
    subj = pd.DataFrame(
        {
            "subject_id": clin["subject_id"],
            "selection_mode": ["sleep_stage"] * 5 + ["quiescent_fallback"],
            "n_clean_windows": [3, 1, 2, 4, 5, 6],
            "pfc_rms_multi": [0.1] * 6,
        }
    )
    out, flow, info = apply_shhs_exclusions(subj, clin, hrv_features=["pfc_rms_multi"])
    # id 4 = AF (excluded), id 1 = only 1 window, id 5 = fallback windows -> excluded.
    assert out["subject_id"].tolist() == ["200000", "200002", "200003"]
    assert flow["n"].tolist() == [6, 6, 5, 3, 3]
    assert info["requires_mi_sensitivity"] is False


def test_assess_primary_rules() -> None:
    res = pd.DataFrame(
        [{"model": "M3_FullCombined", "compared_vs": "M1_ClinLinNonlin",
          "delta_c": 0.012, "delta_c_ci_low": 0.001, "delta_c_ci_high": 0.02}]
    )
    a = assess_primary(res)
    assert a["statistical_success"] and a["clinically_meaningful_point_estimate"]
    res.loc[0, ["delta_c", "delta_c_ci_low"]] = [0.008, -0.001]
    a = assess_primary(res)
    assert not a["statistical_success"] and not a["clinically_meaningful_point_estimate"]
