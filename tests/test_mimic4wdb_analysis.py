"""Synthetic tests of the mimic4wdb exploratory analysis stage (plan sections 4, 5 and 7)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from hrv_dynamics.mimic4wdb_analysis import FOCUS, cohort_flow, derive_outcomes, run_all, suppress_small_counts

LM = pd.Timestamp("2150-01-02 10:00:00")


def test_derive_outcomes_hand_cases() -> None:
    df = pd.DataFrame({
        "landmark_time": [LM] * 6,
        "deathtime": [LM + pd.Timedelta(hours=2), LM - pd.Timedelta(hours=1), pd.NaT, pd.NaT, pd.NaT, pd.NaT],
        "dod": [pd.NaT, pd.NaT, LM.normalize(), LM.normalize() + pd.Timedelta(days=400),
                LM.normalize() + pd.Timedelta(days=20), pd.NaT],
    })
    d = derive_outcomes(df)
    assert list(d.alive_at_landmark) == [True, False, True, True, True, True]
    assert np.isclose(d.time_1y[0], 2 / 24) and d.event_1y[0] == 1
    assert d.time_1y[2] == 0.5 and bool(d.death_time_adjusted[2])  # same-day dod -> 0.5 d
    assert d.event_1y[3] == 0 and d.time_1y[3] == 365.0  # death after horizon is censored
    assert d.event_30d[4] == 1 and d.time_30d[4] == 20.0 and d.event_1y[4] == 1
    assert d.event_1y[5] == 0 and d.time_1y[5] == 365.0 and d.time_30d[5] == 30.0


def _synthetic_cohort(n: int = 220, seed: int = 0) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    pfc = rng.lognormal(-2.4, 0.5, n)
    sdnn = rng.lognormal(3.0, 0.5, n)
    mean_rr = rng.normal(720, 90, n)
    age = rng.normal(65, 14, n)
    z = (np.log(pfc) - np.log(pfc).mean()) / np.log(pfc).std()
    haz = 0.002 * np.exp(-0.8 * z + 0.02 * (age - 65))
    t_death = rng.exponential(1.0 / haz)  # days from landmark
    died = t_death < 900
    d = pd.DataFrame({
        "subject_id": [str(i) for i in range(n)],
        "landmark_time": LM,
        "deathtime": pd.NaT,
        "dod": [LM.normalize() + pd.Timedelta(days=int(np.ceil(t))) if dd else pd.NaT for t, dd in zip(t_death, died)],
        "hospital_expire_flag": 0,
        "n_selected_windows": rng.choice([0, 1, 2, 3], n, p=[0.1, 0.05, 0.05, 0.8]),
        "excl_af": (rng.random(n) < 0.2).astype(int),
        "excl_device": 0,
        "age": age, "female": (rng.random(n) < 0.45).astype(float),
        FOCUS: pfc, "sdnn": sdnn, "rmssd": sdnn * 0.7, "mean_rr": mean_rr,
        "lag_h": rng.uniform(0, 24, n),
    })
    return derive_outcomes(d)


def test_flow_counts_are_consistent() -> None:
    d = _synthetic_cohort()
    prim, flow = cohort_flow(d)
    assert flow.n.is_monotonic_decreasing
    assert flow.iloc[-1].n == len(prim)
    assert (prim.n_selected_windows >= 2).all() and (prim.excl_af == 0).all()
    nox, flow_nox = cohort_flow(d, apply_rhythm_exclusion=False)
    assert len(nox) >= len(prim) and "exclude_af_flutter_or_device" not in set(flow_nox.step)


def test_run_all_recovers_protective_association() -> None:
    out = run_all(_synthetic_cohort(n=400, seed=1), n_boot_hr=100, n_boot_dc=100)
    cox = out["cox"]
    a = cox[(cox.model == "A") & (cox.term == FOCUS)].iloc[0]
    assert a.hr < 1 and a.hr_wald_high < 1 and a.hr_boot_high < 1
    assert {"primary_1y"} == set(cox.analysis)
    assert set(out["sensitivity"].analysis) >= {"sens1_no_rhythm_exclusion_1y", "sens2_30d", "sens3_lag_le_6h_1y"}
    assert set(out["delta_c"].model) == {"base", "base+pfc", "conv", "conv+pfc"}
    assert out["correlations"].shape[0] == 4
    assert out["flow"].cohort.nunique() == 2


def test_early_subset_not_run_when_too_small() -> None:
    d = _synthetic_cohort(n=120, seed=2)
    d["lag_h"] = 12.0
    d.loc[:10, "lag_h"] = 1.0
    out = run_all(d, n_boot_hr=20, n_boot_dc=20)
    s3 = out["sensitivity"][out["sensitivity"].analysis == "sens3_lag_le_6h_1y"]
    assert list(s3.model) == ["not_run"]


def test_suppress_small_counts() -> None:
    df = pd.DataFrame({"step": ["a", "b", "c", "d"], "n": [133, 79, 11, 10],
                       "n_dead_before_landmark": [1, 0, 0, 0], "n_in_hospital_deaths": [13, 10, 11, 0],
                       "n_features": [2, 3, 4, 5], "bias_bpm": [0.1, 1.0, 5.0, 9.0]})
    out = suppress_small_counts(df)
    assert out.n.tolist() == [133, 79, 11, "<11"]
    assert out.n_dead_before_landmark.tolist() == ["<11", 0, 0, 0]
    assert out.n_in_hospital_deaths.tolist() == [13, "<11", 11, 0]
    assert out.n_features.tolist() == [2, 3, 4, 5]  # not a count of people, records, events or windows
    assert out.bias_bpm.tolist() == [0.1, 1.0, 5.0, 9.0]
    assert df.n_dead_before_landmark.tolist() == [1, 0, 0, 0]  # input unchanged
    assert suppress_small_counts(out).equals(out)  # idempotent
