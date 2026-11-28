"""Unit tests for preprocessing, artifact cleaning, DeLong ROC test, and ICC(1,1)."""

from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from hrv_dynamics.pfc import compute_pfc
from hrv_dynamics.preprocessing import clean_rr_intervals, extract_clean_windows
from hrv_dynamics.sbf import compute_sbf
from hrv_dynamics.stats import compute_icc_1_1, delong_roc_test
from hrv_dynamics.synthetic import gen_asymmetric_autonomic, gen_coupled_lhpac, inject_ectopics


def test_clean_rr_restores_sbf_and_pfc_under_ectopics() -> None:
    rng = np.random.default_rng(701)
    clean_rr = 0.55 * gen_coupled_lhpac(900, mod_depth=0.6, rng=rng) + 0.45 * gen_asymmetric_autonomic(
        900, sd_rr=30.0, rng=rng
    )
    corrupted = inject_ectopics(clean_rr, rate=0.015, rng=rng)

    sbf_ref = compute_sbf(clean_rr)["sbf_contrast"]
    sbf_cor = compute_sbf(corrupted)["sbf_contrast"]

    repaired, valid_mask, art_frac = clean_rr_intervals(corrupted)
    assert np.all(valid_mask)
    assert 0.01 <= art_frac <= 0.06
    sbf_rep = compute_sbf(repaired)["sbf_contrast"]
    pfc_ref = compute_pfc(clean_rr)["pfc_rms"]
    pfc_rep = compute_pfc(repaired)["pfc_rms"]

    assert sbf_ref > 0.0 and sbf_cor < 0.0
    assert sbf_rep > 0.0
    assert abs(pfc_rep - pfc_ref) < 0.03


def test_delong_roc_test_matches_sklearn_and_null() -> None:
    rng = np.random.default_rng(702)
    y = np.array([0] * 40 + [1] * 40, dtype=np.int64)
    score_weak = y * 0.4 + rng.normal(0.0, 0.7, size=80)
    score_strong = y * 1.8 + rng.normal(0.0, 0.5, size=80)

    same = delong_roc_test(y, score_weak, score_weak)
    assert same["delta_auc"] == 0.0
    assert same["p_value"] == 1.0

    res = delong_roc_test(y, score_weak, score_strong)
    assert np.isclose(res["auc_a"], roc_auc_score(y, score_weak), atol=1e-10)
    assert np.isclose(res["auc_b"], roc_auc_score(y, score_strong), atol=1e-10)
    assert res["delta_auc"] > 0.15
    assert res["p_value"] < 0.01


def test_extract_clean_windows_rejects_corrupted_segment() -> None:
    rng = np.random.default_rng(703)
    # 2 clean 15-min segments (~1100 beats each) + 1 heavily corrupted segment in the middle.
    seg1 = gen_coupled_lhpac(1150, mod_depth=0.5, rng=rng)
    seg2_bad = gen_coupled_lhpac(1150, mod_depth=0.5, rng=rng)
    seg2_bad[100:250] = 240.0  # >13% out-of-range artifact burst
    seg3 = gen_coupled_lhpac(1150, mod_depth=0.5, rng=rng)
    full_rr = np.concatenate([seg1, seg2_bad, seg3])

    wins = extract_clean_windows(full_rr, window_sec=900.0, max_artifact_frac=0.05, min_beats=550)
    assert len(wins) == 2
    assert all(w["artifact_frac"] <= 0.05 for w in wins)


def test_compute_icc_1_1_bounds() -> None:
    rng = np.random.default_rng(704)
    rows_high = []
    rows_null = []
    for s in range(25):
        subj_effect = float(s)
        for k in range(4):
            rows_high.append({"sid": s, "val": subj_effect + rng.normal(0.0, 0.25)})
            rows_null.append({"sid": s, "val": rng.normal(0.0, 1.0)})

    icc_high = compute_icc_1_1(pd.DataFrame(rows_high), "sid", "val")["icc_1_1"]
    icc_null = compute_icc_1_1(pd.DataFrame(rows_null), "sid", "val")["icc_1_1"]
    assert icc_high > 0.95
    assert icc_null < 0.20
