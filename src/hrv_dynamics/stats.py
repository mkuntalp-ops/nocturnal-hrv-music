"""Statistical evaluation: Sun-Xu DeLong ROC test, continuous NRI, ICC(1,1), nested CV."""

from __future__ import annotations

import inspect
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from scipy import stats
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegressionCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

_LR_CV_PARAMS = inspect.signature(LogisticRegressionCV.__init__).parameters


def delong_roc_test(
    y_true: NDArray[np.int64] | list[int],
    score_a: NDArray[np.float64] | list[float],
    score_b: NDArray[np.float64] | list[float],
) -> dict[str, float]:
    """Exact paired DeLong ROC comparison (Sun & Xu, 2014) for ``score_b - score_a``."""
    y = np.asarray(y_true, dtype=np.int64)
    sa = np.asarray(score_a, dtype=np.float64)
    sb = np.asarray(score_b, dtype=np.float64)

    pos = y == 1
    neg = y == 0
    m = int(np.sum(pos))
    n = int(np.sum(neg))
    if m < 2 or n < 2:
        return {
            "auc_a": float("nan"),
            "auc_b": float("nan"),
            "delta_auc": float("nan"),
            "se_diff": float("nan"),
            "z_stat": float("nan"),
            "p_value": float("nan"),
            "ci_low": float("nan"),
            "ci_high": float("nan"),
        }

    def _structural(scores: NDArray[np.float64]) -> tuple[float, NDArray[np.float64], NDArray[np.float64]]:
        xp = scores[pos]
        xn = scores[neg]
        tx = stats.rankdata(xp)
        ty = stats.rankdata(xn)
        tz = stats.rankdata(np.concatenate([xp, xn]))
        v10 = (tz[:m] - tx) / float(n)
        v01 = 1.0 - (tz[m:] - ty) / float(m)
        auc = float(np.mean(v10))
        return auc, v10, v01

    auc_a, v10_a, v01_a = _structural(sa)
    auc_b, v10_b, v01_b = _structural(sb)

    s10 = np.cov(np.vstack([v10_a, v10_b]), ddof=1) / float(m)
    s01 = np.cov(np.vstack([v01_a, v01_b]), ddof=1) / float(n)
    cov = s10 + s01

    var_diff = float(cov[0, 0] + cov[1, 1] - 2.0 * cov[0, 1])
    var_diff = max(0.0, var_diff)
    se_diff = float(np.sqrt(var_diff))
    delta = auc_b - auc_a

    if se_diff <= 1e-12:
        z_stat = 0.0
        p_val = 1.0
    else:
        z_stat = float(delta / se_diff)
        p_val = float(2.0 * stats.norm.sf(abs(z_stat)))

    return {
        "auc_a": auc_a,
        "auc_b": auc_b,
        "delta_auc": float(delta),
        "se_diff": se_diff,
        "z_stat": z_stat,
        "p_value": p_val,
        "ci_low": float(delta - 1.959963984540054 * se_diff),
        "ci_high": float(delta + 1.959963984540054 * se_diff),
    }


def continuous_nri(
    y_true: NDArray[np.int64] | list[int],
    prob_base: NDArray[np.float64] | list[float],
    prob_ext: NDArray[np.float64] | list[float],
) -> dict[str, float]:
    """Compute category-free (continuous) Net Reclassification Improvement."""
    y = np.asarray(y_true, dtype=np.int64)
    p0 = np.asarray(prob_base, dtype=np.float64)
    p1 = np.asarray(prob_ext, dtype=np.float64)
    ev = y == 1
    nev = y == 0
    if not np.any(ev) or not np.any(nev):
        return {"nri": float("nan"), "nri_events": float("nan"), "nri_nonevents": float("nan")}

    diff = p1 - p0
    nri_ev = float(np.mean(diff[ev] > 0) - np.mean(diff[ev] < 0))
    nri_nev = float(np.mean(diff[nev] < 0) - np.mean(diff[nev] > 0))
    return {
        "nri": float(nri_ev + nri_nev),
        "nri_events": nri_ev,
        "nri_nonevents": nri_nev,
    }


def compute_icc_1_1(df: pd.DataFrame, subject_col: str, value_col: str) -> dict[str, float]:
    """Compute one-way random-effects ICC(1,1) across repeated windows per subject."""
    sub = df[[subject_col, value_col]].dropna()
    counts = sub.groupby(subject_col)[value_col].count()
    keep_ids = counts[counts >= 2].index
    sub = sub[sub[subject_col].isin(keep_ids)]
    n_subj = int(len(keep_ids))
    if n_subj < 3:
        return {"icc_1_1": float("nan"), "n_subjects": float(n_subj), "mean_k": float("nan")}

    grand_mean = float(sub[value_col].mean())
    grp = sub.groupby(subject_col)[value_col]
    k_i = grp.count().to_numpy(dtype=np.float64)
    means_i = grp.mean().to_numpy(dtype=np.float64)
    n_tot = float(np.sum(k_i))

    ssb = float(np.sum(k_i * (means_i - grand_mean) ** 2))
    sst = float(np.sum((sub[value_col].to_numpy(dtype=np.float64) - grand_mean) ** 2))
    ssw = max(0.0, sst - ssb)

    msb = ssb / float(n_subj - 1)
    msw = ssw / max(1.0, n_tot - float(n_subj))
    k0 = (n_tot - float(np.sum(k_i ** 2)) / n_tot) / float(n_subj - 1)

    denom = msb + (k0 - 1.0) * msw
    icc = (msb - msw) / denom if denom > 1e-15 else 0.0
    return {"icc_1_1": float(icc), "n_subjects": float(n_subj), "mean_k": float(np.mean(k_i))}


def cliffs_delta(x: NDArray[np.float64], y: NDArray[np.float64]) -> float:
    """Compute Cliff's delta effect size in [-1, 1] for ``x`` vs ``y``."""
    xa = x[np.isfinite(x)]
    ya = y[np.isfinite(y)]
    if xa.size == 0 or ya.size == 0:
        return float("nan")
    diffs = xa[:, None] - ya[None, :]
    return float(np.mean(np.sign(diffs)))


def bh_fdr(p_values: NDArray[np.float64] | list[float]) -> NDArray[np.float64]:
    """Benjamini-Hochberg FDR q-values preserving NaN entries."""
    p = np.asarray(p_values, dtype=np.float64)
    q = np.full_like(p, float("nan"))
    valid = np.flatnonzero(np.isfinite(p))
    m = valid.size
    if m == 0:
        return q
    pv = p[valid]
    order = np.argsort(pv)
    ranked = pv[order] * float(m) / np.arange(1, m + 1, dtype=np.float64)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    q[valid[order]] = adj
    return q


def evaluate_nested_cv(
    df_subjects: pd.DataFrame,
    feature_sets: dict[str, list[str]],
    target_col: str,
    compare_pairs: list[tuple[str, str]],
    n_splits: int = 5,
    n_boot: int = 1000,
    seed: int = 42,
) -> tuple[pd.DataFrame, dict[str, NDArray[np.float64]]]:
    """Run strictly subject-level nested CV and paired DeLong / NRI comparisons."""
    y = df_subjects[target_col].to_numpy(dtype=np.int64)
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    splits = list(skf.split(df_subjects, y))

    oof_probs: dict[str, NDArray[np.float64]] = {}
    lr_extra: dict[str, Any] = {}
    if "l1_ratios" in _LR_CV_PARAMS:
        lr_extra["l1_ratios"] = (0.0,)
        lr_extra["scoring"] = "neg_log_loss"
    if "use_legacy_attributes" in _LR_CV_PARAMS:
        lr_extra["use_legacy_attributes"] = False

    for model_name, cols in feature_sets.items():
        X = df_subjects[cols].to_numpy(dtype=np.float64)
        preds = np.empty(y.size, dtype=np.float64)
        for tr_idx, te_idx in splits:
            inner_cv = min(3, int(np.min(np.bincount(y[tr_idx]))))
            pipe = Pipeline(
                [
                    ("imp", SimpleImputer(strategy="median")),
                    ("scaler", StandardScaler()),
                    (
                        "clf",
                        LogisticRegressionCV(
                            Cs=np.logspace(-3, 2, 12),
                            cv=max(2, inner_cv),
                            max_iter=2000,
                            random_state=seed,
                            **lr_extra,
                        ),
                    ),
                ]
            )
            pipe.fit(X[tr_idx], y[tr_idx])
            preds[te_idx] = pipe.predict_proba(X[te_idx])[:, 1]
        oof_probs[model_name] = preds

    rng = np.random.default_rng(seed)
    pos_idx = np.flatnonzero(y == 1)
    neg_idx = np.flatnonzero(y == 0)

    def _boot_auc_ci(probs: NDArray[np.float64]) -> tuple[float, float]:
        if n_boot <= 0:
            return float("nan"), float("nan")
        vals = np.empty(n_boot, dtype=np.float64)
        for b in range(n_boot):
            bi = np.concatenate(
                [rng.choice(pos_idx, size=pos_idx.size, replace=True), rng.choice(neg_idx, size=neg_idx.size, replace=True)]
            )
            vals[b] = float(roc_auc_score(y[bi], probs[bi]))
        lo, hi = np.percentile(vals, [2.5, 97.5])
        return float(lo), float(hi)

    rows: list[dict[str, Any]] = []
    # Map each extended model to its paired base model if listed in compare_pairs.
    base_lookup = {ext: base for ext, base in compare_pairs}
    for model_name, cols in feature_sets.items():
        probs = oof_probs[model_name]
        auc = float(roc_auc_score(y, probs))
        ci_lo, ci_hi = _boot_auc_ci(probs)
        row: dict[str, Any] = {
            "model": model_name,
            "n_features": len(cols),
            "n_subjects": int(y.size),
            "n_events": int(np.sum(y == 1)),
            "auc": auc,
            "auc_ci_low": ci_lo,
            "auc_ci_high": ci_hi,
            "compared_vs": "",
            "delta_auc": float("nan"),
            "delta_ci_low": float("nan"),
            "delta_ci_high": float("nan"),
            "delong_z": float("nan"),
            "delong_p": float("nan"),
            "continuous_nri": float("nan"),
        }
        if model_name in base_lookup:
            base_name = base_lookup[model_name]
            dl = delong_roc_test(y, oof_probs[base_name], probs)
            nri = continuous_nri(y, oof_probs[base_name], probs)
            row.update(
                {
                    "compared_vs": base_name,
                    "delta_auc": dl["delta_auc"],
                    "delta_ci_low": dl["ci_low"],
                    "delta_ci_high": dl["ci_high"],
                    "delong_z": dl["z_stat"],
                    "delong_p": dl["p_value"],
                    "continuous_nri": nri["nri"],
                }
            )
        rows.append(row)

    return pd.DataFrame(rows), oof_probs


def harrell_c_index(
    event_time: NDArray[np.float64] | list[float],
    event_observed: NDArray[np.int64] | NDArray[np.bool_] | list[int] | list[bool],
    risk_score: NDArray[np.float64] | list[float],
) -> float:
    """Compute exact Harrell's survival concordance index in [0, 1]."""
    t = np.asarray(event_time, dtype=np.float64)
    obs = np.asarray(event_observed, dtype=bool)
    r = np.asarray(risk_score, dtype=np.float64)
    valid = np.isfinite(t) & np.isfinite(r)
    t = t[valid]
    obs = obs[valid]
    r = r[valid]
    if t.size < 2 or not np.any(obs):
        return float("nan")

    concordant = 0.0
    comparable = 0.0
    for i in np.flatnonzero(obs):
        comp = (t > t[i]) | ((t == t[i]) & (~obs))
        n_comp = int(np.sum(comp))
        if n_comp == 0:
            continue
        comparable += float(n_comp)
        r_j = r[comp]
        concordant += float(np.sum(r[i] > r_j)) + 0.5 * float(np.sum(r[i] == r_j))

    if comparable <= 0:
        return float("nan")
    return float(concordant / comparable)


def paired_bootstrap_c_index(
    event_time: NDArray[np.float64] | list[float],
    event_observed: NDArray[np.int64] | NDArray[np.bool_] | list[int] | list[bool],
    score_a: NDArray[np.float64] | list[float],
    score_b: NDArray[np.float64] | list[float],
    n_boot: int = 1000,
    seed: int = 42,
) -> dict[str, float]:
    """Paired stratified bootstrap comparison for Harrell's C-index (``score_b - score_a``)."""
    t = np.asarray(event_time, dtype=np.float64)
    obs = np.asarray(event_observed, dtype=bool)
    sa = np.asarray(score_a, dtype=np.float64)
    sb = np.asarray(score_b, dtype=np.float64)
    valid = np.isfinite(t) & np.isfinite(sa) & np.isfinite(sb)
    t, obs, sa, sb = t[valid], obs[valid], sa[valid], sb[valid]

    c_a = harrell_c_index(t, obs, sa)
    c_b = harrell_c_index(t, obs, sb)
    delta_c = c_b - c_a if np.isfinite(c_a) and np.isfinite(c_b) else float("nan")
    if not np.isfinite(delta_c) or n_boot <= 0:
        return {
            "c_a": c_a,
            "c_b": c_b,
            "delta_c": delta_c,
            "ci_low": float("nan"),
            "ci_high": float("nan"),
            "p_value": float("nan"),
        }

    ev_idx = np.flatnonzero(obs)
    ce_idx = np.flatnonzero(~obs)
    rng = np.random.default_rng(seed)
    deltas = []
    for _ in range(n_boot):
        parts = []
        if ev_idx.size > 0:
            parts.append(rng.choice(ev_idx, size=ev_idx.size, replace=True))
        if ce_idx.size > 0:
            parts.append(rng.choice(ce_idx, size=ce_idx.size, replace=True))
        bi = np.concatenate(parts)
        ca_b = harrell_c_index(t[bi], obs[bi], sa[bi])
        cb_b = harrell_c_index(t[bi], obs[bi], sb[bi])
        if np.isfinite(ca_b) and np.isfinite(cb_b):
            deltas.append(cb_b - ca_b)

    if len(deltas) < 10:
        return {
            "c_a": c_a,
            "c_b": c_b,
            "delta_c": delta_c,
            "ci_low": float("nan"),
            "ci_high": float("nan"),
            "p_value": float("nan"),
        }

    arr_d = np.asarray(deltas, dtype=np.float64)
    se_boot = float(np.std(arr_d, ddof=1))
    lo, hi = np.percentile(arr_d, [2.5, 97.5])
    p_less = float((np.sum(arr_d <= 0.0) + 1.0) / (arr_d.size + 1.0))
    p_greater = float((np.sum(arr_d >= 0.0) + 1.0) / (arr_d.size + 1.0))
    p_val = min(1.0, 2.0 * min(p_less, p_greater))
    return {
        "c_a": float(c_a),
        "c_b": float(c_b),
        "delta_c": float(delta_c),
        "ci_low": float(lo),
        "ci_high": float(hi),
        "p_value": float(p_val),
        "se": se_boot,
    }


def evaluate_repeated_nested_cv(
    df_subjects: pd.DataFrame,
    feature_sets: dict[str, list[str]],
    target_col: str,
    compare_pairs: list[tuple[str, str]],
    n_splits: int = 5,
    n_repeats: int = 10,
    seed: int = 42,
) -> pd.DataFrame:
    """Run repeated stratified nested CV to quantify fold-split stability."""
    rep_rows: list[pd.DataFrame] = []
    for rep in range(n_repeats):
        df_rep, _ = evaluate_nested_cv(
            df_subjects,
            feature_sets,
            target_col=target_col,
            compare_pairs=compare_pairs,
            n_splits=n_splits,
            n_boot=0,
            seed=seed + rep,
        )
        df_rep["repeat"] = rep
        rep_rows.append(df_rep)

    df_all = pd.concat(rep_rows, ignore_index=True)
    summary_rows: list[dict[str, Any]] = []
    for model_name in feature_sets:
        sub = df_all[df_all["model"] == model_name]
        deltas = sub["delta_auc"].dropna().to_numpy(dtype=np.float64)
        pvals = sub["delong_p"].dropna().to_numpy(dtype=np.float64)
        nris = sub["continuous_nri"].dropna().to_numpy(dtype=np.float64)
        comp_vs = str(sub["compared_vs"].iloc[0]) if not sub.empty else ""
        summary_rows.append(
            {
                "model": model_name,
                "n_features": int(sub["n_features"].iloc[0]),
                "n_subjects": int(sub["n_subjects"].iloc[0]),
                "n_events": int(sub["n_events"].iloc[0]),
                "n_repeats": int(n_repeats),
                "mean_auc": float(sub["auc"].mean()),
                "sd_auc": float(sub["auc"].std(ddof=1)) if len(sub) > 1 else 0.0,
                "compared_vs": comp_vs,
                "mean_delta_auc": float(np.mean(deltas)) if deltas.size else float("nan"),
                "sd_delta_auc": float(np.std(deltas, ddof=1)) if deltas.size > 1 else float("nan"),
                "median_delong_p": float(np.median(pvals)) if pvals.size else float("nan"),
                "frac_positive_delta": float(np.mean(deltas > 0.0)) if deltas.size else float("nan"),
                "mean_continuous_nri": float(np.mean(nris)) if nris.size else float("nan"),
            }
        )
    return pd.DataFrame(summary_rows)
