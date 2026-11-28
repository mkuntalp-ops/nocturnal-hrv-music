"""Ridge-penalised Cox proportional-hazards model and subject-level nested CV.

Replaces the earlier practice of computing Harrell's C-index from logistic-regression
probabilities of a binary death indicator, which ignores censoring and unequal
follow-up. Implemented with NumPy/SciPy only (Breslow tie handling) to avoid a new
dependency; the penalty is chosen inside each outer training fold by the
cross-validated partial log-likelihood of Verweij & van Houwelingen (1993).
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from scipy.optimize import minimize
from sklearn.experimental import enable_iterative_imputer  # noqa: F401  (registers IterativeImputer)
from sklearn.impute import IterativeImputer, SimpleImputer
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from .stats import harrell_c_index, paired_bootstrap_c_index

DEFAULT_ALPHAS: tuple[float, ...] = (0.01, 0.1, 1.0, 10.0, 100.0)


def _validate_survival(time: NDArray[np.float64], event: NDArray[np.bool_]) -> None:
    if time.ndim != 1 or event.ndim != 1 or time.size != event.size:
        raise ValueError("time and event must be 1-D arrays of equal length")
    if not np.all(np.isfinite(time)) or np.any(time < 0):
        raise ValueError("time must be finite and non-negative")


def cox_partial_loglik(
    beta: NDArray[np.float64],
    X: NDArray[np.float64],
    time: NDArray[np.float64],
    event: NDArray[np.bool_],
) -> tuple[float, NDArray[np.float64]]:
    """Breslow log partial likelihood and its gradient.

    l(b) = sum_{i: event} [ x_i b - log sum_{j: t_j >= t_i} exp(x_j b) ].
    """
    eta = X @ beta
    shift = float(np.max(eta)) if eta.size else 0.0
    w = np.exp(eta - shift)

    order = np.argsort(-time, kind="mergesort")  # descending time
    t_s = time[order]
    w_s = w[order]
    xw_s = X[order] * w_s[:, None]
    cum_w = np.cumsum(w_s)
    cum_xw = np.cumsum(xw_s, axis=0)
    # Breslow ties: risk set of a tied group = all subjects with t >= t_i, i.e. the
    # cumulative sum up to the LAST position of that time value in descending order.
    last_pos = np.searchsorted(-t_s, -t_s, side="right") - 1
    risk_w = cum_w[last_pos]
    risk_xw = cum_xw[last_pos]

    ev_s = event[order]
    if not np.any(ev_s):
        return 0.0, np.zeros_like(beta)
    loglik = float(np.sum(eta[order][ev_s] - (np.log(risk_w[ev_s]) + shift)))
    grad = np.sum(X[order][ev_s] - risk_xw[ev_s] / risk_w[ev_s, None], axis=0)
    return loglik, grad


def fit_cox_ridge(
    X: NDArray[np.float64],
    time: NDArray[np.float64],
    event: NDArray[np.bool_] | NDArray[np.int64],
    alpha: float = 1.0,
) -> NDArray[np.float64]:
    """Fit ``max_b l(b) - 0.5 * alpha * ||b||^2`` (X assumed standardised)."""
    X = np.asarray(X, dtype=np.float64)
    t = np.asarray(time, dtype=np.float64)
    e = np.asarray(event).astype(bool)
    _validate_survival(t, e)
    if X.ndim != 2 or X.shape[0] != t.size:
        raise ValueError("X must be 2-D with one row per subject")
    if not np.all(np.isfinite(X)):
        raise ValueError("X contains non-finite values; impute before fitting")
    if alpha < 0:
        raise ValueError("alpha must be non-negative")

    def _obj(b: NDArray[np.float64]) -> tuple[float, NDArray[np.float64]]:
        ll, g = cox_partial_loglik(b, X, t, e)
        return -ll + 0.5 * alpha * float(b @ b), -g + alpha * b

    res = minimize(_obj, np.zeros(X.shape[1]), jac=True, method="L-BFGS-B", options={"maxiter": 1000})
    if not res.success:
        raise RuntimeError(f"Cox ridge fit did not converge: {res.message}")
    return np.asarray(res.x, dtype=np.float64)


def cox_breslow_terms(
    beta: NDArray[np.float64],
    X: NDArray[np.float64],
    time: NDArray[np.float64],
    event: NDArray[np.bool_],
) -> dict[str, Any]:
    """Breslow log partial likelihood, score, observed information and Schoenfeld residuals.

    For each event i with risk set R_i = {j: t_j >= t_i} and weights w_j = exp(x_j b):
    xbar_i = sum w_j x_j / sum w_j, V_i = weighted covariance of x over R_i;
    information = sum_i V_i, Schoenfeld residual r_i = x_i - xbar_i (rows ordered as the
    events appear in ``np.flatnonzero(event)``). O(n_events * n * p^2); meant for small cohorts.
    """
    X = np.asarray(X, dtype=np.float64)
    eta = X @ beta
    p = X.shape[1]
    info = np.zeros((p, p))
    loglik = 0.0
    ev_idx = np.flatnonzero(event)
    resid = np.zeros((ev_idx.size, p))
    for k, i in enumerate(ev_idx):
        r = time >= time[i]
        shift = float(np.max(eta[r]))  # per-risk-set log-sum-exp shift (no underflow)
        w = np.exp(eta[r] - shift)
        sw = float(w.sum())
        xbar = (w @ X[r]) / sw
        xc = X[r] - xbar
        info += (xc * w[:, None]).T @ xc / sw
        resid[k] = X[i] - xbar
        loglik += float(eta[i] - (np.log(sw) + shift))
    grad = resid.sum(axis=0)
    return {"loglik": loglik, "grad": grad, "info": info, "schoenfeld": resid, "event_idx": ev_idx}


def fit_cox_wald(
    X: NDArray[np.float64],
    time: NDArray[np.float64],
    event: NDArray[np.bool_] | NDArray[np.int64],
    max_iter: int = 50,
    tol: float = 1e-9,
) -> dict[str, Any]:
    """Unpenalised Breslow Cox fit by Newton-Raphson (step halving) with Wald standard errors.

    Returns ``beta``, ``se``, ``cov`` (inverse observed information), ``loglik``,
    ``converged`` and ``n_iter``. Non-convergence or a singular information matrix is
    reported through ``converged=False`` (callers decide; nothing is silently replaced).
    """
    X = np.asarray(X, dtype=np.float64)
    t = np.asarray(time, dtype=np.float64)
    e = np.asarray(event).astype(bool)
    _validate_survival(t, e)
    if X.ndim != 2 or X.shape[0] != t.size or not np.all(np.isfinite(X)):
        raise ValueError("X must be finite, 2-D, one row per subject")
    if not e.any():
        raise ValueError("No events")
    beta = np.zeros(X.shape[1])
    terms = cox_breslow_terms(beta, X, t, e)
    converged = False
    it = 0
    for it in range(1, max_iter + 1):
        try:
            step = np.linalg.solve(terms["info"], terms["grad"])
        except np.linalg.LinAlgError:
            break
        lam = 1.0
        while lam > 1e-6:
            cand = cox_breslow_terms(beta + lam * step, X, t, e)
            if cand["loglik"] >= terms["loglik"] - 1e-12:
                break
            lam *= 0.5
        beta = beta + lam * step
        old_ll, terms = terms["loglik"], cand
        if abs(terms["loglik"] - old_ll) < tol and float(np.max(np.abs(lam * step))) < 1e-7:
            converged = True
            break
    try:
        cov = np.linalg.inv(terms["info"])
        se = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        cov, se, converged = np.full((X.shape[1],) * 2, np.nan), np.full(X.shape[1], np.nan), False
    if not np.all(np.isfinite(se)) or np.any(np.abs(beta) > 20):
        converged = False
    return {"beta": beta, "se": se, "cov": cov, "loglik": terms["loglik"], "converged": converged,
            "n_iter": it, "terms": terms}


def schoenfeld_ph_test(fit: dict[str, Any], time: NDArray[np.float64]) -> pd.DataFrame:
    """Grambsch-Therneau score test of proportional hazards, g(t) = rank of event time.

    Uses the scaled residuals s_k = d * V * r_k (d events, V = cov(beta)). Per covariate:
    chi2_j = (sum_k (g_k - gbar) s_kj)^2 / (d * V_jj * sum_k (g_k - gbar)^2), 1 df; global:
    chi2 = d * u' V u / sum (g - gbar)^2 with u = sum_k (g_k - gbar) r_k, p df. ``rho`` is the
    correlation between g and s_kj + beta_j. Diagnostic only (approximation of cox.zph).
    """
    from scipy import stats as st

    terms, V, b = fit["terms"], fit["cov"], fit["beta"]
    r = terms["schoenfeld"]
    d = r.shape[0]
    g = st.rankdata(np.asarray(time, dtype=np.float64)[terms["event_idx"]])
    gc = g - g.mean()
    sxx = float(gc @ gc)
    scaled = d * r @ V
    rows = []
    for j in range(r.shape[1]):
        chi2 = float((gc @ scaled[:, j]) ** 2 / (d * V[j, j] * sxx))
        rho = float(np.corrcoef(g, scaled[:, j] + b[j])[0, 1]) if d > 2 else float("nan")
        rows.append({"term_index": j, "rho": rho, "chi2": chi2, "df": 1, "p": float(st.chi2.sf(chi2, 1))})
    u = gc @ r
    chi2_g = float(d * u @ V @ u / sxx)
    rows.append({"term_index": -1, "rho": float("nan"), "chi2": chi2_g, "df": r.shape[1],
                 "p": float(st.chi2.sf(chi2_g, r.shape[1]))})
    return pd.DataFrame(rows)


def _make_preproc(imputer: str = "median", imputer_seed: int | None = None) -> Pipeline:
    """Imputation + standardisation, always fitted on the training split only.

    ``imputer="iterative"`` draws one stochastic imputation (chained equations with
    posterior sampling, ``IterativeImputer(sample_posterior=True)``) seeded by
    ``imputer_seed``; repeating with different seeds gives multiple imputations.
    The outcome is deliberately NOT used in the imputation model, so no test-fold
    outcome information can reach the test-fold predictors.
    """
    if imputer == "median":
        imp: Any = SimpleImputer(strategy="median")
    elif imputer == "iterative":
        imp = IterativeImputer(sample_posterior=True, max_iter=10, random_state=imputer_seed)
    else:
        raise ValueError(f"imputer must be 'median' or 'iterative', got {imputer!r}")
    return Pipeline([("imp", imp), ("scaler", StandardScaler())])


def select_alpha_cvpl(
    X: NDArray[np.float64],
    time: NDArray[np.float64],
    event: NDArray[np.bool_],
    alphas: tuple[float, ...] = DEFAULT_ALPHAS,
    n_splits: int = 3,
    seed: int = 42,
    imputer: str = "median",
    imputer_seed: int | None = None,
) -> float:
    """Pick the ridge penalty by cross-validated partial log-likelihood (CVPL).

    CVPL(alpha) = sum_k [ l(b_{-k}) - l_{-k}(b_{-k}) ], where b_{-k} is fitted without
    fold k; preprocessing is refitted inside every inner training split.
    """
    n_ev = int(np.sum(event))
    k = max(2, min(n_splits, n_ev, int(np.sum(~event)) if np.any(~event) else n_ev))
    skf = StratifiedKFold(n_splits=k, shuffle=True, random_state=seed)
    splits = list(skf.split(X, event.astype(int)))
    # Preprocessing is fitted once per inner training split (not per alpha): identical
    # separation, far fewer imputer fits.
    scores = np.zeros(len(alphas), dtype=np.float64)
    for tr, _te in splits:
        pre = _make_preproc(imputer, imputer_seed).fit(X[tr])
        X_all = pre.transform(X)
        X_tr = X_all[tr]
        for a_idx, a in enumerate(alphas):
            b = fit_cox_ridge(X_tr, time[tr], event[tr], alpha=a)
            ll_full, _ = cox_partial_loglik(b, X_all, time, event)
            ll_tr, _ = cox_partial_loglik(b, X_tr, time[tr], event[tr])
            scores[a_idx] += ll_full - ll_tr
    return float(alphas[int(np.argmax(scores))])


def evaluate_nested_cv_cox(
    df_subjects: pd.DataFrame,
    feature_sets: dict[str, list[str]],
    time_col: str,
    event_col: str,
    compare_pairs: list[tuple[str, str]],
    n_splits: int = 5,
    alphas: tuple[float, ...] = DEFAULT_ALPHAS,
    n_boot: int = 1000,
    seed: int = 42,
    imputer: str = "median",
    imputer_seed: int | None = None,
) -> tuple[pd.DataFrame, dict[str, NDArray[np.float64]]]:
    """Subject-level nested CV of ridge Cox models with Harrell C and paired bootstrap dC.

    Outer folds are stratified on the event indicator. Imputation, scaling and the
    penalty are fitted on outer-training data only. Reported C-indices:
    ``c_index_pooled`` (pooled out-of-fold linear predictors; fold scales may differ)
    and ``c_index_fold_mean`` (mean of within-fold C, scale-free). The paired
    bootstrap resamples subjects, keeping the fitted out-of-fold predictions fixed,
    so it does not include model-refitting variability.
    """
    sub = df_subjects.dropna(subset=[time_col, event_col]).reset_index(drop=True)
    t = sub[time_col].to_numpy(dtype=np.float64)
    e = sub[event_col].to_numpy().astype(bool)
    _validate_survival(t, e)
    n_ev = int(np.sum(e))
    if n_ev < 2 or int(np.sum(~e)) < 2:
        raise ValueError("Need at least 2 events and 2 censored subjects")
    k_outer = max(2, min(n_splits, n_ev, int(np.sum(~e))))
    splits = list(StratifiedKFold(n_splits=k_outer, shuffle=True, random_state=seed).split(sub, e.astype(int)))

    oof: dict[str, NDArray[np.float64]] = {}
    fold_c: dict[str, list[float]] = {}
    chosen_alpha: dict[str, list[float]] = {}
    for name, cols in feature_sets.items():
        missing = [c for c in cols if c not in sub.columns]
        if missing:
            raise KeyError(f"{name}: missing feature columns {missing}")
        X = sub[cols].to_numpy(dtype=np.float64)
        lp = np.empty(t.size, dtype=np.float64)
        fold_c[name], chosen_alpha[name] = [], []
        for f_idx, (tr, te) in enumerate(splits):
            a = select_alpha_cvpl(
                X[tr], t[tr], e[tr], alphas=alphas, seed=seed + f_idx, imputer=imputer, imputer_seed=imputer_seed
            )
            pre = _make_preproc(imputer, imputer_seed).fit(X[tr])
            b = fit_cox_ridge(pre.transform(X[tr]), t[tr], e[tr], alpha=a)
            lp[te] = pre.transform(X[te]) @ b
            fold_c[name].append(harrell_c_index(t[te], e[te], lp[te]))
            chosen_alpha[name].append(a)
        oof[name] = lp

    base_lookup = {ext: base for ext, base in compare_pairs}
    rows: list[dict[str, Any]] = []
    for name, cols in feature_sets.items():
        row: dict[str, Any] = {
            "model": name,
            "n_features": len(cols),
            "n_subjects": int(t.size),
            "n_events": n_ev,
            "n_outer_folds": k_outer,
            "c_index_pooled": harrell_c_index(t, e, oof[name]),
            "c_index_fold_mean": float(np.nanmean(fold_c[name])),
            "c_index_fold_sd": float(np.nanstd(fold_c[name], ddof=1)) if k_outer > 1 else float("nan"),
            "median_alpha": float(np.median(chosen_alpha[name])),
            "chosen_alphas": ";".join(f"{a:g}" for a in chosen_alpha[name]),
            "compared_vs": "",
            "delta_c": float("nan"),
            "delta_c_ci_low": float("nan"),
            "delta_c_ci_high": float("nan"),
            "delta_c_p": float("nan"),
            "delta_c_boot_se": float("nan"),
        }
        if name in base_lookup:
            base = base_lookup[name]
            cmp = paired_bootstrap_c_index(t, e, oof[base], oof[name], n_boot=n_boot, seed=seed)
            row.update(
                {
                    "compared_vs": base,
                    "delta_c": cmp["delta_c"],
                    "delta_c_ci_low": cmp["ci_low"],
                    "delta_c_ci_high": cmp["ci_high"],
                    "delta_c_p": cmp["p_value"],
                    "delta_c_boot_se": cmp.get("se", float("nan")),
                }
            )
        rows.append(row)
    return pd.DataFrame(rows), oof


def rubin_pool(estimates: NDArray[np.float64], variances: NDArray[np.float64], level: float = 0.95) -> dict[str, float]:
    """Pool per-imputation estimates with Rubin's rules (t reference, Rubin 1987 df).

    Total variance T = W + (1 + 1/m) B, with W the mean within-imputation variance and
    B the between-imputation variance; df = (m - 1) * (1 + W / ((1 + 1/m) B))^2.
    """
    from scipy import stats as _st

    q = np.asarray(estimates, dtype=np.float64)
    u = np.asarray(variances, dtype=np.float64)
    ok = np.isfinite(q) & np.isfinite(u)
    q, u = q[ok], u[ok]
    m = q.size
    if m < 2:
        raise ValueError("Need at least 2 finite imputations to pool")
    q_bar = float(np.mean(q))
    w = float(np.mean(u))
    b = float(np.var(q, ddof=1))
    t_var = w + (1.0 + 1.0 / m) * b
    if b <= 0:
        df = float("inf")
    else:
        df = (m - 1) * (1.0 + w / ((1.0 + 1.0 / m) * b)) ** 2
    crit = float(_st.t.ppf(0.5 + level / 2.0, df)) if np.isfinite(df) else float(_st.norm.ppf(0.5 + level / 2.0))
    se = float(np.sqrt(t_var))
    return {
        "estimate": q_bar,
        "se": se,
        "ci_low": q_bar - crit * se,
        "ci_high": q_bar + crit * se,
        "df": float(df),
        "within_var": w,
        "between_var": b,
        "fraction_missing_info": float((1.0 + 1.0 / m) * b / t_var) if t_var > 0 else 0.0,
        "m": float(m),
    }


def evaluate_mi_sensitivity_cox(
    df_subjects: pd.DataFrame,
    feature_sets: dict[str, list[str]],
    time_col: str,
    event_col: str,
    compare_pairs: list[tuple[str, str]],
    n_imputations: int = 20,
    n_splits: int = 5,
    alphas: tuple[float, ...] = DEFAULT_ALPHAS,
    n_boot: int = 500,
    seed: int = 42,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Multiple-imputation sensitivity analysis for the nested-CV Cox comparison.

    For k = 1..m the full nested CV is rerun with a stochastic chained-equations
    imputation fitted inside every training split (seed ``seed + k``; outer folds held
    fixed across imputations). Per-imputation delta-C uses the paired bootstrap SE as
    the within variance; estimates are pooled with Rubin's rules. Rows with a missing
    outcome or follow-up time are excluded (not imputed).
    Returns (pooled table, per-imputation table).
    """
    if n_imputations < 2:
        raise ValueError("n_imputations must be >= 2")
    per_imp: list[pd.DataFrame] = []
    for k in range(n_imputations):
        res, _ = evaluate_nested_cv_cox(
            df_subjects,
            feature_sets,
            time_col=time_col,
            event_col=event_col,
            compare_pairs=compare_pairs,
            n_splits=n_splits,
            alphas=alphas,
            n_boot=n_boot,
            seed=seed,
            imputer="iterative",
            imputer_seed=seed + 1000 + k,
        )
        res["imputation"] = k
        per_imp.append(res)
    df_all = pd.concat(per_imp, ignore_index=True)

    rows: list[dict[str, Any]] = []
    for name in feature_sets:
        sub = df_all[df_all["model"] == name]
        row: dict[str, Any] = {
            "model": name,
            "n_subjects": int(sub["n_subjects"].iloc[0]),
            "n_events": int(sub["n_events"].iloc[0]),
            "m_imputations": n_imputations,
            "c_index_pooled_mean": float(sub["c_index_pooled"].mean()),
            "c_index_fold_mean_mean": float(sub["c_index_fold_mean"].mean()),
            "compared_vs": str(sub["compared_vs"].iloc[0]),
        }
        if row["compared_vs"]:
            pooled = rubin_pool(sub["delta_c"].to_numpy(), sub["delta_c_boot_se"].to_numpy() ** 2)
            row.update(
                {
                    "delta_c": pooled["estimate"],
                    "delta_c_se": pooled["se"],
                    "delta_c_ci_low": pooled["ci_low"],
                    "delta_c_ci_high": pooled["ci_high"],
                    "rubin_df": pooled["df"],
                    "fraction_missing_info": pooled["fraction_missing_info"],
                }
            )
        rows.append(row)
    return pd.DataFrame(rows), df_all
