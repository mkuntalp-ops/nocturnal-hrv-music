"""Poincaré Flow Curl (PFC) and time-reversal-antisymmetric flow metrics."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from .surrogates import iaaft_surrogate


def _estimate_poincare_fields(
    z: NDArray[np.float64],
    grid_pts: NDArray[np.float64],
    bw: float,
    lag: int = 1,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Estimate smooth 2D displacement vector field and kernel occupancy on a grid."""
    x = z[: -2 * lag]
    y = z[lag:-lag]
    vx = z[lag:-lag] - z[: -2 * lag]
    vy = z[2 * lag :] - z[lag:-lag]

    # Separable Gaussian kernel Nadaraya-Watson regression on (K, K) grid.
    wx = np.exp(-0.5 * ((grid_pts[None, :] - x[:, None]) / bw) ** 2)  # (M, K)
    wy = np.exp(-0.5 * ((grid_pts[None, :] - y[:, None]) / bw) ** 2)  # (M, K)

    weights = wy.T @ wx  # axis 0 -> y, axis 1 -> x
    vx_field = ((wy * vx[:, None]).T @ wx) / (weights + 1e-12)
    vy_field = ((wy * vy[:, None]).T @ wx) / (weights + 1e-12)
    return vx_field, vy_field, weights


def _curl_and_div(
    vx_field: NDArray[np.float64],
    vy_field: NDArray[np.float64],
    grid_pts: NDArray[np.float64],
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Compute 2D curl (dvy/dx - dvx/dy) and divergence (dvx/dx + dvy/dy)."""
    dvy_dy, dvy_dx = np.gradient(vy_field, grid_pts, grid_pts)
    dvx_dy, dvx_dx = np.gradient(vx_field, grid_pts, grid_pts)
    curl = dvy_dx - dvx_dy
    div = dvx_dx + dvy_dy
    return curl, div


def compute_pfc(
    rr: NDArray[np.float64] | list[float],
    grid_size: int = 12,
    grid_limit: float = 2.5,
    bw: float = 0.55,
    lag: int = 1,
) -> dict[str, float]:
    """Compute time-reversal-antisymmetric Poincaré Flow Curl (PFC) metrics.

    In a standardized lag-m Poincaré embedding (RR_n, RR_{n+m}), a linear stationary
    AR(2) process yields constant curl and divergence even though it is strictly
    time-reversible (at lag 1, white noise yields curl = -1, div = -2).
    Subtracting the time-reversed flow's curl removes this reversible linear bias
    and isolates genuine non-equilibrium / nonlinear time-irreversibility.
    """
    if lag < 1:
        raise ValueError(f"lag must be >= 1, got {lag}")
    arr = np.asarray(rr, dtype=np.float64)
    if arr.size < max(10, 4 * lag + 4):
        return {
            "pfc_rms": float("nan"),
            "pfc_net": float("nan"),
            "pfc_div_rms": float("nan"),
            "pfc_naive_curl": float("nan"),
            "pfc_naive_div": float("nan"),
        }

    std = float(np.std(arr, ddof=1))
    if std < 1e-12:
        return {
            "pfc_rms": 0.0,
            "pfc_net": 0.0,
            "pfc_div_rms": 0.0,
            "pfc_naive_curl": 0.0,
            "pfc_naive_div": 0.0,
        }

    z = (arr - float(np.mean(arr))) / std
    z_rev = z[::-1]
    grid_pts = np.linspace(-grid_limit, grid_limit, grid_size)

    vx_f, vy_f, w_f = _estimate_poincare_fields(z, grid_pts, bw, lag=lag)
    vx_r, vy_r, w_r = _estimate_poincare_fields(z_rev, grid_pts, bw, lag=lag)

    curl_f, div_f = _curl_and_div(vx_f, vy_f, grid_pts)
    curl_r, div_r = _curl_and_div(vx_r, vy_r, grid_pts)

    w_sym = 0.5 * (w_f + w_r)
    max_w = float(np.max(w_sym))
    thresh = max(0.5, 0.02 * max_w)
    valid = (w_f >= thresh) & (w_r >= thresh)
    if not np.any(valid):
        valid = w_sym > 0

    p_sym = np.where(valid, w_sym, 0.0)
    p_sym /= float(np.sum(p_sym))

    p_fwd = np.where(w_f >= thresh, w_f, 0.0)
    if float(np.sum(p_fwd)) <= 0:
        p_fwd = w_f.copy()
    p_fwd /= float(np.sum(p_fwd))

    curl_diff = curl_f - curl_r
    div_diff = div_f - div_r

    return {
        "pfc_rms": float(np.sqrt(np.sum(p_sym * (curl_diff ** 2)))),
        "pfc_net": float(np.sum(p_sym * curl_diff)),
        "pfc_div_rms": float(np.sqrt(np.sum(p_sym * (div_diff ** 2)))),
        "pfc_naive_curl": float(np.sum(p_fwd * curl_f)),
        "pfc_naive_div": float(np.sum(p_fwd * div_f)),
    }


def compute_pfc_multilag(
    rr: NDArray[np.float64] | list[float],
    lags: tuple[int, ...] = (1, 2),
    grid_size: int = 12,
    grid_limit: float = 2.5,
    bw: float = 0.55,
) -> dict[str, float]:
    """Compute Poincaré Flow Curl across multiple integer beat lags and their mean."""
    if not lags:
        raise ValueError("lags must be non-empty")

    out: dict[str, float] = {}
    rms_vals: list[float] = []
    for lag in lags:
        res = compute_pfc(rr, grid_size=grid_size, grid_limit=grid_limit, bw=bw, lag=int(lag))
        if int(lag) == 1:
            out.update(res)
        out[f"pfc_rms_lag{int(lag)}"] = res["pfc_rms"]
        out[f"pfc_net_lag{int(lag)}"] = res["pfc_net"]
        out[f"pfc_div_rms_lag{int(lag)}"] = res["pfc_div_rms"]
        if np.isfinite(res["pfc_rms"]):
            rms_vals.append(res["pfc_rms"])

    out["pfc_rms_multi"] = float(np.mean(rms_vals)) if rms_vals else float("nan")
    return out


def pfc_with_iaaft(
    rr: NDArray[np.float64] | list[float],
    n_surrogates: int = 50,
    rng: np.random.Generator | int | None = None,
    **kwargs: float | int,
) -> dict[str, float]:
    """Evaluate repaired ``pfc_rms`` and naive ``pfc_naive_curl`` against IAAFT surrogates."""
    obs = compute_pfc(rr, **kwargs)
    gen = np.random.default_rng(rng) if not isinstance(rng, np.random.Generator) else rng

    surr_rms = np.empty(n_surrogates, dtype=np.float64)
    surr_naive = np.empty(n_surrogates, dtype=np.float64)
    for k in range(n_surrogates):
        s_rr = iaaft_surrogate(rr, rng=gen)
        res = compute_pfc(s_rr, **kwargs)
        surr_rms[k] = res["pfc_rms"]
        surr_naive[k] = res["pfc_naive_curl"]

    sd_rms = float(np.std(surr_rms, ddof=1))
    z_rms = (obs["pfc_rms"] - float(np.mean(surr_rms))) / sd_rms if sd_rms > 1e-12 else 0.0
    p_rms = float((np.sum(surr_rms >= obs["pfc_rms"]) + 1.0) / (n_surrogates + 1.0))

    sd_naive = float(np.std(surr_naive, ddof=1))
    z_naive = (
        abs(obs["pfc_naive_curl"] - float(np.mean(surr_naive))) / sd_naive
        if sd_naive > 1e-12
        else 0.0
    )
    p_naive = float(
        (
            np.sum(
                np.abs(surr_naive - np.mean(surr_naive))
                >= abs(obs["pfc_naive_curl"] - np.mean(surr_naive))
            )
            + 1.0
        )
        / (n_surrogates + 1.0)
    )

    obs.update(
        {
            "pfc_z_iaaft": float(z_rms),
            "pfc_p_iaaft": p_rms,
            "pfc_naive_z_iaaft": float(z_naive),
            "pfc_naive_p_iaaft": p_naive,
        }
    )
    return obs
