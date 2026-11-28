"""Linear, Poincaré, asymmetry, and established nonlinear HRV baseline metrics."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.signal import welch
from scipy.spatial import cKDTree

from .ert import compute_ert
from .lhpac import _resample_rr, compute_lhpac_robust, lhpac_with_iaaft
from .otia import compute_otia
from .pfc import compute_pfc_multilag, pfc_with_iaaft
from .sbf import compute_sbf


def _band_power(freqs: NDArray[np.float64], psd: NDArray[np.float64], fmin: float, fmax: float) -> float:
    mask = (freqs >= fmin) & (freqs <= fmax)
    if np.sum(mask) < 2:
        return 0.0
    return float(np.trapezoid(psd[mask], freqs[mask]))


def _sample_entropy(arr: NDArray[np.float64], m: int = 2, r_frac: float = 0.2) -> float:
    n = arr.size
    sd = float(np.std(arr, ddof=1))
    if n < m + 5 or sd < 1e-12:
        return float("nan")
    tol = r_frac * sd
    n_templates = n - m
    emb_m = np.lib.stride_tricks.sliding_window_view(arr, m)[:n_templates]
    emb_mp1 = np.lib.stride_tricks.sliding_window_view(arr, m + 1)[:n_templates]

    tree_m = cKDTree(emb_m)
    tree_mp1 = cKDTree(emb_mp1)
    # Count ordered pairs within Chebyshev tolerance excluding self-matches.
    b_cnt = tree_m.count_neighbors(tree_m, r=tol, p=np.inf) - n_templates
    a_cnt = tree_mp1.count_neighbors(tree_mp1, r=tol, p=np.inf) - n_templates
    if b_cnt <= 0 or a_cnt <= 0:
        return float("nan")
    return float(-np.log(a_cnt / b_cnt))


def _permutation_entropy_d3(arr: NDArray[np.float64]) -> float:
    if arr.size < 10:
        return float("nan")
    win = np.lib.stride_tricks.sliding_window_view(arr, 3)
    ranks = np.argsort(np.argsort(win, axis=1, kind="stable"), axis=1)
    codes = ranks[:, 0] * 9 + ranks[:, 1] * 3 + ranks[:, 2]
    counts = np.bincount(codes)
    counts = counts[counts > 0]
    probs = counts.astype(np.float64) / float(win.shape[0])
    ent = -float(np.sum(probs * np.log2(probs)))
    return float(ent / np.log2(6.0))


def _dfa_alpha1(arr: NDArray[np.float64], min_box: int = 4, max_box: int = 16) -> float:
    n = arr.size
    if n < 32 or float(np.std(arr)) < 1e-12:
        return float("nan")
    y = np.cumsum(arr - np.mean(arr))
    scales = np.arange(min_box, min(max_box + 1, n // 4))
    if scales.size < 3:
        return float("nan")

    flucts = []
    valid_scales = []
    for s in scales:
        n_boxes = n // s
        if n_boxes < 2:
            continue
        seg = y[: n_boxes * s].reshape(n_boxes, s)
        x = np.arange(s, dtype=np.float64)
        x_c = x - np.mean(x)
        denom = float(np.sum(x_c ** 2))
        slopes = (seg @ x_c) / denom
        intercepts = np.mean(seg, axis=1) - slopes * float(np.mean(x))
        trend = slopes[:, None] * x[None, :] + intercepts[:, None]
        rms = float(np.sqrt(np.mean((seg - trend) ** 2)))
        if rms > 1e-12:
            flucts.append(rms)
            valid_scales.append(s)

    if len(valid_scales) < 3:
        return float("nan")
    slope, _ = np.polyfit(np.log(valid_scales), np.log(flucts), 1)
    return float(slope)


def _deceleration_capacity(arr: NDArray[np.float64]) -> float:
    n = arr.size
    if n < 10:
        return float("nan")
    anchors = []
    for i in range(2, n - 1):
        if arr[i] > arr[i - 1]:
            rel = abs(arr[i] - arr[i - 1]) / max(abs(arr[i - 1]), 1.0)
            if rel < 0.25:
                anchors.append(i)
    if not anchors:
        return 0.0
    idx = np.asarray(anchors, dtype=np.int64)
    return float(np.mean((arr[idx] + arr[idx + 1] - arr[idx - 1] - arr[idx - 2]) / 4.0))


def compute_baselines(rr: NDArray[np.float64] | list[float]) -> dict[str, float]:
    """Compute 19 standard linear, Poincaré, asymmetry, and nonlinear HRV baselines."""
    arr = np.asarray(rr, dtype=np.float64)
    n = arr.size
    diff = np.diff(arr)

    mean_rr = float(np.mean(arr))
    sdnn = float(np.std(arr, ddof=1))
    rmssd = float(np.sqrt(np.mean(diff ** 2)))
    pnn50 = float(100.0 * np.mean(np.abs(diff) > 50.0))

    sd1 = float(np.std(diff, ddof=1) / np.sqrt(2.0))
    sd2_sq = max(0.0, 2.0 * float(np.var(arr, ddof=1)) - 0.5 * float(np.var(diff, ddof=1)))
    sd2 = float(np.sqrt(sd2_sq))
    sd1_sd2 = float(sd1 / sd2) if sd2 > 1e-12 else float("nan")

    # Frequency domain (4 Hz Welch).
    sig = _resample_rr(arr, fs=4.0)
    if sig.size >= 128:
        nperseg = min(sig.size, 1024)
        freqs, psd = welch(sig, fs=4.0, window="hann", nperseg=nperseg, noverlap=nperseg // 2)
        lf_power = _band_power(freqs, psd, 0.04, 0.15)
        hf_power = _band_power(freqs, psd, 0.15, 0.40)
        lf_hf_ratio = float(lf_power / hf_power) if hf_power > 1e-12 else float("nan")
    else:
        lf_power = float("nan")
        hf_power = float("nan")
        lf_hf_ratio = float("nan")

    # Poincaré asymmetry indices (Porta, Guzik, Yan AI) and Karmakar CCM.
    x = arr[:-1]
    y = arr[1:]
    delta = y - x
    off_mask = np.abs(delta) > 1e-12
    above_mask = delta > 1e-12
    below_mask = delta < -1e-12

    n_off = int(np.sum(off_mask))
    porta_pi = float(np.sum(below_mask) / n_off) if n_off > 0 else 0.5

    d_sq = 0.5 * (delta ** 2)
    denom_d = float(np.sum(d_sq[off_mask]))
    guzik_gi = float(np.sum(d_sq[above_mask]) / denom_d) if denom_d > 1e-12 else 0.5

    # Yan et al. (2017) sector Area Index: S_i = 0.5 * |pi/4 - atan(y/x)| * (x^2 + y^2).
    if n_off > 0:
        theta = np.arctan2(y[off_mask], x[off_mask])
        r_theta = np.abs(0.25 * np.pi - theta)
        r_sq = x[off_mask] ** 2 + y[off_mask] ** 2
        sectors = 0.5 * r_theta * r_sq
        above_off = above_mask[off_mask]
        denom_s = float(np.sum(sectors))
        yan_ai = float(np.sum(sectors[above_off]) / denom_s) if denom_s > 1e-12 else 0.5
    else:
        yan_ai = 0.5

    # Karmakar et al. (2009) Complex Correlation Measure (CCM).
    if n >= 4 and sd1 * sd2 > 1e-12:
        px = arr[:-1]
        py = arr[1:]
        areas = 0.5 * (
            (px[1:-1] - px[:-2]) * (py[2:] - py[:-2])
            - (py[1:-1] - py[:-2]) * (px[2:] - px[:-2])
        )
        cn = np.pi * sd1 * sd2
        ccm = float(np.mean(np.abs(areas)) / cn)
        ccm_signed = float(np.mean(areas) / cn)
    else:
        ccm = float("nan")
        ccm_signed = float("nan")

    return {
        "mean_rr": mean_rr,
        "sdnn": sdnn,
        "rmssd": rmssd,
        "pnn50": pnn50,
        "lf_power": lf_power,
        "hf_power": hf_power,
        "lf_hf_ratio": lf_hf_ratio,
        "sd1": sd1,
        "sd2": sd2,
        "sd1_sd2": sd1_sd2,
        "ccm": ccm,
        "ccm_signed": ccm_signed,
        "porta_pi": porta_pi,
        "guzik_gi": guzik_gi,
        "yan_ai": yan_ai,
        "sampen": _sample_entropy(arr),
        "pe_d3": _permutation_entropy_d3(arr),
        "dfa_alpha1": _dfa_alpha1(arr),
        "dc": _deceleration_capacity(arr),
    }


def compute_all_metrics(
    rr: NDArray[np.float64] | list[float],
    include_iaaft: bool = False,
    n_iaaft: int = 40,
    rng: np.random.Generator | int | None = None,
) -> dict[str, float | bool]:
    """Compute all 5 candidate metrics and 19 baseline HRV indices."""
    gen = np.random.default_rng(rng) if not isinstance(rng, np.random.Generator) else rng
    out: dict[str, float | bool] = {}
    out.update(compute_baselines(rr))
    if include_iaaft:
        out.update(compute_pfc_multilag(rr, lags=(1, 2)))
        out.update(pfc_with_iaaft(rr, n_surrogates=n_iaaft, rng=gen))
        out.update(lhpac_with_iaaft(rr, n_iaaft=n_iaaft, rng=gen))
    else:
        out.update(compute_pfc_multilag(rr, lags=(1, 2)))
    # RR-domain LH-PAC (legacy keys), HR-domain arm (lhpac_hr_*) and the domain-robust
    # combination (lhpac_robust_mi, lhpac_robust_p). In the IAAFT branch the RR-domain
    # keys from lhpac_with_iaaft are kept and only the HR/robust keys are added.
    pac = compute_lhpac_robust(rr, rng=gen)
    for key, val in pac.items():
        if include_iaaft and key in out:
            continue
        out[key] = val
    out.update(compute_otia(rr))
    out.update(compute_sbf(rr))
    out.update(compute_ert(rr))
    return out
