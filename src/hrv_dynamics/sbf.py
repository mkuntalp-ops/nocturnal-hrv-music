"""Spectral Band Flatness Contrast (SBF) via Wiener entropy of LF and HF bands."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.signal import welch

from .lhpac import _resample_rr


def _spectral_flatness(psd_band: NDArray[np.float64]) -> float:
    """Compute Wiener entropy (geometric mean / arithmetic mean) in (0, 1]."""
    if psd_band.size < 2:
        return float("nan")
    arith = float(np.mean(psd_band))
    if arith <= 1e-18:
        return float("nan")
    clipped = np.maximum(psd_band, 1e-18)
    geom = float(np.exp(np.mean(np.log(clipped))))
    return min(1.0, max(0.0, geom / arith))


def compute_sbf(
    rr: NDArray[np.float64] | list[float],
    fs: float = 4.0,
    lf_band: tuple[float, float] = (0.04, 0.15),
    hf_band: tuple[float, float] = (0.15, 0.40),
) -> dict[str, float]:
    """Compute Wiener spectral flatness in LF and HF bands and their contrast ``sf_lf - sf_hf``."""
    arr = np.asarray(rr, dtype=np.float64)
    if arr.size < 30 or float(np.std(arr)) < 1e-12:
        return {"sf_lf": float("nan"), "sf_hf": float("nan"), "sbf_contrast": float("nan")}

    sig = _resample_rr(arr, fs=fs)
    if sig.size < int(60 * fs):
        return {"sf_lf": float("nan"), "sf_hf": float("nan"), "sbf_contrast": float("nan")}

    nperseg = min(sig.size, 1024)
    freqs, psd = welch(sig, fs=fs, window="hann", nperseg=nperseg, noverlap=nperseg // 2)

    lf_mask = (freqs >= lf_band[0]) & (freqs <= lf_band[1])
    hf_mask = (freqs > hf_band[0]) & (freqs <= hf_band[1])

    sf_lf = _spectral_flatness(psd[lf_mask])
    sf_hf = _spectral_flatness(psd[hf_mask])
    contrast = sf_lf - sf_hf if not (np.isnan(sf_lf) or np.isnan(sf_hf)) else float("nan")
    return {
        "sf_lf": float(sf_lf),
        "sf_hf": float(sf_hf),
        "sbf_contrast": float(contrast),
    }
