"""LF-HF Phase-Amplitude Coupling (LH-PAC) with surrogate and harmonic diagnostics."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.interpolate import PchipInterpolator
from scipy.signal import butter, detrend, hilbert, sosfiltfilt, welch

from .surrogates import circular_shift_surrogates, iaaft_surrogate


def _resample_rr(rr: NDArray[np.float64], fs: float = 4.0) -> NDArray[np.float64]:
    """Uniformly resample RR intervals (ms) using shape-preserving PCHIP."""
    t_beats = (np.cumsum(rr) - rr[0]) / 1000.0
    duration = float(t_beats[-1])
    if duration <= 2.0:
        return np.array([], dtype=np.float64)
    n_uni = int(np.floor(duration * fs)) + 1
    t_uni = np.arange(n_uni, dtype=np.float64) / fs
    interp = PchipInterpolator(t_beats, rr)
    return detrend(interp(t_uni), type="linear")


def _tort_modulation_index(
    amp: NDArray[np.float64],
    phase: NDArray[np.float64],
    n_bins: int = 18,
) -> float:
    """Compute normalized KL-divergence Tort Modulation Index in [0, 1]."""
    wrapped = np.mod(phase + np.pi, 2.0 * np.pi)
    bin_idx = np.minimum((wrapped / (2.0 * np.pi) * n_bins).astype(np.int64), n_bins - 1)
    counts = np.bincount(bin_idx, minlength=n_bins).astype(np.float64)
    valid = counts > 0
    n_eff = int(np.sum(valid))
    if n_eff <= 1:
        return 0.0

    sums = np.bincount(bin_idx, weights=amp, minlength=n_bins).astype(np.float64)
    mean_amp = np.zeros(n_bins, dtype=np.float64)
    mean_amp[valid] = sums[valid] / counts[valid]
    total = float(np.sum(mean_amp))
    if total <= 1e-12:
        return 0.0

    probs = mean_amp[valid] / total
    nonzero = probs > 0
    ent = -float(np.sum(probs[nonzero] * np.log(probs[nonzero])))
    return max(0.0, (np.log(float(n_eff)) - ent) / np.log(float(n_eff)))


def compute_lhpac(
    rr: NDArray[np.float64] | list[float],
    fs: float = 4.0,
    lf_band: tuple[float, float] = (0.04, 0.12),
    hf_band: tuple[float, float] = (0.15, 0.40),
    n_bins: int = 18,
    n_surrogates: int = 200,
    rng: np.random.Generator | int | None = None,
) -> dict[str, float | bool]:
    """Compute intrinsic LF-phase to HF-amplitude coupling within an RR series.

    Defaults use sideband-safe LF ``(0.04, 0.12) Hz`` and HF ``(0.15, 0.40) Hz``
    bands, circular-shift surrogate z-scoring, and an Aru et al. (2014) harmonic
    phase-locking check to flag non-sinusoidal sawtooth LF artifacts.
    """
    arr = np.asarray(rr, dtype=np.float64)
    nan_res: dict[str, float | bool] = {
        "lhpac_mi": float("nan"),
        "lhpac_mvl": float("nan"),
        "lhpac_z_shift": float("nan"),
        "lhpac_p_shift": float("nan"),
        "lhpac_harmonic_ratio": float("nan"),
        "lhpac_harmonic_ppl": float("nan"),
        "lhpac_harmonic_flag": False,
    }
    if arr.size < 30 or float(np.std(arr)) < 1e-12:
        return nan_res

    sig = _resample_rr(arr, fs=fs)
    if sig.size < int(60 * fs):  # Require at least 60 s for 0.04 Hz filtering
        return nan_res

    sos_lf = butter(4, lf_band, btype="bandpass", fs=fs, output="sos")
    sos_hf = butter(4, hf_band, btype="bandpass", fs=fs, output="sos")
    x_lf = sosfiltfilt(sos_lf, sig)
    x_hf = sosfiltfilt(sos_hf, sig)

    trim = min(int(10 * fs), sig.size // 10)
    if sig.size - 2 * trim < 32:
        return nan_res

    ana_lf = hilbert(x_lf)[trim:-trim]
    ana_hf = hilbert(x_hf)[trim:-trim]

    phi_lf = np.angle(ana_lf)
    phi_hf = np.angle(ana_hf)
    amp_hf = np.abs(ana_hf)

    mi = _tort_modulation_index(amp_hf, phi_lf, n_bins=n_bins)
    rms_amp = float(np.sqrt(np.mean(amp_hf ** 2)))
    mvl = float(np.abs(np.mean(amp_hf * np.exp(1j * phi_lf))) / rms_amp) if rms_amp > 1e-12 else 0.0

    surr_mi = circular_shift_surrogates(
        amp_hf, phi_lf, n_bins=n_bins, n_surrogates=n_surrogates, rng=rng
    )
    surr_sd = float(np.std(surr_mi, ddof=1))
    z_shift = (mi - float(np.mean(surr_mi))) / surr_sd if surr_sd > 1e-12 else 0.0
    p_shift = float((np.sum(surr_mi >= mi) + 1.0) / (n_surrogates + 1.0))

    # Aru et al. (2014) harmonic diagnostic: integer peak ratio + 1:k phase locking.
    nperseg = min(sig.size, int(256 * fs))
    freqs, psd = welch(sig, fs=fs, nperseg=nperseg, noverlap=nperseg // 2)
    lf_mask = (freqs >= lf_band[0]) & (freqs <= lf_band[1])
    hf_mask = (freqs >= hf_band[0]) & (freqs <= hf_band[1])
    f_lf_peak = float(freqs[lf_mask][np.argmax(psd[lf_mask])]) if np.any(lf_mask) else 0.08
    f_hf_peak = float(freqs[hf_mask][np.argmax(psd[hf_mask])]) if np.any(hf_mask) else 0.25
    harm_ratio = f_hf_peak / f_lf_peak if f_lf_peak > 1e-9 else float("nan")

    ppl_vals = [
        float(np.abs(np.mean(np.exp(1j * (phi_hf - k * phi_lf)))))
        for k in (2, 3, 4)
    ]
    max_ppl = max(ppl_vals)
    min_int_dist = min(abs(f_hf_peak - k * f_lf_peak) for k in (2, 3, 4))
    harmonic_flag = bool(max_ppl > 0.35 or (min_int_dist <= 0.015 and max_ppl > 0.20))

    return {
        "lhpac_mi": float(mi),
        "lhpac_mvl": float(mvl),
        "lhpac_z_shift": float(z_shift),
        "lhpac_p_shift": float(p_shift),
        "lhpac_harmonic_ratio": float(harm_ratio),
        "lhpac_harmonic_ppl": float(max_ppl),
        "lhpac_harmonic_flag": harmonic_flag,
    }


def lhpac_with_iaaft(
    rr: NDArray[np.float64] | list[float],
    n_iaaft: int = 40,
    rng: np.random.Generator | int | None = None,
    **kwargs: object,
) -> dict[str, float | bool]:
    """Evaluate LH-PAC Modulation Index against IAAFT surrogates of the RR series."""
    gen = np.random.default_rng(rng) if not isinstance(rng, np.random.Generator) else rng
    obs = compute_lhpac(rr, rng=gen, **kwargs)  # type: ignore[arg-type]
    if np.isnan(float(obs["lhpac_mi"])):
        obs["lhpac_z_iaaft"] = float("nan")
        obs["lhpac_p_iaaft"] = float("nan")
        return obs

    surr_mis = np.empty(n_iaaft, dtype=np.float64)
    for k in range(n_iaaft):
        s_rr = iaaft_surrogate(rr, rng=gen)
        # Skip inner shift surrogates for speed during IAAFT loop.
        res = compute_lhpac(s_rr, n_surrogates=10, rng=gen, **kwargs)  # type: ignore[arg-type]
        surr_mis[k] = float(res["lhpac_mi"])

    sd = float(np.std(surr_mis, ddof=1))
    obs_mi = float(obs["lhpac_mi"])
    z_iaaft = (obs_mi - float(np.mean(surr_mis))) / sd if sd > 1e-12 else 0.0
    p_iaaft = float((np.sum(surr_mis >= obs_mi) + 1.0) / (n_iaaft + 1.0))

    obs["lhpac_z_iaaft"] = float(z_iaaft)
    obs["lhpac_p_iaaft"] = p_iaaft
    return obs
