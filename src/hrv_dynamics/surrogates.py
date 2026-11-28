"""Surrogate data generators for nonlinearity and phase-amplitude null testing."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray


def _get_rng(rng: np.random.Generator | int | None) -> np.random.Generator:
    if isinstance(rng, np.random.Generator):
        return rng
    return np.random.default_rng(rng)


def phase_randomized_surrogate(
    x: NDArray[np.float64] | list[float],
    rng: np.random.Generator | int | None = None,
) -> NDArray[np.float64]:
    """Generate a Fourier phase-randomized surrogate preserving power spectrum."""
    arr = np.asarray(x, dtype=np.float64)
    n = arr.size
    if n < 4:
        return arr.copy()
    gen = _get_rng(rng)
    mean = float(np.mean(arr))
    centered = arr - mean
    fft_vals = np.fft.rfft(centered)
    mag = np.abs(fft_vals)

    phases = np.angle(fft_vals).copy()
    # Keep DC (0) and Nyquist (if n is even) unrandomized so irfft stays exact.
    end_idx = (n // 2) if (n % 2 == 0) else (n // 2 + 1)
    if end_idx > 1:
        phases[1:end_idx] = gen.uniform(-np.pi, np.pi, size=end_idx - 1)

    surr_fft = mag * np.exp(1j * phases)
    surr = np.fft.irfft(surr_fft, n=n) + mean
    return surr


def iaaft_surrogate(
    x: NDArray[np.float64] | list[float],
    max_iter: int = 100,
    rng: np.random.Generator | int | None = None,
) -> NDArray[np.float64]:
    """Generate an Iterative Amplitude Adjusted Fourier Transform (IAAFT) surrogate.

    Preserves the exact amplitude distribution (sorted values) and closely matches
    the linear power spectrum of ``x`` (Schreiber & Schmitz, 1996).
    """
    arr = np.asarray(x, dtype=np.float64)
    n = arr.size
    if n < 4:
        return arr.copy()
    gen = _get_rng(rng)

    sorted_x = np.sort(arr)
    target_mag = np.abs(np.fft.rfft(arr))

    # Start from a random permutation of the empirical values.
    surr = arr[gen.permutation(n)].copy()
    prev_ranks = np.argsort(np.argsort(surr))

    for _ in range(max_iter):
        fft_cur = np.fft.rfft(surr)
        phases = np.angle(fft_cur)
        # Enforce target Fourier amplitudes while keeping current phases.
        matched_spec = np.fft.irfft(target_mag * np.exp(1j * phases), n=n)
        # Rank-order back onto the exact empirical amplitude distribution.
        order = np.argsort(matched_spec, kind="mergesort")
        surr = np.empty_like(sorted_x)
        surr[order] = sorted_x

        ranks = np.empty(n, dtype=np.int64)
        ranks[order] = np.arange(n)
        if np.array_equal(ranks, prev_ranks):
            break
        prev_ranks = ranks

    return surr


def circular_shift_surrogates(
    amp: NDArray[np.float64],
    phase: NDArray[np.float64],
    n_bins: int = 18,
    n_surrogates: int = 200,
    min_shift_frac: float = 0.1,
    rng: np.random.Generator | int | None = None,
) -> NDArray[np.float64]:
    """Compute Tort Modulation Index values under random circular shifts of ``amp``.

    Preserves autocorrelation and marginal cycle shapes of both ``amp`` and ``phase``
    while destroying true phase-amplitude temporal alignment.
    """
    amp_arr = np.asarray(amp, dtype=np.float64)
    phase_arr = np.asarray(phase, dtype=np.float64)
    length = amp_arr.size
    if length < 20:
        return np.zeros(n_surrogates, dtype=np.float64)

    gen = _get_rng(rng)
    # Map phase in [-pi, pi] to bin indices [0, n_bins - 1].
    wrapped = np.mod(phase_arr + np.pi, 2.0 * np.pi)
    bin_idx = np.minimum((wrapped / (2.0 * np.pi) * n_bins).astype(np.int64), n_bins - 1)
    bin_counts = np.bincount(bin_idx, minlength=n_bins).astype(np.float64)
    valid_bins = bin_counts > 0
    bin_masks = [bin_idx == b for b in range(n_bins)]

    min_shift = max(1, int(round(min_shift_frac * length)))
    max_shift = max(min_shift + 1, length - min_shift)
    shifts = gen.integers(min_shift, max_shift, size=n_surrogates)

    base_idx = np.arange(length)[None, :]
    shifted_idx = (base_idx - shifts[:, None]) % length
    amp_shifted = amp_arr[shifted_idx]  # shape: (n_surrogates, length)

    mean_amps = np.zeros((n_surrogates, n_bins), dtype=np.float64)
    for b in range(n_bins):
        if valid_bins[b]:
            mean_amps[:, b] = amp_shifted[:, bin_masks[b]].mean(axis=1)

    denom = np.sum(mean_amps, axis=1, keepdims=True)
    denom = np.where(denom > 0, denom, 1.0)
    probs = mean_amps / denom

    # Shannon entropy and KL divergence vs uniform distribution over visited bins.
    n_eff = int(np.sum(valid_bins))
    if n_eff <= 1:
        return np.zeros(n_surrogates, dtype=np.float64)

    with np.errstate(divide="ignore", invalid="ignore"):
        terms = np.where(probs > 0, probs * np.log(probs), 0.0)
    ent = -np.sum(terms, axis=1)
    mi_surr = np.maximum(0.0, (np.log(float(n_eff)) - ent) / np.log(float(n_eff)))
    return mi_surr
