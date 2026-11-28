"""Synthetic RR-interval generators (G1-G6) for controlled dynamical validation."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray


def _get_rng(rng: np.random.Generator | int | None) -> np.random.Generator:
    if isinstance(rng, np.random.Generator):
        return rng
    return np.random.default_rng(rng)


def _ipfm_sample(
    mod_signal: NDArray[np.float64],
    fs: float,
    mean_rr: float,
    n_beats: int,
) -> NDArray[np.float64]:
    """Generate beat-to-beat RR intervals from a continuous autonomic drive via IPFM."""
    mean_hr = 1000.0 / mean_rr  # Hz
    # Instantaneous heart rate modulation (Hz): positive mod lengthens RR -> reduces HR.
    inst_rate = np.maximum(0.35, mean_hr * (1.0 - mod_signal / mean_rr))
    phase = np.cumsum(inst_rate) / fs
    target_beats = np.arange(1, n_beats + 2, dtype=np.float64)
    t_grid = np.arange(mod_signal.size, dtype=np.float64) / fs
    if phase[-1] < target_beats[-1]:
        raise ValueError("Continuous drive too short for requested n_beats.")
    t_beats = np.interp(target_beats, phase, t_grid)
    rr = np.diff(t_beats) * 1000.0
    return rr[:n_beats]


def gen_white_noise(
    n_beats: int,
    mean_rr: float = 850.0,
    sd_rr: float = 40.0,
    rng: np.random.Generator | int | None = None,
) -> NDArray[np.float64]:
    """G1: Independent Gaussian white noise RR series (linear, time-reversible)."""
    gen = _get_rng(rng)
    return mean_rr + gen.normal(0.0, sd_rr, size=n_beats)


def gen_linear_ar2(
    n_beats: int,
    phi1: float = 1.1,
    phi2: float = -0.45,
    mean_rr: float = 850.0,
    sd_rr: float = 45.0,
    rng: np.random.Generator | int | None = None,
) -> NDArray[np.float64]:
    """G2: Stationary linear Gaussian AR(2) process (oscillatory, strictly time-reversible)."""
    gen = _get_rng(rng)
    burn = 300
    total = n_beats + burn
    eps = gen.normal(0.0, 1.0, size=total)
    x = np.zeros(total, dtype=np.float64)
    for t in range(2, total):
        x[t] = phi1 * x[t - 1] + phi2 * x[t - 2] + eps[t]
    seg = x[burn:]
    seg = (seg - float(np.mean(seg))) / float(np.std(seg, ddof=1)) * sd_rr + mean_rr
    return seg


def gen_asymmetric_autonomic(
    n_beats: int,
    mean_rr: float = 850.0,
    sd_rr: float = 50.0,
    rng: np.random.Generator | int | None = None,
) -> NDArray[np.float64]:
    """G3: Nonlinear time-irreversible autonomic dynamics (fast drop + slow vagal recovery)."""
    gen = _get_rng(rng)
    burn = 250
    total = n_beats + burn
    x = np.zeros(total, dtype=np.float64)
    t_idx = np.arange(total, dtype=np.float64)
    # Asymmetric sawtooth-like parasympathetic/Mayer background oscillation.
    w_slow = 0.24 * np.pi
    base_osc = 0.6 * np.sin(w_slow * t_idx) - 0.3 * np.sin(2.0 * w_slow * t_idx)

    # Poisson sympathetic dips (fast acceleration, slower exponential baroreflex recovery).
    state = 0.0
    for t in range(1, total):
        if gen.random() < 0.06:
            state -= gen.uniform(1.8, 3.2)  # Abrupt sympathetic shortening
        elif gen.random() < 0.04:
            state += gen.uniform(0.9, 1.6)  # Vagal deceleration burst
        # Nonlinear state-dependent damping breaks forward/backward symmetry.
        decay = 0.84 if state < 0 else 0.62
        state = decay * state + gen.normal(0.0, 0.22)
        x[t] = state + base_osc[t] + 0.15 * (state ** 2) * np.sign(state) * 0.2

    seg = x[burn:]
    seg = (seg - float(np.mean(seg))) / float(np.std(seg, ddof=1)) * sd_rr + mean_rr
    return seg


def gen_coupled_lhpac(
    n_beats: int,
    mod_depth: float = 0.6,
    f_lf: float = 0.08,
    f_hf: float = 0.26,
    mean_rr: float = 850.0,
    rng: np.random.Generator | int | None = None,
) -> NDArray[np.float64]:
    """G4: Coupled Mayer-wave (LF phase) modulating RSA (HF amplitude) via IPFM."""
    gen = _get_rng(rng)
    fs = 8.0
    duration = (n_beats * mean_rr / 1000.0) * 1.25 + 40.0
    n_samp = int(np.ceil(duration * fs))

    # Instantaneous frequency random-walk jitter makes oscillators quasi-periodic.
    lf_freq = f_lf + 0.008 * np.sin(2.0 * np.pi * 0.005 * np.arange(n_samp) / fs)
    hf_freq = f_hf + 0.018 * np.cos(2.0 * np.pi * 0.007 * np.arange(n_samp) / fs)
    phi_lf = 2.0 * np.pi * np.cumsum(lf_freq) / fs + gen.uniform(0.0, 2.0 * np.pi)
    phi_hf = 2.0 * np.pi * np.cumsum(hf_freq) / fs + gen.uniform(0.0, 2.0 * np.pi)

    amp_hf = 34.0 * (1.0 + mod_depth * np.cos(phi_lf))
    drive_lf = 28.0 * np.cos(phi_lf)
    drive_hf = amp_hf * np.cos(phi_hf)

    # Mild AR(1) background physiological noise.
    noise = np.zeros(n_samp, dtype=np.float64)
    eps = gen.normal(0.0, 4.5, size=n_samp)
    for t in range(1, n_samp):
        noise[t] = 0.7 * noise[t - 1] + eps[t]

    mod_signal = drive_lf + drive_hf + noise
    return _ipfm_sample(mod_signal, fs=fs, mean_rr=mean_rr, n_beats=n_beats)


def gen_spurious_harmonic_lf(
    n_beats: int,
    f_lf: float = 0.09,
    mean_rr: float = 850.0,
    rng: np.random.Generator | int | None = None,
) -> NDArray[np.float64]:
    """G5: Non-sinusoidal sharp LF sawtooth producing spurious harmonics in HF band."""
    gen = _get_rng(rng)
    fs = 8.0
    duration = (n_beats * mean_rr / 1000.0) * 1.25 + 40.0
    n_samp = int(np.ceil(duration * fs))
    t = np.arange(n_samp, dtype=np.float64) / fs
    phi = 2.0 * np.pi * f_lf * t + gen.uniform(0.0, 2.0 * np.pi)

    # Sawtooth harmonic series creates phase-locked energy at 0.18, 0.27, 0.36 Hz
    # with NO independent respiratory HF oscillator (Aru et al., 2014 trap).
    saw = (
        40.0 * np.sin(phi)
        - 20.0 * np.sin(2.0 * phi)
        + 13.3 * np.sin(3.0 * phi)
        - 10.0 * np.sin(4.0 * phi)
    )
    noise = gen.normal(0.0, 2.5, size=n_samp)
    return _ipfm_sample(saw + noise, fs=fs, mean_rr=mean_rr, n_beats=n_beats)


def quantize_rr(rr: NDArray[np.float64] | list[float], fs_ecg: float = 125.0) -> NDArray[np.float64]:
    """G6a: Quantize RR intervals to discrete ECG sampling resolution (e.g., 8 ms at 125 Hz)."""
    step_ms = 1000.0 / fs_ecg
    return np.round(np.asarray(rr, dtype=np.float64) / step_ms) * step_ms


def inject_ectopics(
    rr: NDArray[np.float64] | list[float],
    rate: float = 0.01,
    rng: np.random.Generator | int | None = None,
) -> NDArray[np.float64]:
    """G6b: Inject premature beats with compensatory pause at ``rate`` fraction."""
    gen = _get_rng(rng)
    out = np.asarray(rr, dtype=np.float64).copy()
    n = out.size
    n_ect = max(1, int(round(rate * n)))
    candidates = np.arange(5, n - 5)
    chosen = gen.choice(candidates, size=min(n_ect, candidates.size // 4), replace=False)
    for idx in np.sort(chosen):
        shift = 0.28 * out[idx]
        out[idx] -= shift
        out[idx + 1] += shift
    return out
