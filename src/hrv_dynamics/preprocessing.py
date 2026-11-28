"""WFDB/EDF RR-interval loading, sub-sample R-peak refinement, sleep staging, and QC."""

from __future__ import annotations

import contextlib
import io
import re
import struct
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from scipy.interpolate import PchipInterpolator
from scipy.signal import butter, find_peaks, sosfiltfilt
import wfdb
from wfdb import processing as wfdb_proc

_BEAT_SYMBOLS = frozenset(
    {"N", "L", "R", "B", "A", "a", "J", "S", "V", "r", "F", "e", "j", "n", "E", "/", "f", "Q", "?"}
)
_NORMAL_SYMBOLS = frozenset({"N", "L", "R", "e", "j"})


def parse_wfdb_header_meta(hea_path: str | Path) -> dict[str, Any]:
    """Parse sampling frequency and clinical metadata comments from a WFDB ``.hea`` file."""
    path = Path(hea_path)
    meta: dict[str, Any] = {"fs": float("nan"), "age": float("nan"), "sex": "", "nyha": ""}
    if not path.exists():
        return meta

    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    if not lines:
        return meta

    parts = lines[0].split()
    if len(parts) >= 3:
        fs_token = parts[2].split("/")[0]
        try:
            meta["fs"] = float(fs_token)
        except ValueError:
            pass

    comments = "\n".join(line for line in lines[1:] if line.strip().startswith("#"))
    age_m = re.search(r"Age\s*:\s*([0-9]+(?:\.[0-9]+)?)", comments, flags=re.IGNORECASE)
    if age_m:
        meta["age"] = float(age_m.group(1))
    sex_m = re.search(r"Sex\s*:\s*([A-Za-z]+)", comments, flags=re.IGNORECASE)
    if sex_m:
        meta["sex"] = sex_m.group(1).upper()[0]
    nyha_m = re.search(r"NYHA(?:\s*class)?\s*[:\s]*([IVXivx0-9\-]+)", comments, flags=re.IGNORECASE)
    if nyha_m:
        meta["nyha"] = nyha_m.group(1).upper()
    return meta


def load_wfdb_rr(record_prefix: str | Path, annotator: str = "ecg") -> dict[str, Any]:
    """Load RR intervals (ms), NN flags, and header metadata from a local WFDB record."""
    prefix = Path(record_prefix)
    ann = wfdb.rdann(str(prefix), annotator)
    meta = parse_wfdb_header_meta(prefix.with_suffix(".hea"))

    fs = getattr(ann, "fs", None)
    if fs is None or not np.isfinite(float(fs)) or float(fs) <= 0:
        fs = meta["fs"]
    else:
        fs = float(fs)
        if not np.isfinite(meta["fs"]):
            meta["fs"] = fs

    samples = np.asarray(ann.sample, dtype=np.int64)
    symbols = list(ann.symbol) if ann.symbol is not None else ["N"] * len(samples)

    # Filter out non-beat rhythm/quality markers so they never split true RR intervals.
    beat_mask = [sym in _BEAT_SYMBOLS for sym in symbols]
    beat_samples = samples[beat_mask]
    beat_symbols = [sym for sym, keep in zip(symbols, beat_mask) if keep]

    if beat_samples.size < 2:
        return {
            "rr_ms": np.array([], dtype=np.float64),
            "is_nn": np.array([], dtype=bool),
            "fs": float(fs),
            "meta": meta,
        }

    rr_ms = np.diff(beat_samples).astype(np.float64) * (1000.0 / float(fs))
    is_nn = np.array(
        [(s1 in _NORMAL_SYMBOLS and s2 in _NORMAL_SYMBOLS) for s1, s2 in zip(beat_symbols[:-1], beat_symbols[1:])],
        dtype=bool,
    )
    return {"rr_ms": rr_ms, "is_nn": is_nn, "fs": float(fs), "meta": meta}


def clean_rr_intervals(
    rr_ms: NDArray[np.float64] | list[float],
    is_nn: NDArray[np.bool_] | list[bool] | None = None,
    min_rr: float = 300.0,
    max_rr: float = 2000.0,
    rel_tol: float = 0.20,
    max_interp_run: int = 3,
) -> tuple[NDArray[np.float64], NDArray[np.bool_], float]:
    """Detect ectopic/artifact RR intervals and PCHIP-interpolate short isolated gaps."""
    arr = np.asarray(rr_ms, dtype=np.float64).copy()
    n = arr.size
    if n == 0:
        return arr, np.array([], dtype=bool), 1.0

    nn_mask = np.ones(n, dtype=bool) if is_nn is None else np.asarray(is_nn, dtype=bool)
    coarse_valid = np.isfinite(arr) & (arr >= min_rr) & (arr <= max_rr) & nn_mask

    if np.sum(coarse_valid) < 5:
        return arr, np.zeros(n, dtype=bool), 1.0

    coarse_series = pd.Series(np.where(coarse_valid, arr, np.nan))
    ref_med = coarse_series.rolling(21, center=True, min_periods=1).median().bfill().ffill().to_numpy()
    rel_dev = np.abs(arr - ref_med) / np.maximum(ref_med, 1.0)
    bad = (~coarse_valid) | (rel_dev > rel_tol)
    artifact_frac = float(np.mean(bad))

    valid_idx = np.flatnonzero(~bad)
    if valid_idx.size < 4:
        return arr, ~bad, artifact_frac

    interp = PchipInterpolator(valid_idx.astype(np.float64), arr[valid_idx])
    valid_after = ~bad

    # Scan contiguous invalid runs; interpolate internal runs of length <= max_interp_run.
    i = 0
    while i < n:
        if bad[i]:
            j = i
            while j < n and bad[j]:
                j += 1
            run_len = j - i
            if i > 0 and j < n and run_len <= max_interp_run:
                arr[i:j] = interp(np.arange(i, j, dtype=np.float64))
                valid_after[i:j] = True
            i = j
        else:
            i += 1

    return arr, valid_after, artifact_frac


def extract_clean_windows(
    rr_ms: NDArray[np.float64] | list[float],
    is_nn: NDArray[np.bool_] | list[bool] | None = None,
    window_sec: float = 900.0,
    max_artifact_frac: float = 0.05,
    min_beats: int = 550,
    max_windows: int = 12,
) -> list[dict[str, Any]]:
    """Extract evenly spaced clean fixed-duration RR windows passing artifact QC."""
    arr = np.asarray(rr_ms, dtype=np.float64)
    n = arr.size
    if n < min_beats:
        return []

    nn_mask = np.ones(n, dtype=bool) if is_nn is None else np.asarray(is_nn, dtype=bool)
    # Clamp impossible negative/zero durations only for partitioning boundaries.
    step_sec = np.clip(arr, 150.0, 4000.0) / 1000.0
    cum_sec = np.concatenate([[0.0], np.cumsum(step_sec)])

    windows: list[dict[str, Any]] = []
    start = 0
    total_sec = float(cum_sec[-1])
    while start < n and (total_sec - float(cum_sec[start])) >= window_sec * 0.90:
        target_end_sec = float(cum_sec[start]) + window_sec
        end = int(np.searchsorted(cum_sec, target_end_sec, side="left"))
        end = min(n, max(start + 1, end))
        if (float(cum_sec[end]) - float(cum_sec[start])) < window_sec * 0.90:
            break

        w_rr = arr[start:end]
        w_nn = nn_mask[start:end]
        cleaned, valid_mask, art_frac = clean_rr_intervals(w_rr, w_nn)

        # Trim up to 2 uninterpolated boundary beats if cut landed right on an artifact.
        lo, hi = 0, cleaned.size
        while lo < hi and not valid_mask[lo] and lo < 2:
            lo += 1
        while hi > lo and not valid_mask[hi - 1] and (cleaned.size - hi) < 2:
            hi -= 1

        seg_rr = cleaned[lo:hi]
        seg_valid = valid_mask[lo:hi]
        if art_frac <= max_artifact_frac and np.all(seg_valid) and seg_rr.size >= min_beats:
            windows.append(
                {
                    "window_idx": len(windows),
                    "start_sec": float(cum_sec[start]),
                    "end_sec": float(cum_sec[end]),
                    "n_beats": int(seg_rr.size),
                    "artifact_frac": art_frac,
                    "rr_ms": seg_rr,
                }
            )
        start = end

    if len(windows) > max_windows and max_windows > 0:
        pick_idx = np.linspace(0, len(windows) - 1, max_windows, dtype=int)
        windows = [windows[i] for i in pick_idx]
    return windows


def refine_rpeaks_parabolic(
    ecg_signal: NDArray[np.float64],
    rpeak_samples: NDArray[np.int64] | list[int],
    fs: float,
    search_radius: int = 2,
) -> NDArray[np.float64]:
    """Refine integer R-peak indices via 3-point parabolic apex interpolation (in seconds).

    For low-rate clinical ECGs (e.g., 125 Hz in SHHS and MIMIC-III), integer R-peak
    timestamps introduce 8 ms quantization steps and ~45-60% ordinal ties. Fitting a
    quadratic parabola around the dominant-polarity local extremum reduces timing jitter
    to sub-millisecond resolution.
    """
    arr = np.asarray(ecg_signal, dtype=np.float64)
    peaks = np.asarray(rpeak_samples, dtype=np.int64)
    n = arr.size
    if n < 5 or peaks.size == 0 or fs <= 0:
        return np.array([], dtype=np.float64)

    sig = arr - float(np.median(arr))
    in_bounds = peaks[(peaks >= 1) & (peaks <= n - 2)]
    if in_bounds.size == 0:
        return np.array([], dtype=np.float64)

    # Align polarity using median amplitude across candidate R-peaks.
    polarity = 1.0 if float(np.median(sig[in_bounds])) >= 0.0 else -1.0
    s = polarity * sig

    rad = max(1, int(search_radius))
    refined_times: list[float] = []
    refined_amps: list[float] = []
    for idx in in_bounds:
        lo = max(1, int(idx) - rad)
        hi = min(n - 2, int(idx) + rad)
        local_slice = s[lo : hi + 1]
        k = lo + int(np.argmax(local_slice))
        if k <= 0 or k >= n - 1:
            k = int(np.clip(idx, 1, n - 2))

        ym1, y0, yp1 = float(s[k - 1]), float(s[k]), float(s[k + 1])
        denom = ym1 - 2.0 * y0 + yp1
        if y0 >= ym1 and y0 >= yp1 and abs(denom) > 1e-12:
            delta = float(np.clip(0.5 * (ym1 - yp1) / denom, -0.5, 0.5))
        else:
            delta = 0.0
        refined_times.append((float(k) + delta) / float(fs))
        refined_amps.append(y0)

    # Ensure strictly sorted peaks and deduplicate refractory collisions (<0.20 s).
    order = np.argsort(refined_times)
    out_t: list[float] = []
    out_a: list[float] = []
    for o in order:
        t_cur = refined_times[int(o)]
        a_cur = refined_amps[int(o)]
        if not out_t or (t_cur - out_t[-1]) >= 0.20:
            out_t.append(t_cur)
            out_a.append(a_cur)
        elif a_cur > out_a[-1]:
            out_t[-1] = t_cur
            out_a[-1] = a_cur

    return np.asarray(out_t, dtype=np.float64)


def _fallback_qrs_detect(ecg_bp: NDArray[np.float64], fs: float) -> NDArray[np.int64]:
    """Envelope-based R-peak fallback when WFDB xqrs_detect finds too few beats."""
    diff_sq = np.diff(ecg_bp, prepend=ecg_bp[0]) ** 2
    win = max(1, int(round(0.12 * fs)))
    kernel = np.ones(win, dtype=np.float64) / float(win)
    mwi = np.convolve(diff_sq, kernel, mode="same")
    prom = max(1e-6, 0.25 * float(np.percentile(mwi, 98) - np.median(mwi)))
    min_dist = max(1, int(round(0.28 * fs)))
    peaks, _ = find_peaks(mwi, distance=min_dist, prominence=prom)
    if peaks.size == 0:
        return np.array([], dtype=np.int64)

    # Center each envelope peak onto the sharpest sample extremum within +-50 ms.
    abs_bp = np.abs(ecg_bp)
    rad = max(2, int(round(0.05 * fs)))
    snapped: list[int] = []
    for p in peaks:
        lo = max(1, int(p) - rad)
        hi = min(ecg_bp.size - 2, int(p) + rad)
        k = lo + int(np.argmax(abs_bp[lo : hi + 1]))
        snapped.append(k)
    return np.unique(np.asarray(snapped, dtype=np.int64))


def detect_rpeaks_from_ecg(
    ecg_signal: NDArray[np.float64],
    fs: float,
    use_parabolic: bool = True,
) -> dict[str, Any]:
    """Detect R-peaks from raw ECG and optionally apply parabolic sub-sample refinement."""
    ecg = np.asarray(ecg_signal, dtype=np.float64)
    if ecg.size < max(32, int(2 * fs)) or fs <= 0 or float(np.std(ecg)) < 1e-12:
        return {
            "rpeak_sec": np.array([], dtype=np.float64),
            "rr_ms": np.array([], dtype=np.float64),
            "fs": float(fs),
            "n_peaks": 0,
        }

    # Replace non-finite samples gently before filtering.
    if not np.all(np.isfinite(ecg)):
        valid = np.isfinite(ecg)
        if np.sum(valid) < max(32, int(2 * fs)):
            return {
                "rpeak_sec": np.array([], dtype=np.float64),
                "rr_ms": np.array([], dtype=np.float64),
                "fs": float(fs),
                "n_peaks": 0,
            }
        idx_all = np.arange(ecg.size, dtype=np.float64)
        ecg = np.interp(idx_all, idx_all[valid], ecg[valid])

    if 0.5 < 0.40 * fs:
        sos_hp = butter(3, 0.5, btype="highpass", fs=fs, output="sos")
        ecg_hp = sosfiltfilt(sos_hp, ecg - float(np.median(ecg)))
    else:
        ecg_hp = ecg - float(np.median(ecg))

    hi_cut = min(25.0, 0.45 * float(fs))
    lo_cut = min(5.0, 0.5 * hi_cut)
    sos_bp = butter(3, [lo_cut, hi_cut], btype="bandpass", fs=fs, output="sos")
    ecg_bp = sosfiltfilt(sos_bp, ecg_hp)

    qrs_idx = np.array([], dtype=np.int64)
    try:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            detected = wfdb_proc.xqrs_detect(sig=ecg_hp, fs=fs, verbose=False)
        qrs_idx = np.asarray(detected, dtype=np.int64)
    except Exception:
        qrs_idx = np.array([], dtype=np.int64)

    expected_min_peaks = max(4, int((ecg.size / float(fs)) / 4.0))
    if qrs_idx.size < expected_min_peaks:
        fb = _fallback_qrs_detect(ecg_bp, fs=fs)
        if fb.size > qrs_idx.size:
            qrs_idx = fb

    if qrs_idx.size < 2:
        return {
            "rpeak_sec": np.array([], dtype=np.float64),
            "rr_ms": np.array([], dtype=np.float64),
            "fs": float(fs),
            "n_peaks": int(qrs_idx.size),
        }

    search_rad = max(2, int(round(0.025 * fs)))
    if use_parabolic:
        rpeak_sec = refine_rpeaks_parabolic(ecg_hp, qrs_idx, fs=fs, search_radius=search_rad)
    else:
        # Snap integer sample index to the true local R-wave apex on the discrete grid.
        sig_c = ecg_hp - float(np.median(ecg_hp))
        in_b = qrs_idx[(qrs_idx >= 1) & (qrs_idx <= sig_c.size - 2)]
        pol = 1.0 if (in_b.size == 0 or float(np.median(sig_c[in_b])) >= 0.0) else -1.0
        s = pol * sig_c
        snapped_int: list[int] = []
        for idx in in_b:
            lo = max(0, int(idx) - search_rad)
            hi = min(s.size - 1, int(idx) + search_rad)
            k = lo + int(np.argmax(s[lo : hi + 1]))
            if not snapped_int or (k - snapped_int[-1]) >= int(round(0.20 * fs)):
                snapped_int.append(k)
        rpeak_sec = np.asarray(snapped_int, dtype=np.float64) / float(fs)

    rr_ms = np.diff(rpeak_sec) * 1000.0 if rpeak_sec.size >= 2 else np.array([], dtype=np.float64)
    return {
        "rpeak_sec": rpeak_sec,
        "rr_ms": rr_ms,
        "fs": float(fs),
        "n_peaks": int(rpeak_sec.size),
    }


def _wfdb_channel_samps_per_frame(record_prefix: str | Path, channel: str) -> tuple[float, int | None]:
    """Return (frame rate, samples per frame of ``channel``) for single- or multi-segment WFDB records.

    ``samps_per_frame`` is ``None`` when the channel does not occur in the record. In multi-segment
    records the value is taken from the first segment containing the channel; a channel whose rate
    differs between segments raises ``ValueError`` (not expected in PhysioNet multi-frequency data).
    """
    hdr = wfdb.rdheader(str(record_prefix), rd_segments=True)
    frame_fs = float(hdr.fs)
    segs = getattr(hdr, "segments", None)
    if not segs:
        names = list(hdr.sig_name or [])
        if channel not in names:
            return frame_fs, None
        spf = hdr.samps_per_frame[names.index(channel)] if hdr.samps_per_frame else 1
        return frame_fs, int(spf or 1)
    found: set[int] = set()
    for seg in segs:
        if seg is None or not seg.sig_name or channel not in seg.sig_name:
            continue
        spf = seg.samps_per_frame[seg.sig_name.index(channel)] if seg.samps_per_frame else 1
        found.add(int(spf or 1))
    if not found:
        return frame_fs, None
    if len(found) > 1:
        raise ValueError(f"{record_prefix}: channel {channel!r} has varying samples per frame {sorted(found)}")
    return frame_fs, found.pop()


def read_wfdb_channel_native(
    record_prefix: str | Path,
    channel: str,
    start_sec: float = 0.0,
    duration_sec: float | None = None,
) -> dict[str, Any]:
    """Read one WFDB channel at its native sampling rate.

    Multi-frequency records (e.g. MIMIC-IV Waveform: 62.47 Hz frames, ECG with 4 samples per
    frame) are read with ``smooth_frames=False``. The default ``wfdb.rdsamp`` path averages the
    samples of each frame and silently returns the ECG at the frame rate (62.47 Hz instead of
    249.89 Hz). Samples where the channel is absent (gaps, segments without the lead) are NaN.

    Returns ``signal`` (float64), ``fs`` (channel rate in Hz) and ``start_sec`` (offset of the
    first returned sample from the record start). An absent channel yields an empty signal.
    """
    frame_fs, spf = _wfdb_channel_samps_per_frame(record_prefix, channel)
    empty = {"signal": np.array([], dtype=np.float64), "fs": float("nan"), "start_sec": float(start_sec)}
    if spf is None:
        return empty
    sig_len = int(wfdb.rdheader(str(record_prefix)).sig_len)
    sampfrom = max(0, int(round(float(start_sec) * frame_fs)))
    sampto = sig_len if duration_sec is None else min(sig_len, sampfrom + int(round(float(duration_sec) * frame_fs)))
    if sampto <= sampfrom:
        return empty
    rec = wfdb.rdrecord(
        str(record_prefix), channel_names=[channel], sampfrom=sampfrom, sampto=sampto, smooth_frames=False
    )
    if rec.e_p_signal is None or len(rec.e_p_signal) == 0:
        return empty
    sig = np.asarray(rec.e_p_signal[0], dtype=np.float64)
    return {"signal": sig, "fs": frame_fs * spf, "start_sec": sampfrom / frame_fs}


def finite_runs(signal: NDArray[np.float64], min_len: int = 1) -> list[tuple[int, int]]:
    """Half-open index ranges [start, end) of consecutive finite samples with length >= ``min_len``."""
    ok = np.isfinite(np.asarray(signal, dtype=np.float64))
    if ok.size == 0:
        return []
    d = np.diff(np.concatenate([[0], ok.astype(np.int8), [0]]))
    starts, ends = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    return [(int(s), int(e)) for s, e in zip(starts, ends) if e - s >= min_len]


def load_wfdb_ecg_rr_runs(
    record_prefix: str | Path,
    channel: str = "II",
    start_sec: float = 0.0,
    duration_sec: float | None = None,
    min_run_sec: float = 810.0,
    use_parabolic: bool = True,
) -> dict[str, Any]:
    """Detect R-peaks separately in every gap-free stretch of one ECG lead.

    The signal is read at its native rate (``read_wfdb_channel_native``) and split at NaN samples,
    so that no RR interval and no analysis window can span a recording gap. Stretches shorter than
    ``min_run_sec`` (default 0.9 x 900 s, the shortest length ``extract_clean_windows`` accepts)
    are skipped. Each run carries ``offset_sec`` relative to the record start.
    """
    raw = read_wfdb_channel_native(record_prefix, channel, start_sec=start_sec, duration_sec=duration_sec)
    sig, fs = raw["signal"], float(raw["fs"])
    out: dict[str, Any] = {
        "fs": fs,
        "channel": channel,
        "read_sec": float(sig.size / fs) if sig.size and np.isfinite(fs) else 0.0,
        "finite_sec": float(np.isfinite(sig).sum() / fs) if sig.size and np.isfinite(fs) else 0.0,
        "runs": [],
    }
    if sig.size == 0:
        return out
    for s, e in finite_runs(sig, min_len=int(np.ceil(min_run_sec * fs))):
        det = detect_rpeaks_from_ecg(sig[s:e], fs=fs, use_parabolic=use_parabolic)
        out["runs"].append(
            {"offset_sec": raw["start_sec"] + s / fs, "duration_sec": (e - s) / fs, "rr_ms": det["rr_ms"]}
        )
    return out


def select_quiescent_windows(
    windows: list[dict[str, Any]],
    top_k: int = 3,
    max_trend_ms_per_min: float = 15.0,
    rank_by: str = "drift",
) -> list[dict[str, Any]]:
    """Select up to ``top_k`` low-drift (quiescent) windows.

    ``rank_by="drift"`` (default) ranks stable windows by smallest absolute RR trend.
    ``rank_by="slowest_hr"`` reproduces the legacy Step 4 rule (largest mean RR).
    The legacy rule selects on heart-rate level, which differs systematically between
    outcome groups (e.g. CHF vs NSR) and therefore can confound group comparisons.
    """
    if rank_by not in ("drift", "slowest_hr"):
        raise ValueError(f"rank_by must be 'drift' or 'slowest_hr', got {rank_by!r}")
    if not windows or top_k <= 0:
        return []

    scored: list[dict[str, Any]] = []
    for w in windows:
        rr = np.asarray(w["rr_ms"], dtype=np.float64)
        mean_rr = float(np.mean(rr)) if rr.size > 0 else float("nan")
        if rr.size >= 4:
            t_min = (np.cumsum(rr) - rr[0]) / 60000.0
            trend = float(np.polyfit(t_min, rr, 1)[0]) if float(t_min[-1]) > 1e-6 else 0.0
        else:
            trend = 0.0
        item = dict(w)
        item["mean_rr_ms"] = mean_rr
        item["trend_ms_per_min"] = trend
        item["is_quiescent"] = True
        scored.append(item)

    stable = [w for w in scored if np.isfinite(w["mean_rr_ms"]) and abs(w["trend_ms_per_min"]) <= max_trend_ms_per_min]
    pool = stable if len(stable) >= min(top_k, len(scored)) else scored
    if rank_by == "slowest_hr":
        ranked = sorted(pool, key=lambda item: item["mean_rr_ms"], reverse=True)
    else:
        ranked = sorted(pool, key=lambda item: abs(item["trend_ms_per_min"]))
    return ranked[:top_k]


def _normalize_sleep_stage(raw_label: str) -> str:
    """Normalize NSRR Compumedics/Profusion stage labels to W, N1, N2, N3, REM."""
    token = raw_label.split("|")[0].strip().upper()
    if token in {"0", "W", "WAKE"} or "WAKE" in token:
        return "W"
    if token in {"5", "R", "REM"} or "REM" in token and "NREM" not in token:
        return "REM"
    if token in {"1", "N1", "S1", "STAGE 1", "NREM1"} or "STAGE 1" in token or "STAGE1" in token or "NREM1" in token:
        return "N1"
    if token in {"2", "N2", "S2", "STAGE 2", "NREM2"} or "STAGE 2" in token or "STAGE2" in token or "NREM2" in token:
        return "N2"
    if (
        token in {"3", "4", "N3", "S3", "S4", "STAGE 3", "STAGE 4", "NREM3", "NREM4"}
        or "STAGE 3" in token
        or "STAGE 4" in token
        or "STAGE3" in token
        or "STAGE4" in token
        or "NREM3" in token
    ):
        return "N3"
    return "UNKNOWN"


def parse_nsrr_xml_stages(xml_path: str | Path) -> list[dict[str, Any]]:
    """Parse NSRR Profusion/Compumedics XML sleep stage intervals (start_sec, end_sec, stage)."""
    path = Path(xml_path)
    tree = ET.parse(path)
    root = tree.getroot()

    intervals: list[dict[str, Any]] = []
    # Format A: <ScoredEvents><ScoredEvent> with <Start> and <Duration>
    for ev in root.iter("ScoredEvent"):
        ev_type = (ev.findtext("EventType") or "").strip()
        concept = (ev.findtext("EventConcept") or ev.findtext("Name") or "").strip()
        stage = _normalize_sleep_stage(concept)
        is_stage_event = ("stage" in ev_type.lower()) or (stage != "UNKNOWN")
        if not is_stage_event or stage == "UNKNOWN":
            continue
        start_txt = ev.findtext("Start")
        dur_txt = ev.findtext("Duration")
        if start_txt is None or dur_txt is None:
            continue
        start_sec = float(start_txt)
        dur_sec = float(dur_txt)
        if dur_sec > 0:
            intervals.append(
                {
                    "start_sec": start_sec,
                    "end_sec": start_sec + dur_sec,
                    "stage": stage,
                }
            )

    # Format B: Profusion <SleepStages><SleepStage> (30-second epochs)
    if not intervals:
        epoch_sec = 30.0
        epoch_len_el = root.find(".//EpochLength")
        if epoch_len_el is not None and epoch_len_el.text:
            try:
                epoch_sec = float(epoch_len_el.text.strip())
            except ValueError:
                epoch_sec = 30.0
        for idx, st_el in enumerate(root.iter("SleepStage")):
            raw = (st_el.text or "").strip()
            stage = _normalize_sleep_stage(raw)
            if stage == "UNKNOWN":
                continue
            start_sec = float(idx) * epoch_sec
            intervals.append(
                {
                    "start_sec": start_sec,
                    "end_sec": start_sec + epoch_sec,
                    "stage": stage,
                }
            )

    intervals.sort(key=lambda d: float(d["start_sec"]))
    return intervals


def filter_windows_by_sleep_stage(
    windows: list[dict[str, Any]],
    stage_intervals: list[dict[str, Any]],
    target_stages: tuple[str, ...] = ("N2", "N3"),
    min_purity: float = 0.80,
) -> list[dict[str, Any]]:
    """Keep RR windows whose overlap with ``target_stages`` meets ``min_purity``."""
    if not windows or not stage_intervals:
        return []

    target_set = {s.upper() for s in target_stages}
    kept: list[dict[str, Any]] = []
    for w in windows:
        w_start = float(w["start_sec"])
        w_end = float(w["end_sec"])
        win_dur = w_end - w_start
        if win_dur <= 1e-9:
            continue

        stage_dur: dict[str, float] = {}
        for seg in stage_intervals:
            s_start = float(seg["start_sec"])
            s_end = float(seg["end_sec"])
            if s_end <= w_start:
                continue
            if s_start >= w_end:
                break
            ov = min(w_end, s_end) - max(w_start, s_start)
            if ov > 0:
                st = str(seg["stage"]).upper()
                stage_dur[st] = stage_dur.get(st, 0.0) + ov

        if not stage_dur:
            continue
        target_ov = sum(dur for st, dur in stage_dur.items() if st in target_set)
        purity = float(target_ov / win_dur)
        dominant_stage = max(stage_dur.items(), key=lambda kv: kv[1])[0]
        if purity >= min_purity:
            item = dict(w)
            item["stage_purity"] = purity
            item["dominant_stage"] = dominant_stage
            kept.append(item)
    return kept


def read_edf_channel(
    edf_path: str | Path,
    channel: str | None = None,
    channel_candidates: tuple[str, ...] = ("ECG", "EKG", "ECG1", "ECG2", "MLII", "II"),
) -> tuple[NDArray[np.float64], float, str]:
    """Read a single continuous physiological channel from an EDF/EDF+ file."""
    path = Path(edf_path)
    file_size = path.stat().st_size
    with path.open("rb") as f:
        main_hdr = f.read(256)
        if len(main_hdr) < 256:
            raise ValueError(f"Invalid EDF header in {path}")

        header_bytes = int(main_hdr[184:192].decode("ascii", errors="ignore").strip())
        n_records = int(main_hdr[236:244].decode("ascii", errors="ignore").strip())
        rec_duration = float(main_hdr[244:252].decode("ascii", errors="ignore").strip())
        n_signals = int(main_hdr[252:256].decode("ascii", errors="ignore").strip())
        if n_signals <= 0 or rec_duration <= 0:
            raise ValueError(f"Invalid EDF signal metadata in {path}")

        sig_hdr_len = 256 * n_signals
        sig_hdr = f.read(sig_hdr_len)
        if len(sig_hdr) < sig_hdr_len:
            raise ValueError(f"Truncated EDF signal headers in {path}")

        def _read_fields(offset: int, width: int) -> list[str]:
            return [
                sig_hdr[offset + i * width : offset + (i + 1) * width]
                .decode("ascii", errors="ignore")
                .strip()
                for i in range(n_signals)
            ]

        pos = 0
        labels = _read_fields(pos, 16)
        pos += 16 * n_signals
        pos += 80 * n_signals  # transducer
        pos += 8 * n_signals   # phys_dim
        phys_min = [float(x) for x in _read_fields(pos, 8)]
        pos += 8 * n_signals
        phys_max = [float(x) for x in _read_fields(pos, 8)]
        pos += 8 * n_signals
        dig_min = [float(x) for x in _read_fields(pos, 8)]
        pos += 8 * n_signals
        dig_max = [float(x) for x in _read_fields(pos, 8)]
        pos += 8 * n_signals
        pos += 80 * n_signals  # prefiltering
        n_samp_per_rec = [int(x) for x in _read_fields(pos, 8)]

        non_annot_idx = [i for i, lbl in enumerate(labels) if "annotation" not in lbl.lower()]
        target_idx: int | None = None
        if channel is not None and channel.strip():
            needle = channel.strip().lower()
            for i in non_annot_idx:
                if labels[i].lower() == needle:
                    target_idx = i
                    break
            if target_idx is None:
                for i in non_annot_idx:
                    if needle in labels[i].lower():
                        target_idx = i
                        break
            if target_idx is None:
                raise KeyError(f"Channel '{channel}' not found in {path}. Available: {labels}")
        else:
            for cand in channel_candidates:
                cl = cand.lower()
                for i in non_annot_idx:
                    if labels[i].lower() == cl:
                        target_idx = i
                        break
                if target_idx is not None:
                    break
            if target_idx is None:
                for cand in channel_candidates:
                    cl = cand.lower()
                    for i in non_annot_idx:
                        if cl in labels[i].lower():
                            target_idx = i
                            break
                    if target_idx is not None:
                        break
            if target_idx is None:
                raise KeyError(f"No ECG channel matching {channel_candidates} in {path}. Available: {labels}")

        rec_samples_total = sum(n_samp_per_rec)
        rec_bytes = rec_samples_total * 2
        if n_records <= 0:
            n_records = max(0, (file_size - header_bytes) // max(1, rec_bytes))

        f.seek(header_bytes)
        raw_bytes = f.read(n_records * rec_bytes)
        actual_records = len(raw_bytes) // rec_bytes
        if actual_records == 0:
            raise ValueError(f"No complete EDF data records in {path}")

        arr_all = np.frombuffer(raw_bytes[: actual_records * rec_bytes], dtype="<i2").reshape(
            actual_records, rec_samples_total
        )
        sig_start = sum(n_samp_per_rec[:target_idx])
        sig_len = n_samp_per_rec[target_idx]
        raw_sig = arr_all[:, sig_start : sig_start + sig_len].reshape(-1).astype(np.float64)

        dmin, dmax = dig_min[target_idx], dig_max[target_idx]
        pmin, pmax = phys_min[target_idx], phys_max[target_idx]
        scale = (pmax - pmin) / (dmax - dmin) if abs(dmax - dmin) > 1e-12 else 1.0
        phys_sig = (raw_sig - dmin) * scale + pmin
        fs = float(sig_len) / rec_duration
        return phys_sig, fs, labels[target_idx]


def write_minimal_edf(
    edf_path: str | Path,
    signal: NDArray[np.float64],
    fs: float,
    label: str = "ECG",
    phys_dim: str = "mV",
    record_duration_sec: float = 1.0,
) -> Path:
    """Write a single-channel standard EDF file for testing and cohort dry-runs."""
    path = Path(edf_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    arr = np.asarray(signal, dtype=np.float64)
    n_samp_per_rec = max(1, int(round(float(fs) * float(record_duration_sec))))
    n_records = int(np.ceil(arr.size / n_samp_per_rec))
    pad_len = n_records * n_samp_per_rec - arr.size
    if pad_len > 0:
        arr = np.concatenate([arr, np.full(pad_len, arr[-1] if arr.size else 0.0, dtype=np.float64)])

    pmin = float(np.min(arr))
    pmax = float(np.max(arr))
    if abs(pmax - pmin) < 1e-9:
        pmax = pmin + 1.0
    dmin, dmax = -32768, 32767
    scaled = np.round((arr - pmin) / (pmax - pmin) * float(dmax - dmin) + float(dmin))
    dig = np.clip(scaled, dmin, dmax).astype("<i2")

    def _pad(txt: str, width: int) -> bytes:
        return txt[:width].ljust(width).encode("ascii", errors="ignore")

    def _fmt_num(val: float, width: int = 8) -> bytes:
        for prec in (6, 5, 4, 3, 2, 1):
            s = f"{val:.{prec}g}"
            if len(s) <= width:
                return _pad(s, width)
        return _pad(f"{val:.0f}", width)

    n_signals = 1
    header_bytes = 256 + 256 * n_signals
    main_hdr = b"".join(
        [
            _pad("0", 8),
            _pad("X X X X", 80),
            _pad("Startdate 01-JAN-2000 X X X", 80),
            _pad("01.01.00", 8),
            _pad("00.00.00", 8),
            _pad(str(header_bytes), 8),
            _pad("", 44),
            _pad(str(n_records), 8),
            _fmt_num(float(record_duration_sec), 8),
            _pad(str(n_signals), 4),
        ]
    )
    sig_hdr = b"".join(
        [
            _pad(label, 16),
            _pad("Simulated ECG", 80),
            _pad(phys_dim, 8),
            _fmt_num(pmin, 8),
            _fmt_num(pmax, 8),
            _pad(str(dmin), 8),
            _pad(str(dmax), 8),
            _pad("None", 80),
            _pad(str(n_samp_per_rec), 8),
            _pad("", 32),
        ]
    )
    assert len(main_hdr) == 256 and len(sig_hdr) == 256
    with path.open("wb") as f:
        f.write(main_hdr)
        f.write(sig_hdr)
        f.write(dig.tobytes())
    return path
