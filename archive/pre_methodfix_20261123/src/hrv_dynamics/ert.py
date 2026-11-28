"""Elastic Recovery Time (ERT) after >2 SD excursions from local baseline."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray


def compute_ert(
    rr: NDArray[np.float64] | list[float],
    window_beats: int = 61,
    sd_thresh: float = 2.0,
    min_sep: int = 5,
    max_recovery_beats: int = 60,
) -> dict[str, float]:
    """Measure median and IQR beats to half-recovery after >2 SD RR excursions."""
    arr = np.asarray(rr, dtype=np.float64)
    n = arr.size
    if n < 30 or float(np.std(arr)) < 1e-12:
        return {
            "ert_median": float("nan"),
            "ert_iqr": float("nan"),
            "ert_n_events": 0.0,
            "ert_asym": float("nan"),
        }

    half = window_beats // 2
    padded = np.pad(arr, pad_width=half, mode="reflect")
    win_view = np.lib.stride_tricks.sliding_window_view(padded, window_beats)
    local_mean = np.mean(win_view, axis=1)
    local_sd = np.std(win_view, axis=1, ddof=1)
    global_sd = float(np.std(arr, ddof=1))
    local_sd = np.where(local_sd > 1e-9, local_sd, global_sd)

    dev = arr - local_mean
    excursion_idx = np.flatnonzero(np.abs(dev[:-1]) > sd_thresh * local_sd[:-1])

    rec_all: list[int] = []
    rec_pos: list[int] = []
    rec_neg: list[int] = []
    last_idx = -min_sep

    for idx in excursion_idx:
        if idx - last_idx < min_sep:
            continue
        last_idx = int(idx)
        target = 0.5 * abs(float(dev[idx]))
        base = float(local_mean[idx])
        limit = min(n, idx + max_recovery_beats + 1)

        tau = max_recovery_beats
        for step in range(1, limit - idx):
            if abs(float(arr[idx + step]) - base) <= target:
                tau = step
                break
        rec_all.append(tau)
        if dev[idx] > 0:
            rec_pos.append(tau)
        else:
            rec_neg.append(tau)

    if not rec_all:
        return {
            "ert_median": float("nan"),
            "ert_iqr": float("nan"),
            "ert_n_events": 0.0,
            "ert_asym": float("nan"),
        }

    rec_arr = np.asarray(rec_all, dtype=np.float64)
    q75, q25 = np.percentile(rec_arr, [75.0, 25.0])
    asym = (
        float(np.median(rec_pos) - np.median(rec_neg))
        if (rec_pos and rec_neg)
        else float("nan")
    )
    return {
        "ert_median": float(np.median(rec_arr)),
        "ert_iqr": float(q75 - q25),
        "ert_n_events": float(len(rec_all)),
        "ert_asym": asym,
    }
