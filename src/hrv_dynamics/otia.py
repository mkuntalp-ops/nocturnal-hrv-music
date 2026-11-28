"""Tie-aware Ordinal Transition Irreversibility Asymmetry (OTIA, revised OTE)."""

from __future__ import annotations

import itertools
import numpy as np
from numpy.typing import NDArray


def _build_weak_order_alphabet() -> tuple[dict[tuple[int, int, int], int], NDArray[np.int64]]:
    """Build all 13 weak-order rank patterns of length 3 and their time-reversal map."""
    patterns: list[tuple[int, int, int]] = []
    # Dense rank tuples in {0,1,2}^3 representing all weak orderings of 3 elements.
    for p in itertools.product((0, 1, 2), repeat=3):
        used = sorted(set(p))
        # Canonicalize dense ranks: e.g. (0, 2) is invalid without 1 -> must be (0, 1).
        if used == list(range(len(used))):
            patterns.append(p)
    assert len(patterns) == 13
    pat_to_id = {p: idx for idx, p in enumerate(patterns)}
    rev_map = np.array([pat_to_id[p[::-1]] for p in patterns], dtype=np.int64)
    return pat_to_id, rev_map


_WEAK_TO_ID, _WEAK_REV_MAP = _build_weak_order_alphabet()

# Standard 6 strict permutations for ablation against tie-breaking Bandt-Pompe.
_STRICT_PERMS = list(itertools.permutations((0, 1, 2)))
_STRICT_TO_ID = {p: idx for idx, p in enumerate(_STRICT_PERMS)}
_STRICT_REV_MAP = np.array([_STRICT_TO_ID[p[::-1]] for p in _STRICT_PERMS], dtype=np.int64)


def _encode_weak_d3(arr: NDArray[np.float64], tie_tol: float) -> tuple[NDArray[np.int64], float]:
    """Encode length-3 windows into the 13-state tie-aware weak-order alphabet."""
    a = arr[:-2]
    b = arr[1:-1]
    c = arr[2:]
    n_win = a.size

    # Dense ranks: rank(x) = count of strictly smaller elements in {a, b, c} (with tie_tol).
    r0 = (b < a - tie_tol).astype(np.int64) + (c < a - tie_tol).astype(np.int64)
    r1 = (a < b - tie_tol).astype(np.int64) + (c < b - tie_tol).astype(np.int64)
    r2 = (a < c - tie_tol).astype(np.int64) + (b < c - tie_tol).astype(np.int64)

    # Note: if two elements tie (e.g. a==b < c), standard dense rank gives (0,0,2).
    # Canonicalize to consecutive integers {0..k} so it matches _WEAK_TO_ID keys.
    codes = np.empty(n_win, dtype=np.int64)
    ties = 0
    for idx in range(n_win):
        triple = (int(r0[idx]), int(r1[idx]), int(r2[idx]))
        if triple == (0, 0, 2):
            triple = (0, 0, 1)
        elif triple == (0, 2, 0):
            triple = (0, 1, 0)
        elif triple == (2, 0, 0):
            triple = (1, 0, 0)
        if len(set(triple)) < 3:
            ties += 1
        codes[idx] = _WEAK_TO_ID[triple]
    return codes, float(ties / n_win)


def _encode_naive_d3(arr: NDArray[np.float64]) -> NDArray[np.int64]:
    """Encode length-3 windows breaking ties by index emergence (naive Bandt-Pompe)."""
    windows = np.lib.stride_tricks.sliding_window_view(arr, 3)
    # argsort twice gives rank order breaking ties by first occurrence.
    ranks = np.argsort(np.argsort(windows, axis=1, kind="stable"), axis=1)
    codes = np.empty(windows.shape[0], dtype=np.int64)
    for idx in range(windows.shape[0]):
        codes[idx] = _STRICT_TO_ID[(int(ranks[idx, 0]), int(ranks[idx, 1]), int(ranks[idx, 2]))]
    return codes


def _transition_jsd(codes: NDArray[np.int64], n_states: int, rev_map: NDArray[np.int64]) -> float:
    """Compute base-2 JSD between forward transition joint P(i->j) and time-reversed P(j_bar->i_bar)."""
    if codes.size < 2:
        return 0.0
    src = codes[:-1]
    dst = codes[1:]
    counts = np.bincount(src * n_states + dst, minlength=n_states * n_states).reshape(
        n_states, n_states
    )
    p_fwd = counts.astype(np.float64) / float(src.size)
    # Under time reversal, transition (i -> j) maps to (rev[j] -> rev[i]).
    p_rev = p_fwd[rev_map][:, rev_map].T
    m = 0.5 * (p_fwd + p_rev)

    def _kl(p: NDArray[np.float64], q: NDArray[np.float64]) -> float:
        mask = p > 0
        return float(np.sum(p[mask] * np.log2(p[mask] / q[mask])))

    jsd = 0.5 * (_kl(p_fwd, m) + _kl(p_rev, m))
    return max(0.0, float(jsd))


def compute_otia(
    rr: NDArray[np.float64] | list[float],
    tie_tol: float = 1e-9,
) -> dict[str, float]:
    """Compute tie-aware Ordinal Transition Irreversibility Asymmetry (OTIA).

    Compares the joint transition distribution ``P(i -> j)`` against its exact
    time-reversal conjugate ``P(bar(j) -> bar(i))`` via Jensen-Shannon divergence
    (in bits), eliminating both kinematic forbidden-transition artifacts and
    quantization-tie false positives (Bian 2012; Yao 2019).
    """
    arr = np.asarray(rr, dtype=np.float64)
    if arr.size < 10:
        return {"otia_jsd": float("nan"), "otia_tie_rate": float("nan"), "otia_naive_jsd": float("nan")}

    weak_codes, tie_rate = _encode_weak_d3(arr, tie_tol=tie_tol)
    jsd = _transition_jsd(weak_codes, n_states=13, rev_map=_WEAK_REV_MAP)

    naive_codes = _encode_naive_d3(arr)
    naive_jsd = _transition_jsd(naive_codes, n_states=6, rev_map=_STRICT_REV_MAP)

    return {
        "otia_jsd": jsd,
        "otia_tie_rate": tie_rate,
        "otia_naive_jsd": naive_jsd,
    }
