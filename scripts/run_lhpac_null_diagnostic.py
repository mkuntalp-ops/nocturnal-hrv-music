"""LH-PAC null/false-positive diagnostic: RR vs HR tachogram on null and coupled generators.

Explains why ``lhpac_z_shift`` is ~5 at modulation depth m=0 in G4: the IPFM model makes
HR linear in the drive, so RR = 1/HR contains LF x HF cross-terms (small but highly
"significant" PAC). Writes results/lhpac_null_diagnostic.csv (seeded, deterministic).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from hrv_dynamics.lhpac import compute_lhpac
from hrv_dynamics.synthetic import _ipfm_sample, gen_coupled_lhpac, gen_linear_ar2, gen_white_noise

ROOT = Path(__file__).resolve().parents[1]
N_REP = 200
N_BEATS = 900


def ipfm_uncoupled(rng: np.random.Generator, scale: float = 1.0, mean_rr: float = 850.0) -> np.ndarray:
    """Independent LF (0.08 Hz) and HF (0.26 Hz) drives, no coupling, IPFM beat generation."""
    fs = 8.0
    ns = int(np.ceil((N_BEATS * mean_rr / 1000.0) * 1.25 + 40) * fs)
    t = np.arange(ns) / fs
    pl = 2 * np.pi * 0.08 * t + rng.uniform(0, 2 * np.pi) + 0.5 * np.sin(2 * np.pi * 0.005 * t)
    ph = 2 * np.pi * 0.26 * t + rng.uniform(0, 2 * np.pi) + 0.5 * np.cos(2 * np.pi * 0.007 * t)
    drive = scale * (28 * np.cos(pl) + 34 * np.cos(ph)) + rng.normal(0, 3, ns)
    return _ipfm_sample(drive, fs, mean_rr, N_BEATS)


GENERATORS = {
    "G1_white_noise": lambda r: gen_white_noise(N_BEATS, rng=r),
    "G2_linear_AR2_beatdomain": lambda r: gen_linear_ar2(N_BEATS, rng=r),
    "IPFM_uncoupled": lambda r: ipfm_uncoupled(r),
    "IPFM_uncoupled_x2amp": lambda r: ipfm_uncoupled(r, 2.0),
    "G4_m0.0": lambda r: gen_coupled_lhpac(N_BEATS, mod_depth=0.0, rng=r),
    "G4_m0.2": lambda r: gen_coupled_lhpac(N_BEATS, mod_depth=0.2, rng=r),
    "G4_m0.4": lambda r: gen_coupled_lhpac(N_BEATS, mod_depth=0.4, rng=r),
    "G4_m0.8": lambda r: gen_coupled_lhpac(N_BEATS, mod_depth=0.8, rng=r),
}


def main() -> None:
    rows = []
    for name, gen in GENERATORS.items():
        for series in ("rr", "hr"):
            p, z, mi, mid = [], [], [], []
            for i in range(N_REP):
                rr = gen(np.random.default_rng(9000 + i))
                out = compute_lhpac(rr, rng=np.random.default_rng(i), series=series)
                p.append(out["lhpac_p_shift"])
                z.append(out["lhpac_z_shift"])
                mi.append(out["lhpac_mi"])
                mid.append(out["lhpac_mi_debiased"])
            z_arr = np.asarray(z)
            rows.append(
                {
                    "generator": name,
                    "series": series,
                    "n_rep": N_REP,
                    "reject_rate_p_shift_lt_0.05": float(np.mean(np.asarray(p) < 0.05)),
                    "z_shift_median": float(np.median(z_arr)),
                    "z_shift_p95": float(np.percentile(z_arr, 95)),
                    "mi_median": float(np.median(mi)),
                    "mi_debiased_median": float(np.median(mid)),
                }
            )
    df = pd.DataFrame(rows)
    out_path = ROOT / "results" / "lhpac_null_diagnostic.csv"
    df.to_csv(out_path, index=False)
    print(df.round(5).to_string(index=False))
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
