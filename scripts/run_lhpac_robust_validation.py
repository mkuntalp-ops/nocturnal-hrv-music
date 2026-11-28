"""Synthetic validation of the domain-robust LH-PAC (``lhpac_robust_mi`` / ``lhpac_robust_p``).

Uses synthetic data only (no cohort data). Pass criteria were fixed in this docstring
BEFORE the first execution (2026-11-23) and must not be edited after seeing results:

  C1 Type-I error: for every null generator, rejection rate of lhpac_robust_p < 0.05
     is <= 0.075 (one-sided 95% binomial bound around 0.05 for 200 replicates).
  C2 Power: rejection rate >= 0.80 at modulation depth m = 0.4 for coupling generated
     in the HR domain (IPFM) AND in the RR domain (additive).
  C3 Dose-response: median lhpac_robust_mi strictly increases over m = 0.2, 0.4, 0.8 in
     both coupling domains, and pooled Spearman rho(m, robust_mi) over m in
     {0, 0.2, 0.4, 0.8} >= 0.70 in both domains.
  C4 Null effect size: median robust_mi of every null <= 10% of the smaller of the two
     domains' median robust_mi at m = 0.2.
  C5 Amplitude confound: pooled over uncoupled IPFM nulls with amplitude scale in
     {0.5, 1, 2, 3}, |Spearman rho(robust_mi, SDNN)| <= 0.20.
  C6 Stability: between-realisation CV of robust_mi at m = 0.4 <= 0.30 (both domains).
  C7 125 Hz quantisation (worst case: raw 8 ms rounding, no parabolic refinement):
     (a) type-I rate <= 0.075 for the white-noise and IPFM-uncoupled nulls;
     (b) |median relative change| of robust_mi at m = 0.4 <= 0.10 (both domains).

The RR-only and HR-only metrics are reported alongside for contrast (descriptive).
Window: 1050 beats at mean RR 850 ms (~15 min), matching the protocol window.
Outputs: results/lhpac_robust_validation.csv, results/lhpac_robust_validation_criteria.csv
"""

from __future__ import annotations

from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
from scipy import stats

from hrv_dynamics.lhpac import compute_lhpac_robust
from hrv_dynamics.synthetic import (
    _ipfm_sample,
    gen_coupled_lhpac,
    gen_linear_ar2,
    gen_white_noise,
    quantize_rr,
)

ROOT = Path(__file__).resolve().parents[1]
N_REP = 200
N_BEATS = 1050
MEAN_RR = 850.0
SEED0 = 20000


def _oscillators(rng: np.random.Generator, ns: int, fs: float) -> tuple[np.ndarray, np.ndarray]:
    t = np.arange(ns) / fs
    pl = 2 * np.pi * 0.08 * t + rng.uniform(0, 2 * np.pi) + 0.5 * np.sin(2 * np.pi * 0.005 * t)
    ph = 2 * np.pi * 0.26 * t + rng.uniform(0, 2 * np.pi) + 0.5 * np.cos(2 * np.pi * 0.007 * t)
    return pl, ph


def ipfm_uncoupled(rng: np.random.Generator, scale: float = 1.0) -> np.ndarray:
    """HR-linear drive (IPFM) with independent LF and HF oscillators: no coupling."""
    fs = 8.0
    ns = int(np.ceil((N_BEATS * MEAN_RR / 1000.0) * 1.25 + 40) * fs)
    pl, ph = _oscillators(rng, ns, fs)
    drive = scale * (28 * np.cos(pl) + 34 * np.cos(ph)) + rng.normal(0, 3, ns)
    return _ipfm_sample(drive, fs, MEAN_RR, N_BEATS)


def rr_additive(rng: np.random.Generator, mod_depth: float) -> np.ndarray:
    """RR-linear construction: oscillators added directly to RR at beat times.

    mod_depth = 0 gives an RR-domain null; > 0 gives coupling defined in the RR domain.
    """
    fs = 8.0
    ns = int(np.ceil((N_BEATS * MEAN_RR / 1000.0) * 1.25 + 40) * fs)
    t = np.arange(ns) / fs
    pl, ph = _oscillators(rng, ns, fs)
    noise = np.zeros(ns)
    eps = rng.normal(0, 4.5, ns)
    for k in range(1, ns):
        noise[k] = 0.7 * noise[k - 1] + eps[k]
    drive = 28 * np.cos(pl) + 34 * (1 + mod_depth * np.cos(pl)) * np.cos(ph) + noise
    t_beats = np.arange(N_BEATS) * MEAN_RR / 1000.0 + 5.0
    return MEAN_RR + np.interp(t_beats, t, drive)


def ar2_hr_domain(rng: np.random.Generator) -> np.ndarray:
    """Linear Gaussian AR(2) generated as HR (bpm), converted to RR: HR-domain linear null."""
    hr = gen_linear_ar2(N_BEATS, mean_rr=60000.0 / MEAN_RR, sd_rr=3.5, rng=rng)
    return 60000.0 / hr


NULLS: dict[str, Callable[[np.random.Generator], np.ndarray]] = {
    "N1_white_noise_RR": lambda r: gen_white_noise(N_BEATS, rng=r),
    "N2_AR2_RRdomain": lambda r: gen_linear_ar2(N_BEATS, rng=r),
    "N3_AR2_HRdomain": ar2_hr_domain,
    "N4_IPFM_uncoupled": lambda r: ipfm_uncoupled(r, 1.0),
    "N5_IPFM_uncoupled_x2": lambda r: ipfm_uncoupled(r, 2.0),
    "N6_RRadditive_uncoupled": lambda r: rr_additive(r, 0.0),
    "N7_G4_IPFM_m0": lambda r: gen_coupled_lhpac(N_BEATS, mod_depth=0.0, rng=r),
}
DEPTHS = (0.2, 0.4, 0.8)
ALTS: dict[str, Callable[[np.random.Generator], np.ndarray]] = {}
for _m in DEPTHS:
    ALTS[f"A_HRdomain_IPFM_m{_m}"] = (lambda mm: lambda r: gen_coupled_lhpac(N_BEATS, mod_depth=mm, rng=r))(_m)
    ALTS[f"A_RRdomain_additive_m{_m}"] = (lambda mm: lambda r: rr_additive(r, mm))(_m)


def _run(name: str, gen: Callable[[np.random.Generator], np.ndarray], quantize: bool = False) -> pd.DataFrame:
    rows = []
    for i in range(N_REP):
        rr = gen(np.random.default_rng(SEED0 + i))
        if quantize:
            rr = quantize_rr(rr, fs_ecg=125.0)
        out = compute_lhpac_robust(rr, rng=np.random.default_rng(SEED0 + 50000 + i))
        rows.append(
            {
                "condition": name,
                "quantized_125hz": quantize,
                "rep": i,
                "sdnn": float(np.std(rr, ddof=1)),
                "rr_mi_debiased": out["lhpac_mi_debiased"],
                "rr_p_shift": out["lhpac_p_shift"],
                "hr_mi_debiased": out["lhpac_hr_mi_debiased"],
                "hr_p_shift": out["lhpac_hr_p_shift"],
                "robust_mi": out["lhpac_robust_mi"],
                "robust_p": out["lhpac_robust_p"],
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    frames = [_run(n, g) for n, g in {**NULLS, **ALTS}.items()]
    # m = 0 counterparts of each coupling domain for the dose-response criterion.
    for scale in (0.5, 3.0):  # extra amplitude levels for C5 (1 and 2 are N4/N5)
        frames.append(_run(f"N_IPFM_uncoupled_scale{scale}", (lambda s: lambda r: ipfm_uncoupled(r, s))(scale)))
    for name in ("N1_white_noise_RR", "N4_IPFM_uncoupled", "A_HRdomain_IPFM_m0.4", "A_RRdomain_additive_m0.4"):
        frames.append(_run(name, {**NULLS, **ALTS}[name], quantize=True))
    df = pd.concat(frames, ignore_index=True)
    df.to_csv(ROOT / "results" / "lhpac_robust_validation.csv", index=False)

    raw = df[~df["quantized_125hz"]]
    summ = (
        raw.groupby("condition")
        .agg(
            robust_reject=("robust_p", lambda p: float(np.mean(p < 0.05))),
            rr_reject=("rr_p_shift", lambda p: float(np.mean(p < 0.05))),
            hr_reject=("hr_p_shift", lambda p: float(np.mean(p < 0.05))),
            robust_mi_median=("robust_mi", "median"),
            rr_mi_median=("rr_mi_debiased", "median"),
            hr_mi_median=("hr_mi_debiased", "median"),
        )
        .reset_index()
    )
    print(summ.round(5).to_string(index=False))

    med = raw.groupby("condition")["robust_mi"].median()
    rej = raw.groupby("condition")["robust_p"].apply(lambda p: float(np.mean(p < 0.05)))
    crit = []

    null_names = [n for n in raw["condition"].unique() if n.startswith("N")]
    worst_null = max(null_names, key=lambda n: rej[n])
    crit.append(("C1_type1_all_nulls<=0.075", rej[worst_null] <= 0.075, f"max={rej[worst_null]:.3f} ({worst_null})"))

    p_hr, p_rr = rej["A_HRdomain_IPFM_m0.4"], rej["A_RRdomain_additive_m0.4"]
    crit.append(("C2_power_m0.4>=0.80", (p_hr >= 0.80) and (p_rr >= 0.80), f"HR-domain={p_hr:.3f}, RR-domain={p_rr:.3f}"))

    c3_ok, c3_txt = True, []
    for dom, zero in (("A_HRdomain_IPFM", "N7_G4_IPFM_m0"), ("A_RRdomain_additive", "N6_RRadditive_uncoupled")):
        meds = [med[f"{dom}_m{m}"] for m in DEPTHS]
        mono = all(a < b for a, b in zip(meds, meds[1:]))
        sub = pd.concat(
            [raw[raw.condition == zero].assign(m=0.0)]
            + [raw[raw.condition == f"{dom}_m{m}"].assign(m=m) for m in DEPTHS]
        )
        rho = float(stats.spearmanr(sub["m"], sub["robust_mi"]).statistic)
        c3_ok &= mono and rho >= 0.70
        c3_txt.append(f"{dom}: monotone={mono}, rho={rho:.3f}")
    crit.append(("C3_dose_response", c3_ok, "; ".join(c3_txt)))

    ref = min(med["A_HRdomain_IPFM_m0.2"], med["A_RRdomain_additive_m0.2"])
    worst_med = max(null_names, key=lambda n: med[n])
    crit.append(("C4_null_effect<=10%_of_m0.2", med[worst_med] <= 0.10 * ref, f"max null median={med[worst_med]:.6f} ({worst_med}), 10% ref={0.1 * ref:.6f}"))

    amp = raw[raw.condition.isin(["N_IPFM_uncoupled_scale0.5", "N4_IPFM_uncoupled", "N5_IPFM_uncoupled_x2", "N_IPFM_uncoupled_scale3.0"])]
    rho_rob = float(stats.spearmanr(amp["robust_mi"], amp["sdnn"]).statistic)
    rho_rr = float(stats.spearmanr(amp["rr_mi_debiased"], amp["sdnn"]).statistic)
    crit.append(("C5_amplitude_|rho|<=0.20", abs(rho_rob) <= 0.20, f"robust rho={rho_rob:.3f} (RR-only rho={rho_rr:.3f})"))

    cvs = {d: float(raw[raw.condition == d]["robust_mi"].std(ddof=1) / raw[raw.condition == d]["robust_mi"].mean())
           for d in ("A_HRdomain_IPFM_m0.4", "A_RRdomain_additive_m0.4")}
    crit.append(("C6_CV_m0.4<=0.30", all(v <= 0.30 for v in cvs.values()), ", ".join(f"{k}={v:.3f}" for k, v in cvs.items())))

    q = df[df["quantized_125hz"]]
    q_rej = q.groupby("condition")["robust_p"].apply(lambda p: float(np.mean(p < 0.05)))
    c7a = all(q_rej[n] <= 0.075 for n in ("N1_white_noise_RR", "N4_IPFM_uncoupled"))
    rel = {d: float(q[q.condition == d]["robust_mi"].median() / med[d] - 1.0) for d in ("A_HRdomain_IPFM_m0.4", "A_RRdomain_additive_m0.4")}
    c7b = all(abs(v) <= 0.10 for v in rel.values())
    crit.append(("C7_quantization_125hz", c7a and c7b, f"type-I: {q_rej.round(3).to_dict()}; rel change: { {k: round(v, 3) for k, v in rel.items()} }"))

    df_c = pd.DataFrame(crit, columns=["criterion", "passed", "detail"])
    df_c.to_csv(ROOT / "results" / "lhpac_robust_validation_criteria.csv", index=False)
    summ.to_csv(ROOT / "results" / "lhpac_robust_validation_summary.csv", index=False)
    print()
    print(df_c.to_string(index=False))


if __name__ == "__main__":
    main()
