"""Measurement validity of PFC and OTIA (hakem R1.6, R1.7). Outcome-free.

1. Synthetic controls at MUSIC window lengths (600, 1000, 1400 beats; MUSIC windows: median 979, range 617-1882):
   negative (time-reversible) controls: white noise (G1), linear Gaussian AR(2) (G2);
   positive controls: nonlinear asymmetric autonomic process (G3) and a weaker 30:70 mixture of G3 and AR(2);
   each continuous and quantised to the 200 Hz sampling grid (5 ms), 200 replicates per cell, fixed seeds.
   Reported: median, 95th percentile (finite-sample floor for negative controls) and AUC versus AR(2).
2. Within-patient reproducibility across night windows in the analysed MUSIC patients (>= 4 windows):
   odd vs even selected windows -> patient medians -> ICC(2,1) (absolute agreement) and Spearman rho,
   for PFC, OTIA and comparators (mean RR, SDNN, RMSSD, DFA alpha1).

3. Spearman correlations of PFC and OTIA with the comparator indices and with beats per window.

Outputs (aggregate): results/music_index_synthetic_controls.csv, results/music_index_window_reproducibility.csv,
results/music_index_correlations.csv.
Usage: python scripts/music_index_measurement_validity.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as st

from hrv_dynamics.otia import compute_otia
from hrv_dynamics.pfc import compute_pfc_multilag
from hrv_dynamics.synthetic import gen_asymmetric_autonomic, gen_linear_ar2, gen_white_noise, quantize_rr

ROOT = Path(__file__).resolve().parents[1]
LENGTHS = (600, 1000, 1400)
N_REP = 200
SEED = 20261125


def _mix(n: int, rng: np.random.Generator) -> np.ndarray:
    a = gen_asymmetric_autonomic(n, rng=rng)
    b = gen_linear_ar2(n, rng=rng)
    z = 0.3 * (a - a.mean()) / a.std(ddof=1) + 0.7 * (b - b.mean()) / b.std(ddof=1)
    return 850.0 + 45.0 * z / z.std(ddof=1)


GENERATORS = {
    "G1_white_noise (negative)": lambda n, r: gen_white_noise(n, rng=r),
    "G2_linear_AR2 (negative)": lambda n, r: gen_linear_ar2(n, rng=r),
    "MIX30_G3_AR2 (weak positive)": _mix,
    "G3_asymmetric (positive)": lambda n, r: gen_asymmetric_autonomic(n, rng=r),
}


def auc(pos: np.ndarray, neg: np.ndarray) -> float:
    return float(st.mannwhitneyu(pos, neg, alternative="two-sided").statistic / (pos.size * neg.size))


def synthetic_controls() -> pd.DataFrame:
    rows, vals = [], {}
    for gi, (g, fn) in enumerate(GENERATORS.items()):
        for n in LENGTHS:
            for quant in ("continuous", "200Hz_grid"):
                rng = np.random.default_rng([SEED, gi, n])
                pfc, otia, tie = [], [], []
                for _ in range(N_REP):
                    rr = fn(n, rng)
                    if quant == "200Hz_grid":
                        rr = quantize_rr(rr, fs_ecg=200.0)
                    pfc.append(compute_pfc_multilag(rr)["pfc_rms_multi"])
                    o = compute_otia(rr)
                    otia.append(o["otia_jsd"])
                    tie.append(o["otia_tie_rate"])
                vals[(g, n, quant)] = (np.array(pfc), np.array(otia))
                rows.append({"generator": g, "n_beats": n, "sampling": quant, "n_rep": N_REP,
                             "pfc_median": np.median(pfc), "pfc_p95": np.percentile(pfc, 95),
                             "otia_median": np.median(otia), "otia_p95": np.percentile(otia, 95),
                             "tie_rate_median": np.median(tie)})
    df = pd.DataFrame(rows)
    ref = "G2_linear_AR2 (negative)"
    df["pfc_auc_vs_AR2"] = [auc(vals[(g, n, q)][0], vals[(ref, n, q)][0]) for g, n, q in zip(df.generator, df.n_beats, df.sampling)]
    df["otia_auc_vs_AR2"] = [auc(vals[(g, n, q)][1], vals[(ref, n, q)][1]) for g, n, q in zip(df.generator, df.n_beats, df.sampling)]
    return df


def icc21(x: np.ndarray, y: np.ndarray) -> float:
    """Two-way random, absolute agreement, single measurement (Shrout-Fleiss ICC(2,1))."""
    m = np.column_stack([x, y])
    n, k = m.shape
    gm = m.mean()
    msr = k * ((m.mean(1) - gm) ** 2).sum() / (n - 1)
    msc = n * ((m.mean(0) - gm) ** 2).sum() / (k - 1)
    sse = ((m - m.mean(1, keepdims=True) - m.mean(0, keepdims=True) + gm) ** 2).sum()
    mse = sse / ((n - 1) * (k - 1))
    return float((msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n))


def reproducibility() -> pd.DataFrame:
    w = pd.read_csv(ROOT / "data/derived/music/process/windows.csv", dtype={"subject_id": str})
    qc = pd.read_csv(ROOT / "data/derived/music/process/qc.csv", dtype={"subject_id": str})
    keep = set(qc.loc[qc.n_selected_windows >= 2, "subject_id"])
    w = w[w.subject_id.isin(keep)].sort_values(["subject_id", "start_sec"])
    w["half"] = w.groupby("subject_id").cumcount() % 2
    nwin = w.groupby("subject_id").size()
    w = w[w.subject_id.isin(nwin.index[nwin >= 4])]
    rows = []
    for c in ("pfc_rms_multi", "otia_jsd", "mean_rr", "sdnn", "rmssd", "dfa_alpha1"):
        p = w.groupby(["subject_id", "half"])[c].median().unstack()
        p = p.dropna()
        x, y = p[0].to_numpy(), p[1].to_numpy()
        rows.append({"metric": c, "n_patients": int(len(p)), "icc_2_1": icc21(x, y),
                     "spearman_rho": float(st.spearmanr(x, y).statistic),
                     "icc_2_1_log": icc21(np.log(x), np.log(y)) if (x > 0).all() and (y > 0).all() else np.nan})
    return pd.DataFrame(rows)


def correlations() -> pd.DataFrame:
    """Spearman correlations of PFC and OTIA with comparators (patient level) and with beats per window."""
    s = pd.read_csv(ROOT / "data/derived/music/process/subjects.csv", dtype={"subject_id": str})
    w = pd.read_csv(ROOT / "data/derived/music/process/windows.csv", dtype={"subject_id": str})
    qc = pd.read_csv(ROOT / "data/derived/music/process/qc.csv", dtype={"subject_id": str})
    keep = set(qc.loc[qc.n_selected_windows >= 2, "subject_id"])
    s, w = s[s.subject_id.isin(keep)], w[w.subject_id.isin(keep)]
    rows = []
    for idx in ("pfc_rms_multi", "otia_jsd"):
        rows.append({"index": idx, "level": "window", "comparator": "n_beats", "n": int(len(w)),
                     "spearman_rho": float(w[idx].corr(w["n_beats"], method="spearman"))})
        for c in ("mean_rr", "sdnn", "rmssd", "lf_hf_ratio", "ccm", "porta_pi", "guzik_gi", "sampen", "dfa_alpha1",
                  "dc", "sf_lf", "otia_jsd" if idx == "pfc_rms_multi" else "pfc_rms_multi"):
            rows.append({"index": idx, "level": "patient", "comparator": c, "n": int(len(s)),
                         "spearman_rho": float(s[idx].corr(s[c], method="spearman"))})
    return pd.DataFrame(rows)


def main() -> None:
    syn = synthetic_controls()
    syn.to_csv(ROOT / "results/music_index_synthetic_controls.csv", index=False)
    rep = reproducibility()
    rep.to_csv(ROOT / "results/music_index_window_reproducibility.csv", index=False)
    cor = correlations()
    cor.to_csv(ROOT / "results/music_index_correlations.csv", index=False)
    print(cor.round(3).to_string(index=False))
    pd.set_option("display.width", 220)
    print(syn.round(4).to_string(index=False))
    print(rep.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
