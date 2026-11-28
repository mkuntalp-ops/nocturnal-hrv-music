"""Reviewer round R3 (item R3.5): variable-level missingness before complete-case filtering. Outcome-free.

Uses the analysis's own outcome-free cohort builder (signal-eligible cohort, >= 2 clean night windows) and the
covariate rule of protocol v2 section 7. Outcomes are not read. Output: results/music_r3_missingness.csv (aggregate).

Usage: python scripts/music_r3_missingness.py
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from hrv_dynamics import music_analysis as ana
from hrv_dynamics.cohorts import PANELS
from hrv_dynamics.music_protocol import ntprobnp_rule

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "music_r3_missingness.csv"


def main() -> None:
    if OUT.exists():
        raise FileExistsError(f"{OUT} exists; refusing to overwrite")
    man = pd.read_csv(ROOT / "data/derived/music/manifest.csv", dtype={"subject_id": str})
    pdir = ROOT / "data/derived/music/process"
    qc = pd.read_csv(pdir / "qc.csv", dtype={"subject_id": str})
    subj = pd.read_csv(pdir / "subjects.csv", dtype={"subject_id": str})
    cohort, _ = ana.outcome_free_cohort(man, qc, subj, extra_features=(ana.V3_FOCUS,))
    rule = ntprobnp_rule(cohort)
    covs = list(rule["m0_covariates"])
    nonlin = ["ccm", "porta_pi", "guzik_gi", "sampen", "dfa_alpha1", "dc", *PANELS["protocol_v1"]["extra_baselines"]]
    groups = [("Clinical covariate (M0)", covs), ("Linear HRV (M0)", list(ana.LINEAR_HRV)),
              ("Nonlinear HRV (M1)", nonlin), ("Index", [ana.FOCUS, ana.V3_FOCUS])]
    rows = []
    for g, cols in groups:
        for c in cols:
            if c not in cohort.columns:
                raise KeyError(c)
            k = int(cohort[c].isna().sum())
            rows.append({"group": g, "variable": c, "n": int(len(cohort)), "n_missing": k,
                         "pct_missing": round(100 * k / len(cohort), 1)})
    allv = [c for _, cols in groups for c in cols]
    miss_any = cohort[allv].isna().any(axis=1)
    rows.append({"group": "Any model variable", "variable": "(any of the above)", "n": int(len(cohort)),
                 "n_missing": int(miss_any.sum()), "pct_missing": round(100 * miss_any.mean(), 1)})
    out = pd.DataFrame(rows)
    print(f"NT-proBNP missing fraction {rule['ntprobnp_missing_frac']:.3f}; in M0: {rule['ntprobnp_in_m0']}")
    out.to_csv(OUT, index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
