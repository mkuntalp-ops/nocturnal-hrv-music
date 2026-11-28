"""Save MUSIC out-of-fold (OOF) linear predictors and cross-check Harrell C / delta-C independently.

1. Rebuilds the v2/v3 complete-case cohort with the same functions as the analyses, re-runs the
   primary hierarchies (original penalty grid, seed 42) and requires the saved results to be
   reproduced exactly (deterministic pipeline).
2. Saves the OOF linear predictors with labels: data/derived/music/oof/oof_{v2_pfc,v3_otia}.csv (+ .sha256).
   Subject-level; not copied to results/.
3. Recomputes Harrell C for every model from the saved OOF file with an independent vectorised
   implementation (pairwise definition below, not hrv_dynamics.stats.harrell_c_index), and the
   M3 - M1 / M2 - M0 delta-C with an independent, unstratified subject bootstrap (different seed).
   Aggregate output: results/music_crosscheck.csv, results/music_crosscheck.json.

Comparable pair (i, j): subject i has an event and t_i < t_j, or t_i == t_j and j is censored.
Concordant if lp_i > lp_j; ties in lp count 0.5 (Harrell 1982).

This is a second calculation by the same author, not an independent review.

Usage: python scripts/music_oof_crosscheck.py [--music-dir /path/to/music/1.0.1]
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from hrv_dynamics import music_analysis as ana
from hrv_dynamics.cohorts import evaluate_cohort_hierarchy
from hrv_dynamics.music_protocol import read_subject_outcomes

ROOT = Path(__file__).resolve().parents[1]
CROSSCHECK_SEED = 20261125
CROSSCHECK_BOOT = 1000


def _load_sens():
    spec = importlib.util.spec_from_file_location("sens", Path(__file__).with_name("run_music_alpha_sensitivity.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def harrell_c_independent(t: np.ndarray, e: np.ndarray, lp: np.ndarray) -> float:
    t = np.asarray(t, float)
    e = np.asarray(e).astype(bool)
    lp = np.asarray(lp, float)
    ti, tj = t[:, None], t[None, :]
    comparable = e[:, None] & ((ti < tj) | ((ti == tj) & ~e[None, :]))
    di = lp[:, None] - lp[None, :]
    num = (comparable & (di > 0)).sum() + 0.5 * (comparable & (di == 0)).sum()
    den = comparable.sum()
    return float(num / den) if den else float("nan")


def bootstrap_delta(t, e, lp_a, lp_b, n_boot: int, seed: int) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    n = len(t)
    d = []
    for _ in range(n_boot):
        i = rng.integers(0, n, n)
        if e[i].sum() == 0:
            continue
        d.append(harrell_c_independent(t[i], e[i], lp_b[i]) - harrell_c_independent(t[i], e[i], lp_a[i]))
    lo, hi = np.percentile(d, [2.5, 97.5])
    return float(lo), float(hi)


def run(manifest_path: Path, process_dir: Path, music_dir: Path, results_dir: Path, oof_dir: Path,
        n_boot_dc: int = ana.N_BOOT_DC, n_boot_check: int = CROSSCHECK_BOOT) -> dict:
    out_json = results_dir / "music_crosscheck.json"
    if out_json.exists() or (oof_dir / "oof_v2_pfc.csv").exists():
        raise FileExistsError("cross-check outputs already exist; refusing to overwrite")
    sens = _load_sens()
    digests = {"manifest.csv": sens._check_digest(manifest_path, manifest_path.parent / "manifest.sha256")}
    for name in ("windows.csv", "subjects.csv", "qc.csv"):
        p = process_dir / name
        digests[name] = sens._check_digest(p, p.with_suffix(".csv.sha256"))
    man = pd.read_csv(manifest_path, dtype={"subject_id": str})
    qc = pd.read_csv(process_dir / "qc.csv", dtype={"subject_id": str})
    subj = pd.read_csv(process_dir / "subjects.csv", dtype={"subject_id": str})
    cc, covs = sens.complete_case_cohort(man, qc, subj, read_subject_outcomes(music_dir / "subject-info.csv"))

    t0 = time.time()
    oof_dir.mkdir(parents=True, exist_ok=True)
    rows, summary = [], {"note": "second calculation by the same author; not an independent review",
                         "n": int(len(cc)), "n_events": int(cc[ana.PRIMARY_EVENT].sum()), "analyses": {}}
    saved_paths = {"v2_pfc": results_dir / "music_primary.csv", "v3_otia": results_dir / "music_v3_primary.csv"}
    for key, proposed in (("v2_pfc", ana.FOCUS), ("v3_otia", ana.V3_FOCUS)):
        res, oof = evaluate_cohort_hierarchy(cc, outcome_col=ana.PRIMARY_EVENT, covariates=covs,
                                             time_col=ana.TIME_COL, n_boot=n_boot_dc, seed=ana.SEED,
                                             panel="protocol_v1", proposed_features=[proposed])
        if key == "v3_otia":
            res = res[res["model"] != "M2_Sensitivity"]
            oof = {k: v for k, v in oof.items() if k != "M2_Sensitivity"}
        saved = pd.read_csv(saved_paths[key])
        diff = sens.reproduction_check(res, saved)

        o = pd.DataFrame({"subject_id": cc["subject_id"].astype(str).to_numpy(),
                          "time_days": cc[ana.TIME_COL].to_numpy(float),
                          "event_death": cc[ana.PRIMARY_EVENT].to_numpy(int)})
        for m, lp in oof.items():
            o[f"lp_{m}"] = lp
        op = oof_dir / f"oof_{key}.csv"
        o.to_csv(op, index=False)
        op.with_suffix(".csv.sha256").write_text(f"{_sha256(op)}  {op.name}\n")

        # Independent recomputation from the saved file.
        o2 = pd.read_csv(op)
        t, e = o2["time_days"].to_numpy(float), o2["event_death"].to_numpy(bool)
        s = saved.set_index("model")
        c_ind = {}
        for m in [c[3:] for c in o2.columns if c.startswith("lp_")]:
            c_ind[m] = harrell_c_independent(t, e, o2[f"lp_{m}"].to_numpy(float))
            rows.append({"analysis": key, "model": m, "quantity": "c_index_pooled",
                         "saved": float(s.loc[m, "c_index_pooled"]), "independent": c_ind[m],
                         "abs_diff": abs(float(s.loc[m, "c_index_pooled"]) - c_ind[m])})
        for ext, base in (("M3_FullCombined", "M1_ClinLinNonlin"), ("M2_ClinLinProposed", "M0_ClinLinear")):
            dc = c_ind[ext] - c_ind[base]
            lo, hi = bootstrap_delta(t, e, o2[f"lp_{base}"].to_numpy(float), o2[f"lp_{ext}"].to_numpy(float),
                                     n_boot_check, CROSSCHECK_SEED)
            rows.append({"analysis": key, "model": ext, "quantity": f"delta_c_vs_{base}",
                         "saved": float(s.loc[ext, "delta_c"]), "independent": dc,
                         "abs_diff": abs(float(s.loc[ext, "delta_c"]) - dc),
                         "saved_ci_low": float(s.loc[ext, "delta_c_ci_low"]),
                         "saved_ci_high": float(s.loc[ext, "delta_c_ci_high"]),
                         "independent_ci_low": lo, "independent_ci_high": hi})
        summary["analyses"][key] = {"reproduction_max_abs_diff": diff, "oof_file": str(op.relative_to(ROOT))
                                    if op.is_relative_to(ROOT) else str(op), "oof_sha256": _sha256(op)}
    tab = pd.DataFrame(rows)
    results_dir.mkdir(parents=True, exist_ok=True)
    tp = results_dir / "music_crosscheck.csv"
    tab.to_csv(tp, index=False)
    summary["max_abs_diff_c_and_delta"] = float(tab["abs_diff"].max())
    summary["run"] = {"finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                      "wall_sec": round(time.time() - t0, 1), "input_sha256": digests,
                      "crosscheck_seed": CROSSCHECK_SEED, "crosscheck_boot": n_boot_check,
                      "bootstrap": "unstratified subject resampling (saved analysis: event-stratified)",
                      "script_sha256": _sha256(Path(__file__)), "python": sys.version.split()[0]}
    out_json.write_text(json.dumps(summary, indent=2))
    print(tab.round(5).to_string(index=False))
    print(json.dumps({k: summary[k] for k in ("n", "n_events", "max_abs_diff_c_and_delta")}, indent=2))
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--manifest", type=Path, default=Path("data/derived/music/manifest.csv"))
    ap.add_argument("--process-dir", type=Path, default=Path("data/derived/music/process"))
    ap.add_argument("--music-dir", type=Path, default=Path(os.environ.get("MUSIC_DIR", "/Volumes/KIOXIA/Datasets/music/1.0.1")))
    ap.add_argument("--results-dir", type=Path, default=Path("results"))
    ap.add_argument("--oof-dir", type=Path, default=Path("data/derived/music/oof"))
    a = ap.parse_args()
    run(a.manifest, a.process_dir, a.music_dir, a.results_dir, a.oof_dir)


if __name__ == "__main__":
    main()
