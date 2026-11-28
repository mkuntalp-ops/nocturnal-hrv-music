"""Post-hoc sensitivity analysis: extended ridge penalty grid (docs/music_duyarlilik_ceza_izgarasi.md).

Re-runs the v2 (PFC) and v3 (OTIA) primary hierarchies (all-cause death, complete case) with the
extended grid. As a reproduction check it first re-runs both with the original grid and requires the
saved results/music_primary.csv and results/music_v3_primary.csv to be reproduced exactly.
Aggregate outputs only: results/music_sens_alpha_*.csv and results/music_sens_alpha_summary.json.

Usage: python scripts/run_music_alpha_sensitivity.py [--music-dir /Volumes/KIOXIA/Datasets/music/1.0.1]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from hrv_dynamics import music_analysis as ana
from hrv_dynamics.cohorts import evaluate_cohort_hierarchy
from hrv_dynamics.music_protocol import frozen_part, ntprobnp_rule, read_subject_outcomes
from hrv_dynamics.survival import DEFAULT_ALPHAS

ROOT = Path(__file__).resolve().parents[1]
EXTENDED_ALPHAS: tuple[float, ...] = (0.01, 0.1, 1.0, 10.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0)
DEFINITION = "docs/music_duyarlilik_ceza_izgarasi.md"
FROZEN_DIGEST = ROOT / "docs" / "frozen" / "music_duyarlilik_ceza_izgarasi.sha256"
CMP = ["model", "compared_vs", "n_features", "c_index_pooled", "c_index_fold_mean", "median_alpha",
       "chosen_alphas", "delta_c", "delta_c_ci_low", "delta_c_ci_high"]
REPRO_COLS = ["c_index_pooled", "c_index_fold_mean", "median_alpha", "delta_c", "delta_c_ci_low", "delta_c_ci_high"]


def _sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check_frozen_definition(doc_path: Path, digest_file: Path) -> str:
    expected = digest_file.read_text().split()[0]
    actual = hashlib.sha256(frozen_part(doc_path)).hexdigest()
    if actual != expected:
        raise RuntimeError(f"{doc_path.name}: frozen prefix SHA256 does not match {digest_file.name}")
    return actual


def _check_digest(path: Path, digest_file: Path) -> str:
    expected = digest_file.read_text().split()[0]
    if _sha256(path) != expected:
        raise RuntimeError(f"{path.name}: SHA256 does not match the frozen digest")
    return expected


def complete_case_cohort(manifest: pd.DataFrame, qc: pd.DataFrame, subjects: pd.DataFrame,
                         outcomes_raw: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """Same steps and functions as the v2/v3 analyses."""
    cohort, _ = ana.outcome_free_cohort(manifest, qc, subjects, extra_features=(ana.V3_FOCUS,))
    covs = list(ntprobnp_rule(cohort)["m0_covariates"])
    d, _ = ana.merge_outcomes(cohort, outcomes_raw)
    cc, _ = ana.complete_case(d, covs, extra_features=(ana.V3_FOCUS,))
    return cc, covs


def hierarchy(cc: pd.DataFrame, covs: list[str], proposed: str, alphas: tuple[float, ...], n_boot: int) -> pd.DataFrame:
    res, _ = evaluate_cohort_hierarchy(cc, outcome_col=ana.PRIMARY_EVENT, covariates=covs, time_col=ana.TIME_COL,
                                       n_boot=n_boot, seed=ana.SEED, panel="protocol_v1",
                                       proposed_features=[proposed], alphas=alphas)
    return res


def reproduction_check(new: pd.DataFrame, saved: pd.DataFrame) -> float:
    a = new.set_index("model").loc[saved["model"], REPRO_COLS].to_numpy(float)
    b = saved.set_index("model")[REPRO_COLS].to_numpy(float)
    diff = float(np.nanmax(np.abs(a - b)))
    if diff > 1e-12:
        raise RuntimeError(f"Original-grid rerun does not reproduce the saved results (max diff {diff:g})")
    return diff


def run(manifest_path: Path, process_dir: Path, music_dir: Path, results_dir: Path, n_boot: int = ana.N_BOOT_DC,
        saved_v2: Path | None = None, saved_v3: Path | None = None) -> dict:
    out_summary = results_dir / "music_sens_alpha_summary.json"
    if out_summary.exists():
        raise FileExistsError(f"{out_summary} exists; refusing to overwrite")
    def_sha = check_frozen_definition(ROOT / DEFINITION, FROZEN_DIGEST)
    digests = {"manifest.csv": _check_digest(manifest_path, manifest_path.parent / "manifest.sha256")}
    for name in ("windows.csv", "subjects.csv", "qc.csv"):
        p = process_dir / name
        digests[name] = _check_digest(p, p.with_suffix(".csv.sha256"))
    man = pd.read_csv(manifest_path, dtype={"subject_id": str})
    qc = pd.read_csv(process_dir / "qc.csv", dtype={"subject_id": str})
    subj = pd.read_csv(process_dir / "subjects.csv", dtype={"subject_id": str})
    cc, covs = complete_case_cohort(man, qc, subj, read_subject_outcomes(music_dir / "subject-info.csv"))

    t0 = time.time()
    summary: dict = {"definition": DEFINITION, "type": "post-hoc sensitivity analysis (descriptive)",
                     "n": int(len(cc)), "n_events": int(cc[ana.PRIMARY_EVENT].sum()),
                     "original_alphas": list(DEFAULT_ALPHAS), "extended_alphas": list(EXTENDED_ALPHAS),
                     "analyses": {}}
    saved = {"v2_pfc": saved_v2 or results_dir / "music_primary.csv",
             "v3_otia": saved_v3 or results_dir / "music_v3_primary.csv"}
    tables = []
    for key, proposed in (("v2_pfc", ana.FOCUS), ("v3_otia", ana.V3_FOCUS)):
        orig = hierarchy(cc, covs, proposed, DEFAULT_ALPHAS, n_boot)
        orig = orig[orig["model"] != "M2_Sensitivity"] if key == "v3_otia" else orig
        diff = reproduction_check(orig, pd.read_csv(saved[key]))
        ext = hierarchy(cc, covs, proposed, EXTENDED_ALPHAS, n_boot)
        if key == "v3_otia":
            ext = ext[ext["model"] != "M2_Sensitivity"]
        for grid, df in (("original", orig), ("extended", ext)):
            t = df[[c for c in CMP if c in df.columns]].copy()
            t.insert(0, "grid", grid)
            t.insert(0, "analysis", key)
            tables.append(t)
        o = orig.set_index("model").loc["M3_FullCombined"]
        e = ext.set_index("model").loc["M3_FullCombined"]
        same_side = bool((o["delta_c_ci_low"] > 0) == (e["delta_c_ci_low"] > 0))
        max_alpha = max(float(a) for m in ext["chosen_alphas"] for a in str(m).split(";"))
        summary["analyses"][key] = {
            "proposed": proposed,
            "reproduction_max_abs_diff": diff,
            "original_M3_vs_M1": {k: float(o[k]) for k in ("delta_c", "delta_c_ci_low", "delta_c_ci_high")},
            "extended_M3_vs_M1": {k: float(e[k]) for k in ("delta_c", "delta_c_ci_low", "delta_c_ci_high")},
            "lower_bound_same_side_of_zero": same_side,
            "interpretation": ("primary result insensitive to the upper grid limit" if same_side
                               else "primary result sensitive to the penalty grid"),
            "extended_max_chosen_alpha": max_alpha,
            "extended_alpha_at_new_upper_limit": bool(max_alpha >= EXTENDED_ALPHAS[-1]),
        }
    results_dir.mkdir(parents=True, exist_ok=True)
    out = pd.concat(tables, ignore_index=True)
    p = results_dir / "music_sens_alpha_models.csv"
    if p.exists():
        raise FileExistsError(f"{p} exists; refusing to overwrite")
    out.to_csv(p, index=False)
    summary["run"] = {"finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                      "wall_sec": round(time.time() - t0, 1), "n_boot": n_boot, "input_sha256": digests,
                      "definition_sha256": def_sha,
                      "script_sha256": _sha256(Path(__file__)), "python": sys.version.split()[0],
                      "outputs_sha256": {str(p): _sha256(p)}}
    out_summary.write_text(json.dumps(summary, indent=2))
    print(out.round(4).to_string(index=False))
    print(json.dumps(summary["analyses"], indent=2))
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--manifest", type=Path, default=Path("data/derived/music/manifest.csv"))
    ap.add_argument("--process-dir", type=Path, default=Path("data/derived/music/process"))
    ap.add_argument("--music-dir", type=Path, default=Path(os.environ.get("MUSIC_DIR", "/Volumes/KIOXIA/Datasets/music/1.0.1")))
    ap.add_argument("--results-dir", type=Path, default=Path("results"))
    a = ap.parse_args()
    run(a.manifest, a.process_dir, a.music_dir, a.results_dir)


if __name__ == "__main__":
    main()
