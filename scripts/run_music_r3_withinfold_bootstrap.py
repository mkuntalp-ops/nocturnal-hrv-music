"""Reviewer round R3 (item R3.1): refit-inclusive bootstrap of the pair-weighted within-fold delta-C (C5).

Definition frozen before running: docs/music_r3_ek_analizler_tanim.md. Post hoc, descriptive only.
Same 1,000 bootstrap samples, grouped nested CV and split checks as C3b (scripts/run_music_r2_refit_bootstrap.py,
unchanged); in addition every outer test fold's Harrell C and comparable-pair count are kept, so that

    dC_pw = sum_k n_k (C_ext,k - C_base,k) / sum_k n_k

can be formed per replicate. The pooled C of every replicate must reproduce the saved C3b values.

Usage: python scripts/run_music_r3_withinfold_bootstrap.py [--workers 8] [--music-dir /path/to/music/1.0.1]
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold

from hrv_dynamics import music_analysis as ana
from hrv_dynamics.music_protocol import read_subject_outcomes
from hrv_dynamics.stats import harrell_c_index
from hrv_dynamics.survival import DEFAULT_ALPHAS, _make_preproc, fit_cox_ridge

ROOT = Path(__file__).resolve().parents[1]
DEFINITION = ROOT / "docs" / "music_r3_ek_analizler_tanim.md"
N_BOOT = 1000
REFIT_SEED = 20261126
BENCHMARK = 0.01
PAIRS = [("M3_pfc", "M1"), ("M2_pfc", "M0"), ("M3_otia", "M1"), ("M2_otia", "M0")]


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(f"{name}.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


R2 = _load("run_music_r2_refit_bootstrap")
frozen_part = R2.frozen_part


def _sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def comparable_pairs(t: np.ndarray, e: np.ndarray) -> int:
    """Number of comparable pairs under the harrell_c_index rule (i an event; t_j > t_i, or t_j == t_i and j censored)."""
    e = np.asarray(e, bool)
    ti, tj = t[:, None], t[None, :]
    return int((e[:, None] & ((ti < tj) | ((ti == tj) & ~e[None, :]))).sum())


def within_fold(t: np.ndarray, e: np.ndarray, lp: np.ndarray, folds: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """Harrell C and comparable-pair count of each held-out fold."""
    c = np.array([harrell_c_index(t[te], e[te], lp[te]) for te in folds])
    n = np.array([comparable_pairs(t[te], e[te]) for te in folds], float)
    return c, n


def pair_weighted_delta(c_ext: np.ndarray, c_base: np.ndarray, n: np.ndarray) -> float:
    return float(np.sum(n * (c_ext - c_base)) / np.sum(n))


def grouped_nested_cv_folds(df: pd.DataFrame, groups: np.ndarray, sets: dict[str, list[str]],
                            seed: int = ana.SEED) -> tuple[dict[str, float], dict[str, np.ndarray], np.ndarray]:
    """C3b's grouped nested CV (same splits, checks, penalty selection and fits), keeping fold-level results.

    Returns pooled C per model, fold C per model and the fold comparable-pair counts.
    """
    t = df[ana.TIME_COL].to_numpy(float)
    e = df[ana.PRIMARY_EVENT].to_numpy(bool)
    groups = np.asarray(groups)
    outer = list(StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed).split(df, e.astype(int), groups))
    R2.check_outer(outer, t.size)
    for f, (tr, te) in enumerate(outer):
        R2.check_split(tr, te, groups, f"outer fold {f}")
    tests = [te for _, te in outer]
    pooled, fold_c, n_pairs = {}, {}, None
    for name, cols in sets.items():
        X = df[cols].to_numpy(float)
        lp = np.empty(t.size)
        for f, (tr, te) in enumerate(outer):
            if e[tr].sum() < 2 or e[te].sum() < 1:
                raise ValueError("too few events in a fold")
            a = R2.select_alpha_grouped_checked(X[tr], t[tr], e[tr], groups[tr], DEFAULT_ALPHAS, seed + f)
            pre = _make_preproc("median").fit(X[tr])
            b = fit_cox_ridge(pre.transform(X[tr]), t[tr], e[tr], alpha=a)
            lp[te] = pre.transform(X[te]) @ b
        pooled[name] = harrell_c_index(t, e, lp)
        fold_c[name], n = within_fold(t, e, lp, tests)
        if n_pairs is None:
            n_pairs = n
    return pooled, fold_c, n_pairs


def _one(args):
    b, idx, sub, sets = args
    df = sub.iloc[idx].reset_index(drop=True)
    try:
        pooled, fc, n = grouped_nested_cv_folds(df, idx, sets)
    except R2.SplitCheckError:
        raise
    except (ValueError, RuntimeError) as exc:
        return {"replicate": b, "failed": True, "reason": str(exc)[:80]}, []
    row = {"replicate": b, "failed": False, "reason": "", **{f"c_{m}": v for m, v in pooled.items()}}
    for ext, base in PAIRS:
        row[f"dc_{ext}_vs_{base}"] = pooled[ext] - pooled[base]
        row[f"dcpw_{ext}_vs_{base}"] = pair_weighted_delta(fc[ext], fc[base], n)
    folds = [{"replicate": b, "fold": k + 1, "pairs": int(n[k]), **{f"c_{m}": float(fc[m][k]) for m in fc}}
             for k in range(n.size)]
    return row, folds


def summarise(r: pd.DataFrame) -> pd.DataFrame:
    ok = r[~r.failed]
    out = []
    for ext, base in PAIRS:
        for kind, label in (("dcpw", "within-fold, pair-weighted"), ("dc", "pooled")):
            v = ok[f"{kind}_{ext}_vs_{base}"].to_numpy(float)
            lo, hi = np.percentile(v, [2.5, 97.5])
            lo_a, lo_b = R2.mc_order_bounds(v, 0.025)
            hi_a, hi_b = R2.mc_order_bounds(v, 0.975)
            out.append({"comparison": f"{ext} vs {base}", "aggregation": label, "n_ok": int(v.size),
                        "n_failed": int(r.failed.sum()), "median": float(np.median(v)), "pct_2.5": float(lo),
                        "pct_97.5": float(hi), "pct_2.5_mc99_low": lo_a, "pct_2.5_mc99_high": lo_b,
                        "pct_97.5_mc99_low": hi_a, "pct_97.5_mc99_high": hi_b,
                        "frac_ge_benchmark": float((v >= BENCHMARK).mean()),
                        "upper_below_benchmark": bool(hi < BENCHMARK),
                        "mc_bounds_cover_benchmark": bool(hi_a <= BENCHMARK <= hi_b),
                        "unreliable": bool(r.failed.mean() > 0.05)})
    return pd.DataFrame(out)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--music-dir", type=Path, default=Path(os.environ.get("MUSIC_DIR", "/Volumes/KIOXIA/Datasets/music/1.0.1")))
    a = ap.parse_args()
    res = ROOT / "results"
    out_json = res / "music_r3_c5_summary.json"
    if out_json.exists():
        raise FileExistsError(f"{out_json} exists; refusing to overwrite")
    frozen = (ROOT / "docs/frozen/music_r3_ek_analizler_tanim.sha256").read_text().split()[0]
    if hashlib.sha256(frozen_part(DEFINITION)).hexdigest() != frozen:
        raise RuntimeError("definition differs from its frozen digest")
    sens = _load("run_music_alpha_sensitivity")
    r1 = _load("run_music_r1_sensitivity")
    man_p = ROOT / "data/derived/music/manifest.csv"
    pdir = ROOT / "data/derived/music/process"
    digests = {"manifest.csv": sens._check_digest(man_p, man_p.parent / "manifest.sha256")}
    for n in ("windows.csv", "subjects.csv", "qc.csv"):
        digests[n] = sens._check_digest(pdir / n, (pdir / n).with_suffix(".csv.sha256"))
    man = pd.read_csv(man_p, dtype={"subject_id": str})
    qc = pd.read_csv(pdir / "qc.csv", dtype={"subject_id": str})
    subj = pd.read_csv(pdir / "subjects.csv", dtype={"subject_id": str})
    cc, covs = sens.complete_case_cohort(man, qc, subj, read_subject_outcomes(a.music_dir / "subject-info.csv"))
    sub, sets = r1.feature_sets(cc, covs)
    if len(sub) != 508 or int(sub[ana.PRIMARY_EVENT].sum()) != 116:
        raise RuntimeError("cohort differs from the analysis cohort (508, 116 deaths)")
    t0 = time.time()

    # Original cohort, grouped splitter (each patient its own group), no resampling.
    pooled0, fc0, n0 = grouped_nested_cv_folds(sub, np.arange(len(sub)), sets)
    saved_go = pd.read_csv(res / "music_r2_c3b_grouped_original.csv").set_index("model")
    orig_rows = []
    for ext, base in PAIRS:
        if abs((pooled0[ext] - pooled0[base]) - float(saved_go.loc[f"{ext} vs {base}", "c_grouped_split"])) > 1e-12:
            raise RuntimeError("grouped original-cohort pooled C does not reproduce S15")
        orig_rows.append({"comparison": f"{ext} vs {base}", "splitter": "StratifiedGroupKFold (singleton groups)",
                          "pooled_delta_c": pooled0[ext] - pooled0[base],
                          "within_fold_pw_delta_c": pair_weighted_delta(fc0[ext], fc0[base], n0)})
    c1 = pd.read_csv(res / "music_r1_c1_summary.csv")
    key = {"M3_pfc": ("v2_pfc", "M3_FullCombined"), "M2_pfc": ("v2_pfc", "M2_ClinLinProposed"),
           "M3_otia": ("v3_otia", "M3_FullCombined"), "M2_otia": ("v3_otia", "M2_ClinLinProposed")}
    for ext, base in PAIRS:
        an, model = key[ext]
        r = c1[(c1.analysis == an) & (c1.model == model)].iloc[0]
        orig_rows.append({"comparison": f"{ext} vs {base}", "splitter": "StratifiedKFold (primary, from C1)",
                          "pooled_delta_c": float(r.pooled_delta_c), "within_fold_pw_delta_c": float(r.pair_weighted_delta_c)})
    orig = pd.DataFrame(orig_rows)
    orig.to_csv(res / "music_r3_c5_original.csv", index=False)

    rng = np.random.default_rng(REFIT_SEED)
    idxs = [rng.integers(0, len(sub), len(sub)) for _ in range(N_BOOT)]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        out = list(ex.map(_one, [(b, idxs[b], sub, sets) for b in range(N_BOOT)], chunksize=4))
    r = pd.DataFrame([o[0] for o in out])
    folds = pd.DataFrame([x for o in out for x in o[1]])
    r.to_csv(res / "music_r3_c5_replicates.csv", index=False)
    folds.to_csv(res / "music_r3_c5_folds.csv", index=False)
    saved = pd.read_csv(res / "music_r2_c3b_replicates.csv")
    cols = [c for c in saved.columns if c.startswith(("c_", "dc_"))]
    diff = np.abs(r.set_index("replicate").loc[saved.replicate, cols].to_numpy(float) - saved[cols].to_numpy(float))
    repro = {"replicates_compared": int(len(saved)), "max_abs_diff": float(np.nanmax(diff)),
             "reproduced": bool(np.nanmax(diff) <= 1e-12)}
    s = summarise(r)
    s.to_csv(res / "music_r3_c5_summary.csv", index=False)
    summary = {"definition": str(DEFINITION.relative_to(ROOT)), "definition_sha256": frozen,
               "type": "post hoc descriptive sensitivity analysis (reviewer R3.1)", "n": int(len(sub)),
               "n_events": int(sub[ana.PRIMARY_EVENT].sum()), "reproduction_of_c3b_pooled": repro,
               "split_checks": "all outer and inner splits passed (run would have stopped otherwise)",
               "summary": s.to_dict("records"), "original_cohort": orig.to_dict("records"),
               "run": {"finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                       "wall_sec": round(time.time() - t0, 1), "input_sha256": digests,
                       "script_sha256": _sha256(Path(__file__)), "python": sys.version.split()[0],
                       "n_boot": N_BOOT, "refit_seed": REFIT_SEED}}
    out_json.write_text(json.dumps(summary, indent=2, default=float))
    pd.set_option("display.width", 240)
    print(json.dumps(repro), flush=True)
    print(orig.round(4).to_string(index=False))
    print(s.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
