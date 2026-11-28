"""Reviewer round R2 (item R2.2c): refit-inclusive bootstrap repeated with in-code checks (C3b).

Definition frozen before running: docs/music_r2_yeniden_egitimli_bootstrap_tanim.md. Post hoc, descriptive only.
Differences from R1 C3 (scripts/run_music_r1_sensitivity.py, left unchanged):
  * B = 1000 with the same seed and draw order, so replicates 0-199 must reproduce the saved C3 values;
  * every outer and inner split is checked (no group on both sides; each row tested exactly once in the outer CV);
  * per-replicate log (unique patients, events, copy multiplicity, fold sizes, chosen penalties, failures);
  * Monte Carlo order-statistic bounds for the percentile endpoints;
  * the grouped splitter run once on the original cohort beside the saved primary results.

Usage: python scripts/run_music_r2_refit_bootstrap.py [--workers 8] [--music-dir /path/to/music/1.0.1]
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
from scipy import stats as st
from sklearn.model_selection import StratifiedGroupKFold

from hrv_dynamics import music_analysis as ana
from hrv_dynamics.music_protocol import frozen_part, read_subject_outcomes
from hrv_dynamics.stats import harrell_c_index
from hrv_dynamics.survival import DEFAULT_ALPHAS, _make_preproc, cox_partial_loglik, fit_cox_ridge

ROOT = Path(__file__).resolve().parents[1]
DEFINITION = ROOT / "docs" / "music_r2_yeniden_egitimli_bootstrap_tanim.md"
N_BOOT = 1000
N_REPRO = 200
REFIT_SEED = 20261126
BENCHMARK = 0.01
PAIRS = [("M3_pfc", "M1"), ("M2_pfc", "M0"), ("M3_otia", "M1"), ("M2_otia", "M0")]
SAVED_NAMES = {"M0": "M0_ClinLinear", "M1": "M1_ClinLinNonlin", "M2": "M2_ClinLinProposed", "M3": "M3_FullCombined"}


class SplitCheckError(AssertionError):
    """A split violated the grouping contract: a code error, never a failed replicate."""


def _sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(f"{name}.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def check_split(tr: np.ndarray, te: np.ndarray, groups: np.ndarray, where: str) -> None:
    overlap = set(groups[tr].tolist()) & set(groups[te].tolist())
    if overlap:
        raise SplitCheckError(f"{where}: {len(overlap)} group(s) in both train and test")
    if np.intersect1d(tr, te).size:
        raise SplitCheckError(f"{where}: row index in both train and test")


def check_outer(splits: list[tuple[np.ndarray, np.ndarray]], n: int) -> None:
    counts = np.bincount(np.concatenate([te for _, te in splits]), minlength=n)
    if counts.size != n or not (counts == 1).all():
        raise SplitCheckError("outer CV: some rows are not tested exactly once")


def select_alpha_grouped_checked(X, t, e, g, alphas, seed) -> float:
    """Same computation as R1 select_alpha_grouped, plus split checks."""
    splits = list(StratifiedGroupKFold(n_splits=3, shuffle=True, random_state=seed).split(X, e.astype(int), g))
    scores = np.zeros(len(alphas))
    for j, (tr, te) in enumerate(splits):
        check_split(tr, te, g, f"inner fold {j}")
        pre = _make_preproc("median").fit(X[tr])
        Xa = pre.transform(X)
        for ai, a in enumerate(alphas):
            b = fit_cox_ridge(Xa[tr], t[tr], e[tr], alpha=a)
            scores[ai] += cox_partial_loglik(b, Xa, t, e)[0] - cox_partial_loglik(b, Xa[tr], t[tr], e[tr])[0]
    return float(alphas[int(np.argmax(scores))])


def grouped_nested_cv_checked(df: pd.DataFrame, groups: np.ndarray, sets: dict[str, list[str]],
                              seed: int = ana.SEED) -> tuple[dict[str, float], dict]:
    """Same computation as R1 grouped_nested_cv_c, plus split checks and a fold log."""
    t = df[ana.TIME_COL].to_numpy(float)
    e = df[ana.PRIMARY_EVENT].to_numpy(bool)
    groups = np.asarray(groups)
    outer = list(StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed).split(df, e.astype(int), groups))
    check_outer(outer, t.size)
    for f, (tr, te) in enumerate(outer):
        check_split(tr, te, groups, f"outer fold {f}")
    log = {"min_test_rows": int(min(te.size for _, te in outer)), "max_test_rows": int(max(te.size for _, te in outer)),
           "min_test_events": int(min(e[te].sum() for _, te in outer))}
    out = {}
    for name, cols in sets.items():
        X = df[cols].to_numpy(float)
        lp = np.empty(t.size)
        chosen = []
        for f, (tr, te) in enumerate(outer):
            if e[tr].sum() < 2 or e[te].sum() < 1:
                raise ValueError("too few events in a fold")
            a = select_alpha_grouped_checked(X[tr], t[tr], e[tr], groups[tr], DEFAULT_ALPHAS, seed + f)
            pre = _make_preproc("median").fit(X[tr])
            b = fit_cox_ridge(pre.transform(X[tr]), t[tr], e[tr], alpha=a)
            lp[te] = pre.transform(X[te]) @ b
            chosen.append(a)
        out[name] = harrell_c_index(t, e, lp)
        log[f"alphas_{name}"] = ";".join(f"{a:g}" for a in chosen)
    return out, log


def replicate_descriptors(idx: np.ndarray, e_all: np.ndarray) -> dict:
    u, cnt = np.unique(idx, return_counts=True)
    return {"unique_patients": int(u.size), "events_rows": int(e_all[idx].sum()),
            "events_unique": int(e_all[u].sum()), "max_copies": int(cnt.max())}


def _one(args):
    b, idx, sub, sets = args
    df = sub.iloc[idx].reset_index(drop=True)
    row = {"replicate": b, **replicate_descriptors(idx, sub[ana.PRIMARY_EVENT].to_numpy(bool))}
    try:
        c, log = grouped_nested_cv_checked(df, idx, sets)
    except SplitCheckError:
        raise
    except (ValueError, RuntimeError) as exc:
        return {**row, "failed": True, "reason": str(exc)[:80]}
    row.update({"failed": False, "reason": "", **log, **{f"c_{m}": v for m, v in c.items()}})
    for ext, base in PAIRS:
        row[f"dc_{ext}_vs_{base}"] = c[ext] - c[base]
    return row


def mc_order_bounds(v: np.ndarray, q: float, level: float = 0.99) -> tuple[float, float]:
    """Order-statistic bounds for the q-quantile reflecting only finite-B Monte Carlo error."""
    s = np.sort(v)
    n = s.size
    lo_r, hi_r = st.binom.ppf([(1 - level) / 2, (1 + level) / 2], n, q).astype(int)
    return float(s[max(lo_r - 1, 0)]), float(s[min(hi_r, n - 1)])


def summarise(r: pd.DataFrame) -> pd.DataFrame:
    ok = r[~r.failed]
    out = []
    for ext, base in PAIRS:
        v = ok[f"dc_{ext}_vs_{base}"].to_numpy(float)
        lo, hi = np.percentile(v, [2.5, 97.5])
        lo_a, lo_b = mc_order_bounds(v, 0.025)
        hi_a, hi_b = mc_order_bounds(v, 0.975)
        out.append({"comparison": f"{ext} vs {base}", "n_ok": int(v.size), "n_failed": int(r.failed.sum()),
                    "median": float(np.median(v)), "pct_2.5": float(lo), "pct_97.5": float(hi),
                    "pct_2.5_mc99_low": lo_a, "pct_2.5_mc99_high": lo_b,
                    "pct_97.5_mc99_low": hi_a, "pct_97.5_mc99_high": hi_b,
                    "frac_ge_benchmark": float((v >= BENCHMARK).mean()),
                    "upper_below_benchmark": bool(hi < BENCHMARK), "unreliable": bool(r.failed.mean() > 0.05)})
    return pd.DataFrame(out)


def reproduction_check(r: pd.DataFrame, saved: pd.DataFrame) -> dict:
    cols = [c for c in saved.columns if c.startswith(("c_", "dc_"))]
    a = r.set_index("replicate").loc[saved.replicate, cols].to_numpy(float)
    d = np.abs(a - saved[cols].to_numpy(float))
    return {"replicates_compared": int(len(saved)), "max_abs_diff": float(np.nanmax(d)),
            "reproduced": bool(np.nanmax(d) <= 1e-12)}


def grouped_on_original(sub: pd.DataFrame, sets: dict[str, list[str]], saved: dict[str, pd.DataFrame]) -> pd.DataFrame:
    c, log = grouped_nested_cv_checked(sub, np.arange(len(sub)), sets)
    rows = []
    for m, v in c.items():
        key, base = ("v3_otia", m.split("_")[0]) if m.endswith("otia") else ("v2_pfc", m.split("_")[0])
        prim = float(saved[key].set_index("model").loc[SAVED_NAMES[base], "c_index_pooled"])
        rows.append({"model": m, "c_primary_split": prim, "c_grouped_split": v, "alphas_grouped": log[f"alphas_{m}"]})
    d = pd.DataFrame(rows).set_index("model")
    for ext, base in PAIRS:
        d.loc[f"{ext} vs {base}", "c_primary_split"] = d.loc[ext, "c_primary_split"] - d.loc[base, "c_primary_split"]
        d.loc[f"{ext} vs {base}", "c_grouped_split"] = d.loc[ext, "c_grouped_split"] - d.loc[base, "c_grouped_split"]
    return d.reset_index()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--music-dir", type=Path, default=Path(os.environ.get("MUSIC_DIR", "/Volumes/KIOXIA/Datasets/music/1.0.1")))
    a = ap.parse_args()
    res = ROOT / "results"
    out_json = res / "music_r2_c3b_summary.json"
    if out_json.exists():
        raise FileExistsError(f"{out_json} exists; refusing to overwrite")
    frozen = (ROOT / "docs/frozen/music_r2_yeniden_egitimli_bootstrap_tanim.sha256").read_text().split()[0]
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
    saved = {"v2_pfc": pd.read_csv(res / "music_primary.csv"), "v3_otia": pd.read_csv(res / "music_v3_primary.csv")}
    t0 = time.time()

    rng = np.random.default_rng(REFIT_SEED)
    idxs = [rng.integers(0, len(sub), len(sub)) for _ in range(N_BOOT)]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        r = pd.DataFrame(list(ex.map(_one, [(b, idxs[b], sub, sets) for b in range(N_BOOT)], chunksize=4)))
    r.to_csv(res / "music_r2_c3b_replicates.csv", index=False)
    repro = reproduction_check(r, pd.read_csv(res / "music_r1_c3_replicates.csv").iloc[:N_REPRO])
    s = summarise(r)
    s.to_csv(res / "music_r2_c3b_summary.csv", index=False)
    g = grouped_on_original(sub, sets, saved)
    g.to_csv(res / "music_r2_c3b_grouped_original.csv", index=False)
    desc = r[["unique_patients", "events_rows", "events_unique", "max_copies", "min_test_events"]].describe().T
    desc.to_csv(res / "music_r2_c3b_replicate_descriptors.csv")
    summary = {"definition": str(DEFINITION.relative_to(ROOT)), "definition_sha256": frozen,
               "type": "post hoc descriptive sensitivity analysis (reviewer R2.2c)", "n": int(len(sub)),
               "n_events": int(sub[ana.PRIMARY_EVENT].sum()), "reproduction_of_r1_c3": repro,
               "split_checks": "all outer and inner splits passed (run would have stopped otherwise)",
               "summary": s.to_dict("records"), "grouped_on_original": g.to_dict("records"),
               "run": {"finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                       "wall_sec": round(time.time() - t0, 1), "input_sha256": digests,
                       "script_sha256": _sha256(Path(__file__)), "python": sys.version.split()[0],
                       "n_boot": N_BOOT, "refit_seed": REFIT_SEED}}
    out_json.write_text(json.dumps(summary, indent=2, default=float))
    pd.set_option("display.width", 220)
    print(json.dumps(repro), flush=True)
    print(s.round(4).to_string(index=False))
    print(g.round(4).to_string(index=False))
    print(desc.round(1).to_string())


if __name__ == "__main__":
    main()
