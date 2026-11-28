"""Post hoc sensitivity analyses for reviewer round R1 (definition frozen before running:
docs/music_r1_ek_analizler_tanim.md). Descriptive only; the primary results are unchanged.

C1  within-fold delta-C and pair-weighted summary from the saved OOF predictions
C2  repeated nested CV (seeds 1..20): split sensitivity, no intervals
C3  refit-inclusive subject bootstrap of the whole nested-CV procedure (B = 200, grouped folds)
C4  Uno's C at tau = 1095 days on the saved OOF predictions (fixed-OOF paired bootstrap)
Extra: reverse Kaplan-Meier median follow-up.

Aggregate outputs: results/music_r1_*.csv and results/music_r1_summary.json (refuses to overwrite).
Usage: python scripts/run_music_r1_sensitivity.py [--workers 8] [--music-dir /path/to/music/1.0.1]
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
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold

from hrv_dynamics import music_analysis as ana
from hrv_dynamics.cohorts import PANELS, build_model_hierarchy
from hrv_dynamics.music_protocol import read_subject_outcomes
from hrv_dynamics.stats import harrell_c_index
from hrv_dynamics.survival import DEFAULT_ALPHAS, _make_preproc, cox_partial_loglik, evaluate_nested_cv_cox, fit_cox_ridge

ROOT = Path(__file__).resolve().parents[1]
DEFINITION = ROOT / "docs" / "music_r1_ek_analizler_tanim.md"
REPEAT_SEEDS = tuple(range(1, 21))
N_BOOT_REFIT = 200
REFIT_SEED = 20261126
TAU_UNO = 1095.0
N_BOOT_UNO = 1000
BENCHMARK = 0.01
PAIRS = [("M3_pfc", "M1"), ("M2_pfc", "M0"), ("M3_otia", "M1"), ("M2_otia", "M0")]


def _sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(f"{name}.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def feature_sets(cc: pd.DataFrame, covs: list[str]) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    sub, s_pfc, _ = build_model_hierarchy(cc, ana.PRIMARY_EVENT, covs, PANELS["protocol_v1"], proposed_features=[ana.FOCUS])
    _, s_otia, _ = build_model_hierarchy(cc, ana.PRIMARY_EVENT, covs, PANELS["protocol_v1"], proposed_features=[ana.V3_FOCUS])
    sets = {"M0": s_pfc["M0_ClinLinear"], "M1": s_pfc["M1_ClinLinNonlin"],
            "M2_pfc": s_pfc["M2_ClinLinProposed"], "M3_pfc": s_pfc["M3_FullCombined"],
            "M2_otia": s_otia["M2_ClinLinProposed"], "M3_otia": s_otia["M3_FullCombined"]}
    return sub, sets


# ---------------------------------------------------------------- C1
def comparable_pairs(t: np.ndarray, e: np.ndarray) -> int:
    ti, tj = t[:, None], t[None, :]
    return int((e.astype(bool)[:, None] & ((ti < tj) | ((ti == tj) & ~e.astype(bool)[None, :]))).sum())


def c1_within_fold(sub: pd.DataFrame, oof: dict[str, pd.DataFrame], saved: dict[str, pd.DataFrame]) -> pd.DataFrame:
    t = sub[ana.TIME_COL].to_numpy(float)
    e = sub[ana.PRIMARY_EVENT].to_numpy(bool)
    splits = list(StratifiedKFold(n_splits=5, shuffle=True, random_state=ana.SEED).split(sub, e.astype(int)))
    rows = []
    for key, o in oof.items():
        if not (o["subject_id"].astype(str).to_numpy() == sub["subject_id"].astype(str).to_numpy()).all():
            raise RuntimeError(f"{key}: OOF row order differs from the cohort")
        s = saved[key].set_index("model")
        for ext, base in (("M3_FullCombined", "M1_ClinLinNonlin"), ("M2_ClinLinProposed", "M0_ClinLinear")):
            fold_c = {m: [] for m in (ext, base)}
            for k, (_, te) in enumerate(splits):
                c_b = harrell_c_index(t[te], e[te], o[f"lp_{base}"].to_numpy()[te])
                c_e = harrell_c_index(t[te], e[te], o[f"lp_{ext}"].to_numpy()[te])
                fold_c[base].append(c_b)
                fold_c[ext].append(c_e)
                rows.append({"analysis": key, "model": ext, "vs": base, "fold": k + 1, "n": int(te.size),
                             "events": int(e[te].sum()), "pairs": comparable_pairs(t[te], e[te]),
                             "c_base": c_b, "c_ext": c_e, "delta_c": c_e - c_b})
            for m in (ext, base):
                if abs(float(np.mean(fold_c[m])) - float(s.loc[m, "c_index_fold_mean"])) > 1e-12:
                    raise RuntimeError(f"{key} {m}: reconstructed folds do not reproduce the saved fold-mean C")
    return pd.DataFrame(rows)


def c1_summary(f: pd.DataFrame, saved: dict[str, pd.DataFrame]) -> pd.DataFrame:
    out = []
    for (key, m, vs), g in f.groupby(["analysis", "model", "vs"]):
        w = g.pairs / g.pairs.sum()
        pooled = float(saved[key].set_index("model").loc[m, "delta_c"])
        pw = float((w * g.delta_c).sum())
        out.append({"analysis": key, "model": m, "vs": vs, "pooled_delta_c": pooled, "pair_weighted_delta_c": pw,
                    "mean_fold_delta_c": float(g.delta_c.mean()), "folds_delta_c_gt_0": int((g.delta_c > 0).sum()),
                    "consistent": bool(np.sign(pw) == np.sign(pooled) and pw < BENCHMARK)})
    return pd.DataFrame(out)


# ---------------------------------------------------------------- C2
def _c2_one(args):
    seed, sub, sets = args
    res, _ = evaluate_nested_cv_cox(sub, sets, time_col=ana.TIME_COL, event_col=ana.PRIMARY_EVENT,
                                    compare_pairs=PAIRS, n_splits=5, n_boot=0, seed=seed)
    res = res.set_index("model")
    row = {"seed": seed}
    for m in sets:
        row[f"c_{m}"] = float(res.loc[m, "c_index_pooled"])
        row[f"cfold_{m}"] = float(res.loc[m, "c_index_fold_mean"])
    for ext, base in PAIRS:
        row[f"dc_{ext}_vs_{base}"] = row[f"c_{ext}"] - row[f"c_{base}"]
        row[f"dcfold_{ext}_vs_{base}"] = row[f"cfold_{ext}"] - row[f"cfold_{base}"]
    return row


def c2_summary(r: pd.DataFrame) -> pd.DataFrame:
    out = []
    for ext, base in PAIRS:
        for kind in ("dc", "dcfold"):
            v = r[f"{kind}_{ext}_vs_{base}"]
            out.append({"comparison": f"{ext} vs {base}", "aggregation": "pooled" if kind == "dc" else "fold_mean",
                        "n_repeats": int(v.size), "median": float(v.median()), "q1": float(v.quantile(.25)),
                        "q3": float(v.quantile(.75)), "min": float(v.min()), "max": float(v.max()),
                        "frac_gt_0": float((v > 0).mean()), "n_ge_benchmark": int((v >= BENCHMARK).sum())})
    s = pd.DataFrame(out)
    s["consistent"] = (s.n_ge_benchmark == 0) & (s["median"] < BENCHMARK)
    return s


# ---------------------------------------------------------------- C3
def select_alpha_grouped(X, t, e, g, alphas, seed):
    k = 3
    splits = list(StratifiedGroupKFold(n_splits=k, shuffle=True, random_state=seed).split(X, e.astype(int), g))
    scores = np.zeros(len(alphas))
    for tr, _ in splits:
        pre = _make_preproc("median").fit(X[tr])
        Xa = pre.transform(X)
        for ai, a in enumerate(alphas):
            b = fit_cox_ridge(Xa[tr], t[tr], e[tr], alpha=a)
            scores[ai] += cox_partial_loglik(b, Xa, t, e)[0] - cox_partial_loglik(b, Xa[tr], t[tr], e[tr])[0]
    return float(alphas[int(np.argmax(scores))])


def grouped_nested_cv_c(df: pd.DataFrame, groups: np.ndarray, sets: dict[str, list[str]], seed: int = ana.SEED) -> dict[str, float]:
    t = df[ana.TIME_COL].to_numpy(float)
    e = df[ana.PRIMARY_EVENT].to_numpy(bool)
    outer = list(StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed).split(df, e.astype(int), groups))
    out = {}
    for name, cols in sets.items():
        X = df[cols].to_numpy(float)
        lp = np.empty(t.size)
        for f, (tr, te) in enumerate(outer):
            if e[tr].sum() < 2 or e[te].sum() < 1:
                raise ValueError("too few events in a fold")
            a = select_alpha_grouped(X[tr], t[tr], e[tr], groups[tr], DEFAULT_ALPHAS, seed + f)
            pre = _make_preproc("median").fit(X[tr])
            b = fit_cox_ridge(pre.transform(X[tr]), t[tr], e[tr], alpha=a)
            lp[te] = pre.transform(X[te]) @ b
        out[name] = harrell_c_index(t, e, lp)
    return out


def _c3_one(args):
    b, idx, sub, sets = args
    df = sub.iloc[idx].reset_index(drop=True)
    try:
        c = grouped_nested_cv_c(df, np.asarray(idx), sets)
    except (ValueError, RuntimeError) as exc:
        return {"replicate": b, "failed": True, "reason": str(exc)[:80]}
    row = {"replicate": b, "failed": False, **{f"c_{m}": v for m, v in c.items()}}
    for ext, base in PAIRS:
        row[f"dc_{ext}_vs_{base}"] = c[ext] - c[base]
    return row


def c3_summary(r: pd.DataFrame) -> pd.DataFrame:
    ok = r[~r.failed]
    out = []
    for ext, base in PAIRS:
        v = ok[f"dc_{ext}_vs_{base}"]
        lo, hi = np.percentile(v, [2.5, 97.5])
        out.append({"comparison": f"{ext} vs {base}", "n_ok": int(v.size), "n_failed": int(r.failed.sum()),
                    "median": float(v.median()), "pct_2.5": float(lo), "pct_97.5": float(hi),
                    "upper_below_benchmark": bool(hi < BENCHMARK),
                    "unreliable": bool(r.failed.mean() > 0.05)})
    return pd.DataFrame(out)


# ---------------------------------------------------------------- C4
def km_left(times: np.ndarray, events: np.ndarray, at: np.ndarray) -> np.ndarray:
    """Kaplan-Meier S(t-) (left limit) for the given event indicator, evaluated at `at`."""
    ut = np.unique(times)
    n_risk = np.array([(times >= u).sum() for u in ut], float)
    d = np.array([((times == u) & events).sum() for u in ut], float)
    s_after = np.cumprod(1 - d / n_risk)
    s_before = np.concatenate([[1.0], s_after[:-1]])
    pos = np.searchsorted(ut, at, side="left")
    res = np.ones(at.size)
    inside = pos < ut.size
    exact = inside & (ut[np.minimum(pos, ut.size - 1)] == at)
    res[exact] = s_before[pos[exact]]
    later = ~exact
    res[later] = np.where(pos[later] == 0, 1.0, s_after[np.maximum(pos[later] - 1, 0)])
    return res


def uno_c(t: np.ndarray, e: np.ndarray, lp: np.ndarray, tau: float = np.inf) -> float:
    e = e.astype(bool)
    G = km_left(t, ~e, t)
    w = np.where(e & (t < tau) & (G > 0), 1.0 / np.maximum(G, 1e-12) ** 2, 0.0)
    comp = (t[:, None] < t[None, :]) * w[:, None]
    di = lp[:, None] - lp[None, :]
    num = (comp * ((di > 0) + 0.5 * (di == 0))).sum()
    den = comp.sum()
    return float(num / den) if den > 0 else float("nan")


def c4_uno(oof: dict[str, pd.DataFrame]) -> pd.DataFrame:
    rows = []
    for key, o in oof.items():
        t = o["time_days"].to_numpy(float)
        e = o["event_death"].to_numpy(bool)
        c = {m[3:]: uno_c(t, e, o[m].to_numpy(float), TAU_UNO) for m in o.columns if m.startswith("lp_")}
        ev, ce = np.flatnonzero(e), np.flatnonzero(~e)
        for ext, base in (("M3_FullCombined", "M1_ClinLinNonlin"), ("M2_ClinLinProposed", "M0_ClinLinear")):
            rng = np.random.default_rng(ana.SEED)
            d = []
            for _ in range(N_BOOT_UNO):
                i = np.concatenate([rng.choice(ev, ev.size), rng.choice(ce, ce.size)])
                d.append(uno_c(t[i], e[i], o[f"lp_{ext}"].to_numpy()[i], TAU_UNO)
                         - uno_c(t[i], e[i], o[f"lp_{base}"].to_numpy()[i], TAU_UNO))
            lo, hi = np.nanpercentile(d, [2.5, 97.5])
            rows.append({"analysis": key, "model": ext, "vs": base, "tau_days": TAU_UNO, "uno_c_base": c[base],
                         "uno_c_ext": c[ext], "delta_uno_c": c[ext] - c[base], "ci_low": float(lo), "ci_high": float(hi),
                         "harrell_saved_delta_c": np.nan})
    return pd.DataFrame(rows)


def reverse_km_median(t: np.ndarray, e: np.ndarray) -> float:
    ut = np.unique(t)
    cens = ~e.astype(bool)
    s, last = 1.0, np.nan
    for u in ut:
        n = (t >= u).sum()
        s *= 1 - ((t == u) & cens).sum() / n
        if s <= 0.5:
            return float(u)
    return last


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--music-dir", type=Path, default=Path(os.environ.get("MUSIC_DIR", "/Volumes/KIOXIA/Datasets/music/1.0.1")))
    a = ap.parse_args()
    res = ROOT / "results"
    out_json = res / "music_r1_summary.json"
    if out_json.exists():
        raise FileExistsError(f"{out_json} exists; refusing to overwrite")
    sens = _load("run_music_alpha_sensitivity")
    frozen = sens.check_frozen_definition(DEFINITION, ROOT / "docs/frozen/music_r1_ek_analizler_tanim.sha256")
    man_p = ROOT / "data/derived/music/manifest.csv"
    pdir = ROOT / "data/derived/music/process"
    digests = {"manifest.csv": sens._check_digest(man_p, man_p.parent / "manifest.sha256")}
    for n in ("windows.csv", "subjects.csv", "qc.csv"):
        digests[n] = sens._check_digest(pdir / n, (pdir / n).with_suffix(".csv.sha256"))
    oof = {}
    for key in ("v2_pfc", "v3_otia"):
        p = ROOT / f"data/derived/music/oof/oof_{key}.csv"
        digests[p.name] = sens._check_digest(p, p.with_suffix(".csv.sha256"))
        oof[key] = pd.read_csv(p, dtype={"subject_id": str})
    man = pd.read_csv(man_p, dtype={"subject_id": str})
    qc = pd.read_csv(pdir / "qc.csv", dtype={"subject_id": str})
    subj = pd.read_csv(pdir / "subjects.csv", dtype={"subject_id": str})
    cc, covs = sens.complete_case_cohort(man, qc, subj, read_subject_outcomes(a.music_dir / "subject-info.csv"))
    sub, sets = feature_sets(cc, covs)
    saved = {"v2_pfc": pd.read_csv(res / "music_primary.csv"), "v3_otia": pd.read_csv(res / "music_v3_primary.csv")}
    t0 = time.time()

    f1 = c1_within_fold(sub, oof, saved)
    s1 = c1_summary(f1, saved)
    f1.to_csv(res / "music_r1_c1_folds.csv", index=False)
    s1.to_csv(res / "music_r1_c1_summary.csv", index=False)
    print(s1.round(4).to_string(index=False), flush=True)

    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        r2 = pd.DataFrame(list(ex.map(_c2_one, [(s, sub, sets) for s in REPEAT_SEEDS])))
    r2.to_csv(res / "music_r1_c2_repeats.csv", index=False)
    s2 = c2_summary(r2)
    s2.to_csv(res / "music_r1_c2_summary.csv", index=False)
    print(s2.round(4).to_string(index=False), flush=True)

    rng = np.random.default_rng(REFIT_SEED)
    idxs = [rng.integers(0, len(sub), len(sub)) for _ in range(N_BOOT_REFIT)]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        r3 = pd.DataFrame(list(ex.map(_c3_one, [(b, idxs[b], sub, sets) for b in range(N_BOOT_REFIT)])))
    r3.to_csv(res / "music_r1_c3_replicates.csv", index=False)
    s3 = c3_summary(r3)
    s3.to_csv(res / "music_r1_c3_summary.csv", index=False)
    print(s3.round(4).to_string(index=False), flush=True)

    s4 = c4_uno(oof)
    for i, r in s4.iterrows():
        s4.loc[i, "harrell_saved_delta_c"] = float(saved[r.analysis].set_index("model").loc[r.model, "delta_c"])
    s4.to_csv(res / "music_r1_c4_uno.csv", index=False)
    print(s4.round(4).to_string(index=False), flush=True)

    t = sub[ana.TIME_COL].to_numpy(float)
    e = sub[ana.PRIMARY_EVENT].to_numpy(bool)
    fu = {"n": int(len(sub)), "observed_median_days": float(np.median(t)), "reverse_km_median_days": reverse_km_median(t, e)}
    summary = {"definition": str(DEFINITION.relative_to(ROOT)), "definition_sha256": frozen,
               "type": "post hoc descriptive sensitivity analyses (reviewer R1)", "n": int(len(sub)),
               "n_events": int(e.sum()), "c1": s1.to_dict("records"), "c2": s2.to_dict("records"),
               "c3": s3.to_dict("records"), "c4": s4.to_dict("records"), "followup": fu,
               "run": {"finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                       "wall_sec": round(time.time() - t0, 1), "input_sha256": digests,
                       "script_sha256": _sha256(Path(__file__)), "python": sys.version.split()[0],
                       "repeat_seeds": list(REPEAT_SEEDS), "n_boot_refit": N_BOOT_REFIT, "refit_seed": REFIT_SEED,
                       "tau_uno": TAU_UNO, "n_boot_uno": N_BOOT_UNO}}
    out_json.write_text(json.dumps(summary, indent=2, default=float))
    print(json.dumps(fu, indent=2))


if __name__ == "__main__":
    main()
