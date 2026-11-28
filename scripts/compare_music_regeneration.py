"""Compare MUSIC outputs regenerated in a clean checkout with the saved outputs (definition C6,
docs/music_r3_ek_analizler_tanim.md). Read-only for both directories.

Classes per file: identical (byte-for-byte); equal within 1e-12 (numeric cells within tolerance, other cells equal);
schema superset (shared equal within 1e-12) (row count matches, the regenerated file only adds columns, every saved
column is present in the saved order, and all shared columns match within 1e-12; a missing column or a changed column
order is "different"); run metadata only (JSON differing only in timing, path or timestamp keys); run metadata and
digests only (JSON whose every numeric and text value matches, but recorded SHA-256 digests differ, e.g. script or
output digests; the digest keys are listed); different (max absolute numeric difference and differing keys reported);
missing (saved but not regenerated) or extra. Every JSON key is compared; the scan never stops at the first difference.

Usage: python scripts/compare_music_regeneration.py SAVED_RESULTS_DIR REGENERATED_RESULTS_DIR OUT_CSV [--prefix music_]
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

TOL = 1e-12
RUN_KEYS = {"finished_utc", "started_utc", "wall_sec", "elapsed_sec", "runtime_sec", "platform", "hostname", "cwd",
            "music_dir", "path", "output_dir", "created_utc", "timestamp"}


def _flatten(x, prefix=""):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from _flatten(v, f"{prefix}.{k}" if prefix else str(k))
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from _flatten(v, f"{prefix}[{i}]")
    else:
        yield prefix, x


def compare_csv(a: Path, b: Path) -> tuple[str, float, str]:
    da, db = pd.read_csv(a), pd.read_csv(b)
    sa, sb = set(da.columns), set(db.columns)
    if len(da) != len(db) or not (sa <= sb or sb <= sa):
        return "different", np.nan, f"shape/columns differ: {da.shape} vs {db.shape}"
    shared = [c for c in da.columns if c in sb]
    worst, note = 0.0, ""
    for c in shared:
        x, y = da[c], db[c]
        if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
            xa, ya = x.to_numpy(float), y.to_numpy(float)
            both_nan = np.isnan(xa) & np.isnan(ya)
            if (np.isnan(xa) != np.isnan(ya)).any():
                return "different", np.nan, f"NaN pattern differs in {c}"
            d = np.abs(xa - ya)[~both_nan]
            if d.size and d.max() > worst:
                worst, note = float(d.max()), c
        elif not x.fillna("<NA>").astype(str).equals(y.fillna("<NA>").astype(str)):
            return "different", np.nan, f"text differs in {c}"
    if list(da.columns) != list(db.columns):
        added = [c for c in db.columns if c not in sa]
        removed = [c for c in da.columns if c not in sb]
        order_kept = [c for c in db.columns if c in sa] == list(da.columns)
        # Superset only when the regenerated file adds columns and keeps every saved column in the saved order;
        # a missing column or a changed column order is a difference, never a pass.
        if removed:
            return "different", worst, f"missing regenerated columns: {removed}"
        if not order_kept:
            return "different", worst, "column order differs"
        if worst <= TOL:
            return "schema superset (shared equal within 1e-12)", worst, f"extra regenerated columns: {added}"
        return "different", worst, f"extra regenerated columns: {added}; max diff in {note}"
    return ("equal within 1e-12" if worst <= TOL else "different"), worst, note


def _is_digest_key(k: str) -> bool:
    """Key inside a recorded SHA-256 digest (script, module, definition, input or output digests)."""
    return re.search(r"(?:^|\.)\w*sha256(?:\.|\[|$)", k) is not None


def _same(x, y) -> bool:
    return x == y or (isinstance(x, float) and isinstance(y, float) and np.isnan(x) and np.isnan(y))


def compare_json(a: Path, b: Path) -> tuple[str, float, str]:
    """Scan every key (never stop at the first difference) and keep numeric, text, digest and run-metadata differences
    apart, so that a numeric difference is never hidden behind a changed digest."""
    fa, fb = dict(_flatten(json.loads(a.read_text()))), dict(_flatten(json.loads(b.read_text())))
    missing, extra = sorted(set(fa) - set(fb)), sorted(set(fb) - set(fa))
    worst, worst_key, text, digests, run_only = 0.0, "", [], [], []
    for k in sorted(set(fa) & set(fb)):
        x, y = fa[k], fb[k]
        if _same(x, y):
            continue
        if _is_digest_key(k):
            digests.append(k)
            continue
        leaf = k.split(".")[-1].split("[")[0]
        if leaf in RUN_KEYS:
            run_only.append(leaf)
            continue
        if (isinstance(x, (int, float)) and isinstance(y, (int, float))
                and not isinstance(x, bool) and not isinstance(y, bool)):
            if np.isnan(float(x)) or np.isnan(float(y)):  # NaN on one side only (both-NaN handled by _same)
                text.append(k)
                continue
            d = abs(float(x) - float(y))
            if d > worst:
                worst, worst_key = d, k
            continue
        text.append(k)
    notes = []
    if missing or extra:
        notes.append(f"keys only in saved: {missing[:5]}; only in regenerated: {extra[:5]}")
    if worst > TOL:
        notes.append(f"max numeric diff in {worst_key}")
    if text:
        notes.append(f"non-numeric values differ: {text[:5]}" + (f" (+{len(text) - 5} more)" if len(text) > 5 else ""))
    if notes:
        if digests:
            notes.append(f"{len(digests)} digest keys also differ")
        return "different", worst, "; ".join(notes)
    if digests:
        return ("run metadata and digests only", worst,
                f"digests: {sorted(set(_digest_name(k) for k in digests))}; run keys: {sorted(set(run_only))}")
    if run_only:
        return "run metadata only", worst, ",".join(sorted(set(run_only)))
    return "equal within 1e-12", worst, ""


def _digest_name(k: str) -> str:
    """Short label of a digest key: the *sha256 component plus what follows it (e.g. outputs_sha256.results/x.csv)."""
    m = re.search(r"(?:^|\.)(\w*sha256(?:[.\[].*)?)$", k)
    return m.group(1) if m else k


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("saved")
    ap.add_argument("regenerated")
    ap.add_argument("out_csv")
    ap.add_argument("--prefix", default="music_")
    a = ap.parse_args()
    sv, rg = Path(a.saved), Path(a.regenerated)
    names = sorted({p.name for p in sv.glob(f"{a.prefix}*") if p.is_file()} | {p.name for p in rg.glob(f"{a.prefix}*") if p.is_file()})
    rows = []
    for n in names:
        p, q = sv / n, rg / n
        if not q.exists():
            rows.append({"file": n, "class": "missing (not regenerated)", "max_abs_diff": np.nan, "note": ""})
            continue
        if not p.exists():
            rows.append({"file": n, "class": "extra (regenerated only)", "max_abs_diff": np.nan, "note": ""})
            continue
        if p.read_bytes() == q.read_bytes():
            rows.append({"file": n, "class": "identical", "max_abs_diff": 0.0, "note": ""})
            continue
        if n.endswith(".csv"):
            c, d, note = compare_csv(p, q)
        elif n.endswith(".json"):
            c, d, note = compare_json(p, q)
        else:
            c, d, note = "different", np.nan, "binary/text differs"
        rows.append({"file": n, "class": c, "max_abs_diff": d, "note": note})
    out = pd.DataFrame(rows)
    out.to_csv(a.out_csv, index=False)
    pd.set_option("display.width", 220)
    print(out.to_string(index=False))
    print(out["class"].value_counts().to_string())


if __name__ == "__main__":
    main()
