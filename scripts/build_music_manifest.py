"""Build the outcome-free MUSIC manifest (protocol v2, sections 5-7).

The outcome columns of subject-info.csv are never loaded (``read_subject_info_without_outcomes``).
Writes ``<out-dir>/manifest.csv`` and ``<out-dir>/manifest.sha256`` and refuses to overwrite.
Prints aggregate counts only.

Usage:
  python scripts/build_music_manifest.py --music-dir /Volumes/KIOXIA/Datasets/music/1.0.1 \
      --out-dir data/derived/music
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import wfdb

from hrv_dynamics.music_protocol import (
    CORE_COVARIATES,
    LEADS,
    NTPROBNP_COVARIATE,
    OUTCOME_COLS,
    derive_covariates,
    night_window,
    read_subject_info_without_outcomes,
    record_prefix_for_id,
)


def build_manifest(music_dir: Path) -> pd.DataFrame:
    info = read_subject_info_without_outcomes(music_dir / "subject-info.csv")
    d = derive_covariates(info)
    prefixes, rec_sec, has_rec = [], [], []
    for sid in d["subject_id"]:
        p = record_prefix_for_id(music_dir, sid)
        ok = p.with_suffix(".hea").is_file() and p.with_suffix(".dat").is_file()
        has_rec.append(ok)
        prefixes.append(str(p))
        if ok:
            h = wfdb.rdheader(str(p))
            rec_sec.append(float(h.sig_len) / float(h.fs))
        else:
            rec_sec.append(float("nan"))
    d["record_prefix"] = prefixes
    d["has_record"] = has_rec
    d["record_sec"] = rec_sec
    starts, durs = zip(*(night_window(o, r) for o, r in zip(d["holter_onset_sec"], d["record_sec"])))
    d["read_start_sec"] = list(starts)
    d["read_duration_sec"] = list(durs)
    d["dataset"] = "music"
    d["group"] = "chf"
    d["annotator"] = ""
    d["ecg_channel"] = LEADS
    if any(c in d.columns for c in OUTCOME_COLS):
        raise RuntimeError("Outcome column in manifest")
    return d


def eligibility_counts(d: pd.DataFrame) -> list[dict]:
    steps = [("all_subjects", np.ones(len(d), bool))]
    m = (d["holter_available"] == 1) & d["has_record"]
    steps.append(("holter_available_and_record_present", m.to_numpy()))
    m = m & (d["excl_rhythm"] == 0)
    steps.append(("sinus_holter_rhythm", m.to_numpy()))
    m = m & (d["excl_device"] == 0)
    steps.append(("no_pacemaker_crt_unknown_device", m.to_numpy()))
    m = m & (d["read_duration_sec"] > 0)
    steps.append(("night_span_in_recording", m.to_numpy()))
    return [{"step": s, "n": int(x.sum())} for s, x in steps]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--music-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, default=Path("data/derived/music"))
    args = ap.parse_args()
    out = args.out_dir / "manifest.csv"
    if out.exists():
        raise SystemExit(f"{out} exists; refusing to overwrite a frozen manifest")
    d = build_manifest(args.music_dir)
    flow = eligibility_counts(d)
    elig = d[(d["holter_available"] == 1) & d["has_record"] & (d["excl_rhythm"] == 0) & (d["excl_device"] == 0)]
    miss = {c: float(elig[c].isna().mean()) for c in (*CORE_COVARIATES, NTPROBNP_COVARIATE)}
    args.out_dir.mkdir(parents=True, exist_ok=True)
    d.to_csv(out, index=False)
    digest = hashlib.sha256(out.read_bytes()).hexdigest()
    (args.out_dir / "manifest.sha256").write_text(f"{digest}  manifest.csv\n")
    summary = {"n_rows": int(len(d)), "flow": flow, "covariate_missing_frac_after_rhythm_device": miss,
               "n_no_onset": int(d["holter_onset_sec"].isna().sum()),
               "lead_order": LEADS, "manifest_sha256": digest}
    (args.out_dir / "manifest_build.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
