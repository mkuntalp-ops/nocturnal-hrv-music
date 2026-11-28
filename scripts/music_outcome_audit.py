"""Outcome coding audit for the MUSIC analyses (hakem R1.8): raw exit/cause codes -> outcome cells -> events,
at each cohort stage, plus a reconstruction of the invalid first v2 run (blank exit read as missing).

Aggregate output only: results/music_outcome_audit.csv, results/music_outcome_audit_reconciliation.csv.
Usage: python scripts/music_outcome_audit.py [--music-dir /path/to/music/1.0.1]
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path

import pandas as pd

from hrv_dynamics import music_analysis as ana
from hrv_dynamics.music_protocol import ID_COL, EXIT_COL, CAUSE_COL, read_subject_outcomes, derive_music_outcomes

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--music-dir", type=Path, default=Path(os.environ.get("MUSIC_DIR", "/Volumes/KIOXIA/Datasets/music/1.0.1")))
    ap.add_argument("--manifest", type=Path, default=ROOT / "data/derived/music/manifest.csv")
    ap.add_argument("--process-dir", type=Path, default=ROOT / "data/derived/music/process")
    ap.add_argument("--results-dir", type=Path, default=ROOT / "results")
    a = ap.parse_args()
    out_audit = a.results_dir / "music_outcome_audit.csv"
    out_rec = a.results_dir / "music_outcome_audit_reconciliation.csv"
    if out_audit.exists() or out_rec.exists():
        raise FileExistsError("outcome-audit outputs already exist; refusing to overwrite")
    man = pd.read_csv(a.manifest, dtype={"subject_id": str})
    qc = pd.read_csv(a.process_dir / "qc.csv", dtype={"subject_id": str})
    subj = pd.read_csv(a.process_dir / "subjects.csv", dtype={"subject_id": str})
    raw = read_subject_outcomes(a.music_dir / "subject-info.csv")
    raw = raw.assign(subject_id=raw[ID_COL].astype(str).str.strip(),
                     exit_raw=raw[EXIT_COL].fillna("blank").astype(str).str.strip(),
                     cause_raw=raw[CAUSE_COL].fillna("blank").astype(str).str.strip())
    out = derive_music_outcomes(raw.drop(columns=["subject_id", "exit_raw", "cause_raw"]))
    full = raw[["subject_id", "exit_raw", "cause_raw"]].merge(out, on="subject_id", validate="one_to_one")
    cohort, _ = ana.outcome_free_cohort(man, qc, subj, extra_features=(ana.V3_FOCUS,))
    d, _ = ana.merge_outcomes(cohort, raw.drop(columns=["subject_id", "exit_raw", "cause_raw"]))
    cc, _ = ana.complete_case(d, list(ana.ntprobnp_rule(cohort)["m0_covariates"]), extra_features=(ana.V3_FOCUS,))
    stages = {"1_all_992": full, "2_min2windows_563": full[full.subject_id.isin(cohort.subject_id)],
              "3_complete_case_508": full[full.subject_id.isin(cc.subject_id)]}
    rows = []
    for st, g in stages.items():
        t = g.groupby(["exit_raw", "cause_raw", "cause_cell"]).agg(
            n=("subject_id", "size"), event_death=("event_death", "sum"), event_death_or_tx=("event_death_or_tx", "sum"),
            event_cardiac=("event_cardiac", "sum")).reset_index()
        t.insert(0, "stage", st)
        rows.append(t)
    a.results_dir.mkdir(parents=True, exist_ok=True)
    audit = pd.concat(rows, ignore_index=True)
    audit.to_csv(out_audit, index=False)

    rec = []
    for st, g in stages.items():
        rec.append({"stage": st, "n": len(g), "deaths": int(g.event_death.sum()), "death_or_tx": int(g.event_death_or_tx.sum()),
                    "cardiac_deaths": int(g.event_cardiac.sum()), "exit_blank_survivor": int((g.exit_raw == "blank").sum()),
                    "lost_to_followup": int((g.exit_raw == "1").sum()), "transplant": int((g.exit_raw == "2").sum())})
    # Invalid first run: blank exit treated as missing outcome -> only non-blank exits remain.
    inv = stages["2_min2windows_563"]
    inv = inv[inv.exit_raw != "blank"]
    inv_cc = inv[inv.subject_id.isin(cc.subject_id)]
    rec.append({"stage": "invalid_run_consistent_outcome", "n": len(inv), "deaths": int(inv.event_death.sum()),
                "death_or_tx": int(inv.event_death_or_tx.sum()), "cardiac_deaths": int(inv.event_cardiac.sum()),
                "exit_blank_survivor": 0, "lost_to_followup": int((inv.exit_raw == "1").sum()), "transplant": int((inv.exit_raw == "2").sum())})
    rec.append({"stage": "invalid_run_complete_case", "n": len(inv_cc), "deaths": int(inv_cc.event_death.sum()),
                "death_or_tx": int(inv_cc.event_death_or_tx.sum()), "cardiac_deaths": int(inv_cc.event_cardiac.sum()),
                "exit_blank_survivor": 0, "lost_to_followup": int((inv_cc.exit_raw == "1").sum()), "transplant": int((inv_cc.exit_raw == "2").sum())})
    r = pd.DataFrame(rec)
    r.to_csv(out_rec, index=False)
    print(r.to_string(index=False))
    print(audit.to_string(index=False))


if __name__ == "__main__":
    main()
