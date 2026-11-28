"""Aggregate feasibility counts for a mimic4wdb x MIMIC-IV exploratory cohort (no HRV computed).

Prints aggregate counts ONLY (no row-level MIMIC-IV data), per the PhysioNet DUA guidance on
online services. Run 2026-11-24; output recorded in docs/mimic4wdb_kesif_plani.md section 3.

Usage: python -I scripts/mimic4wdb_feasibility_counts.py <mimic4wdb/0.1.0> <"mimic 4" dir> <inventory_headers.csv>
"""
import sys, pathlib, re
import pandas as pd
wroot = pathlib.Path(sys.argv[1]); m = pathlib.Path(sys.argv[2]); inv = pd.read_csv(sys.argv[3], parse_dates=["start"])
def f(name):
    for d in ("physionet.org", "physionet.org 2", "physionet.org 3"):
        p = m / d / "files/mimiciv/3.1" / name
        if p.exists(): return p
    raise FileNotFoundError(name)
hadm = {}
for sd in (wroot / "RECORDS").read_text().split():
    for rec in (wroot / sd / "RECORDS").read_text().split():
        txt = (wroot / sd / (rec + ".hea")).read_text()
        mm = re.search(r"# hadm_id (\d+)", txt); hadm[rec.strip('/').split('/')[-1]] = int(mm.group(1)) if mm else None
inv["record"] = inv["record"].astype(str).str.strip("/").str.split("/").str[-1]
inv["hadm_id"] = inv["record"].map(hadm)
adm = pd.read_csv(f("hosp/admissions.csv.gz"), parse_dates=["admittime", "dischtime", "deathtime"])
pat = pd.read_csv(f("hosp/patients.csv.gz"), parse_dates=["dod"])
icu = pd.read_csv(f("icu/icustays.csv.gz"), parse_dates=["intime", "outtime"])
print("records with hadm_id in header:", inv.hadm_id.notna().sum(), "/", len(inv))
d = inv.merge(adm[["hadm_id", "subject_id", "admittime", "dischtime", "hospital_expire_flag"]], on=["hadm_id", "subject_id"], how="inner")
print("records whose hadm_id is in admissions v3.1:", len(d), "subjects:", d.subject_id.nunique())
d["end"] = d["start"] + pd.to_timedelta(d["dur_h"], unit="h")
# ICU stay overlapping the record within the same admission (first such stay)
x = d.merge(icu[["hadm_id", "stay_id", "intime", "outtime", "first_careunit"]], on="hadm_id", how="left")
x = x[(x.start < x.outtime) & (x.end > x.intime)].sort_values("intime").groupby("record").head(1)
print("records overlapping an ICU stay of that admission:", len(x), "subjects:", x.subject_id.nunique())
x["lag_h"] = (x.start - x.intime).dt.total_seconds() / 3600
print("record start minus ICU intime (h):", x.lag_h.describe().round(1).to_dict())
for lim in (24, 48):
    w = x[(x.lag_h <= lim)]
    # ECG II hours available within first `lim` h of ICU stay (approximate: overlap of record span with [intime, intime+lim])
    ov = (pd.concat([w.end, w.intime + pd.Timedelta(hours=lim)], axis=1).min(axis=1) - pd.concat([w.start, w.intime], axis=1).max(axis=1)).dt.total_seconds() / 3600
    print(f"start <= {lim}h after ICU admission: n={len(w)}, record span overlapping first {lim}h >= 1h: n={(ov >= 1).sum()}")
x = x.merge(pat[["subject_id", "anchor_age", "dod"]], on="subject_id")
x = x.sort_values("start").groupby("subject_id").head(1)  # one record per subject (earliest)
x["death_30d_icu"] = (x.dod.notna() & ((x.dod - x.intime.dt.normalize()).dt.days <= 30)).astype(int)
x["death_1y_icu"] = (x.dod.notna() & ((x.dod - x.intime.dt.normalize()).dt.days <= 365)).astype(int)
e24 = x[x.lag_h <= 24]
for name, s in (("all linked subjects", x), ("start <= 24h after ICU intime", e24)):
    print(f"{name}: n={len(s)}, in-hospital deaths={int(s.hospital_expire_flag.sum())}, 30d deaths={int(s.death_30d_icu.sum())}, 1y deaths={int(s.death_1y_icu.sum())}, age median={s.anchor_age.median()}")
print("first_careunit:", x.first_careunit.value_counts().to_dict())
