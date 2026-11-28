"""Build the outcome-free processing manifest for the mimic4wdb x MIMIC-IV exploratory cohort.

Implements docs/mimic4wdb_kesif_plani.md (v1.0) section 4, steps 1-3 (time part) and flags step 4:

1. record hadm_id present in MIMIC-IV ``admissions``;
2. record overlaps an ICU stay of that admission (earliest overlapping stay); one record per
   subject (earliest record start);
3. record starts <= 24 h after ICU ``intime``; analysed span = [max(record start, intime),
   intime + 24 h] (the landmark). The "alive at landmark" part of step 3 needs the date of
   death and is therefore applied at the analysis stage, after blind signal processing;
4. AF/flutter and pacemaker/ICD diagnosis codes of the admission are stored as flags
   (``excl_af``, ``excl_device``) so that the pre-specified "no exclusion" sensitivity analysis
   can use the same processed signals.

Outcome columns (``hospital_expire_flag``, ``deathtime``, ``dod``) are never read, and the
manifest is checked to contain none of them. Only aggregate counts are printed (PhysioNet DUA:
no row-level MIMIC-IV data in the output of online services; plan section 8).

Usage:
    python -I scripts/build_mimic4wdb_manifest.py \
        --wfdb-root /Volumes/KIOXIA/Datasets/mimic4wdb/0.1.0 \
        --mimic-dir "/Volumes/KIOXIA/Datasets/mimic 4" \
        --out data/derived/mimic4wdb/manifest.csv
"""

from __future__ import annotations

import argparse
import hashlib
import re
from pathlib import Path

import pandas as pd
import wfdb

LANDMARK_H = 24.0
AF_CODES_9 = ("42731", "42732")
AF_PREFIX_10 = "I48"
DEVICE_CODES = {("V4501", 9), ("V4502", 9), ("Z950", 10), ("Z95810", 10)}
OUTCOME_COLUMNS = {"hospital_expire_flag", "deathtime", "dod", "death", "event", "outcome"}


def _mimic_file(mimic_dir: Path, rel: str) -> Path:
    """MIMIC-IV files are spread over 'physionet.org', 'physionet.org 2', 'physionet.org 3'."""
    for d in sorted(mimic_dir.glob("physionet.org*")):
        p = d / "files" / "mimiciv" / "3.1" / rel
        if p.exists():
            return p
    raise FileNotFoundError(rel)


def record_table(wfdb_root: Path) -> pd.DataFrame:
    """One row per waveform record from master headers (no signal samples are read)."""
    rows = []
    for sd in (wfdb_root / "RECORDS").read_text().split():
        for rec in (wfdb_root / sd / "RECORDS").read_text().split():
            prefix = wfdb_root / sd / rec
            hea = prefix.with_suffix(".hea").read_text()
            sid = re.search(r"#\s*subject_id\s+(\d+)", hea)
            hid = re.search(r"#\s*hadm_id\s+(\d+)", hea)
            h = wfdb.rdheader(str(prefix))
            start = pd.Timestamp.combine(h.base_date, h.base_time) if h.base_date else pd.NaT
            rows.append(
                {
                    "record_prefix": str(prefix),
                    "record": Path(rec).name,
                    "subject_id": int(sid.group(1)) if sid else None,
                    "hadm_id": int(hid.group(1)) if hid else None,
                    "record_start": start,
                    "record_end": start + pd.Timedelta(seconds=h.sig_len / h.fs),
                }
            )
    return pd.DataFrame(rows)


def build_manifest(wfdb_root: Path, mimic_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    flow = []
    rec = record_table(wfdb_root)
    flow.append({"step": "waveform_records", "n_records": len(rec), "n_subjects": rec.subject_id.nunique()})

    adm = pd.read_csv(_mimic_file(mimic_dir, "hosp/admissions.csv.gz"), usecols=["subject_id", "hadm_id"])
    d = rec.dropna(subset=["hadm_id"]).astype({"hadm_id": int}).merge(adm, on=["subject_id", "hadm_id"], how="inner")
    flow.append({"step": "1_hadm_in_admissions", "n_records": len(d), "n_subjects": d.subject_id.nunique()})

    icu = pd.read_csv(
        _mimic_file(mimic_dir, "icu/icustays.csv.gz"),
        usecols=["subject_id", "hadm_id", "stay_id", "first_careunit", "intime", "outtime"],
        parse_dates=["intime", "outtime"],
    )
    x = d.merge(icu, on=["subject_id", "hadm_id"], how="inner")
    x = x[(x.record_start < x.outtime) & (x.record_end > x.intime)]
    x = x.sort_values(["record", "intime"]).groupby("record", as_index=False).head(1)
    x = x.sort_values(["subject_id", "record_start"]).groupby("subject_id", as_index=False).head(1)
    flow.append({"step": "2_overlaps_icu_stay_one_per_subject", "n_records": len(x), "n_subjects": x.subject_id.nunique()})

    x = x.assign(
        landmark_time=x.intime + pd.Timedelta(hours=LANDMARK_H),
        lag_h=(x.record_start - x.intime).dt.total_seconds() / 3600.0,
    )
    x = x[x.lag_h <= LANDMARK_H]
    span_start = x[["record_start", "intime"]].max(axis=1)
    span_end = x[["record_end", "landmark_time"]].min(axis=1)
    x = x.assign(
        read_start_sec=(span_start - x.record_start).dt.total_seconds(),
        read_duration_sec=(span_end - span_start).dt.total_seconds(),
    )
    x = x[x.read_duration_sec > 0]
    flow.append({"step": "3_starts_within_24h_of_icu_intime", "n_records": len(x), "n_subjects": x.subject_id.nunique()})

    pat = pd.read_csv(
        _mimic_file(mimic_dir, "hosp/patients.csv.gz"), usecols=["subject_id", "gender", "anchor_age", "anchor_year"]
    )
    x = x.merge(pat, on="subject_id", how="left")
    x["age"] = x.anchor_age + (x.intime.dt.year - x.anchor_year)  # age at ICU admission (shifted years)
    x["sex"] = x.gender.map({"M": "M", "F": "F"})

    dx = pd.read_csv(_mimic_file(mimic_dir, "hosp/diagnoses_icd.csv.gz"), usecols=["hadm_id", "icd_code", "icd_version"])
    dx = dx[dx.hadm_id.isin(set(x.hadm_id))]
    code = dx.icd_code.astype(str).str.strip()
    is_af = ((dx.icd_version == 9) & code.isin(AF_CODES_9)) | ((dx.icd_version == 10) & code.str.startswith(AF_PREFIX_10))
    is_dev = pd.Series([(c, v) in DEVICE_CODES for c, v in zip(code, dx.icd_version)], index=dx.index)
    x["excl_af"] = x.hadm_id.isin(set(dx.hadm_id[is_af])).astype(int)
    x["excl_device"] = x.hadm_id.isin(set(dx.hadm_id[is_dev])).astype(int)
    flow.append(
        {
            "step": "4_flag_af_or_device (not removed)",
            "n_records": len(x),
            "n_subjects": x.subject_id.nunique(),
            "n_flag_af": int(x.excl_af.sum()),
            "n_flag_device": int(x.excl_device.sum()),
            "n_without_flags": int(((x.excl_af == 0) & (x.excl_device == 0)).sum()),
        }
    )

    out = pd.DataFrame(
        {
            "subject_id": x.subject_id.astype(str),
            "record_prefix": x.record_prefix,
            "dataset": "mimic4wdb",
            "group": "icu",
            "annotator": "",
            "ecg_channel": "II",
            "read_start_sec": x.read_start_sec.round(3),
            "read_duration_sec": x.read_duration_sec.round(3),
            "hadm_id": x.hadm_id,
            "stay_id": x.stay_id,
            "first_careunit": x.first_careunit,
            "record_start": x.record_start,
            "icu_intime": x.intime,
            "landmark_time": x.landmark_time,
            "lag_h": x.lag_h.round(3),
            "age": x.age,
            "sex": x.sex,
            "excl_af": x.excl_af,
            "excl_device": x.excl_device,
        }
    ).sort_values("subject_id")
    leaked = OUTCOME_COLUMNS & {c.lower() for c in out.columns}
    if leaked:
        raise RuntimeError(f"Outcome columns in processing manifest: {sorted(leaked)}")
    return out.reset_index(drop=True), pd.DataFrame(flow)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--wfdb-root", type=Path, required=True)
    ap.add_argument("--mimic-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    manifest, flow = build_manifest(args.wfdb_root, args.mimic_dir)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    if args.out.exists():
        raise FileExistsError(f"{args.out} exists; refusing to overwrite a frozen manifest")
    manifest.to_csv(args.out, index=False)
    digest = hashlib.sha256(args.out.read_bytes()).hexdigest()
    args.out.with_suffix(".csv.sha256").write_text(f"{digest}  {args.out.name}\n")
    flow_path = args.out.with_name("manifest_flow.csv")
    flow.to_csv(flow_path, index=False)

    # Aggregate output only.
    print(flow.to_string(index=False))
    print(f"read span (h): median {manifest.read_duration_sec.median() / 3600:.1f}, "
          f"min {manifest.read_duration_sec.min() / 3600:.2f}, max {manifest.read_duration_sec.max() / 3600:.1f}")
    print(f"span >= 2 x 15 min: {(manifest.read_duration_sec >= 1800).sum()} / {len(manifest)}")
    print(f"lag <= 6 h: {(manifest.lag_h <= 6).sum()}; age median {manifest.age.median():.0f}; "
          f"female {int((manifest.sex == 'F').sum())}")
    print(f"wrote {args.out} (sha256 {digest[:12]}...) and {flow_path}")


if __name__ == "__main__":
    main()
