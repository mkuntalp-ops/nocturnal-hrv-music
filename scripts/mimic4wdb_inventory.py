"""Header-only inventory of mimic4wdb v0.1.0 (no signal values, no outcomes).

Usage: python -I scripts/mimic4wdb_inventory.py <mimic4wdb/0.1.0> <out.csv>
"""
import sys, pathlib, datetime as dt
import pandas as pd, wfdb
root = pathlib.Path(sys.argv[1]); out = pathlib.Path(sys.argv[2])
rows = []
for sd in (root / "RECORDS").read_text().split():
    for rec in (root / sd / "RECORDS").read_text().split():
        p = root / sd / rec
        h = wfdb.rdheader(str(p), rd_segments=True)
        start = dt.datetime.combine(h.base_date, h.base_time) if h.base_date else None
        dur_s = h.sig_len / h.fs
        ecg_s = 0.0; ecg_fs = set(); names = set()
        for seg in h.segments:
            if seg is None: continue
            names |= set(seg.sig_name)
            if "II" in seg.sig_name:
                i = seg.sig_name.index("II")
                ecg_s += seg.sig_len / seg.fs
                ecg_fs.add(round(seg.fs * seg.samps_per_frame[i], 3))
        rows.append(dict(subject_id=int(sd.strip("/").split("/")[-1][1:]), record=rec, start=start,
                         dur_h=dur_s/3600, ecgII_h=ecg_s/3600, ecg_fs=";".join(map(str, sorted(ecg_fs))),
                         n_seg=len(h.segments), signals=";".join(sorted(names))))
df = pd.DataFrame(rows); df.to_csv(out, index=False)
print(df[["dur_h","ecgII_h"]].describe().round(2).to_string())
print("ecg_fs values:", df["ecg_fs"].value_counts().to_dict())
print("records:", len(df), "subjects:", df.subject_id.nunique())
from collections import Counter
c = Counter(s for x in df.signals for s in x.split(";")); print("signal prevalence:", {k:v for k,v in c.most_common(15)})
