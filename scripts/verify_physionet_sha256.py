"""Verify a PhysioNet download against its SHA256SUMS.txt (single-space format; `shasum -c` rejects it).

Usage: python -I scripts/verify_physionet_sha256.py <dataset version dir> <report.txt>
"""
import hashlib, sys, pathlib
root = pathlib.Path(sys.argv[1]); out = pathlib.Path(sys.argv[2])
ok, bad, missing = 0, [], []
for line in (root / "SHA256SUMS.txt").read_text().splitlines():
    if not line.strip():
        continue
    h, rel = line.split(maxsplit=1)
    p = root / rel
    if not p.is_file():
        missing.append(rel); continue
    d = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            d.update(chunk)
    (ok := ok + 1) if d.hexdigest() == h else bad.append(rel)
out.write_text("\n".join([f"MISSING {r}" for r in missing] + [f"BAD {r}" for r in bad]))
print(f"listed={ok+len(bad)+len(missing)} ok={ok} bad={len(bad)} missing={len(missing)}")
