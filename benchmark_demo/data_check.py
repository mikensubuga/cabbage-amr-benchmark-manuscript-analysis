"""Check that the demo data in data/ are present and intact (size and MD5, against data_manifest.tsv)."""
import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
bad = []
rows = [l.rstrip("\n").split("\t") for l in open(HERE / "data_manifest.tsv")][1:]
for path, size, md5 in rows:
    p = HERE / path
    if not p.exists():
        bad.append(f"missing: {path}"); continue
    h = hashlib.md5()
    with open(p, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    if p.stat().st_size != int(size) or h.hexdigest() != md5:
        bad.append(f"differs: {path}")
print(f"demo data: {len(rows)} files, {len(rows) - len(bad)} ok" + ("" if not bad else "\n  " + "\n  ".join(bad)))
sys.exit(1 if bad else 0)
