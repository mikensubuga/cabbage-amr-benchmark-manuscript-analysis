"""Check that every input file listed in DATA_MANIFEST.tsv is present and intact (size and MD5).

    python3 scripts/check_data.py           check all inputs
    python3 scripts/check_data.py --quick   sizes only (seconds instead of about a minute)

Exit status 1 if anything is missing or differs; the large files come from the data archive (see README).
"""
import hashlib
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    quick = "--quick" in sys.argv
    man = pd.read_csv(ROOT / "DATA_MANIFEST.tsv", sep="\t")
    missing, changed = [], []
    for r in man.itertuples():
        p = ROOT / r.path
        if not p.exists():
            missing.append(r.path)
        elif p.stat().st_size != r.bytes or (not quick and md5(p) != r.md5):
            changed.append(r.path)
    print(f"{len(man)} input files, {man.bytes.sum() / 1e9:.2f} GB: "
          f"{len(man) - len(missing) - len(changed)} ok, {len(missing)} missing, {len(changed)} differ")
    for label, items in (("missing", missing), ("differs", changed)):
        for p in items[:20]:
            print(f"  {label}: {p}")
        if len(items) > 20:
            print(f"  ... {len(items) - 20} more {label}")
    sys.exit(1 if missing or changed else 0)


if __name__ == "__main__":
    main()
