"""Copy every manuscript figure to figures/ under its manuscript number, e.g.
figures/Supplementary_Fig_9_Training_without_borderline_isolates.png.

The R scripts write to build/<folder>/<stem>.png|.svg|.pdf (folders are named by content, so they survive
renumbering); R/figure_numbering.tsv is the single place where number <-> folder is recorded. Fig. 1 is a drawing
(data/Fig1_study_design.png), not generated. Fails if a figure in the numbering table has no file.
"""
from pathlib import Path
import re
import shutil
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
OUT = ROOT / "figures"
num = pd.read_csv(ROOT / "R/figure_numbering.tsv", sep="\t")

OUT.mkdir(exist_ok=True)
lines, missing = ["# Manuscript figures (written by scripts/export_numbered_figures.py; do not edit)", ""], []
for r in num.itertuples():
    slug = re.sub(r"[^A-Za-z0-9]+", "_", r.title).strip("_")[:70]
    prefix = f"Fig_{r.number}" if r.kind == "main" else f"Supplementary_Fig_{r.number}"
    src_dir = ROOT / r.folder if r.folder == "data" else BUILD / r.folder
    copied = []
    for ext in ("png", "svg", "pdf"):
        src = src_dir / f"{r.stem}.{ext}"
        if src.exists():
            shutil.copy2(src, OUT / f"{prefix}_{slug}.{ext}")
            copied.append(ext)
    if not copied:
        missing.append(f"{prefix}: no file at {src_dir.relative_to(ROOT)}/{r.stem}.*")
    lines.append(f"- {prefix}: {r.title} [{', '.join(copied) or 'MISSING'}]")
(OUT / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
print("\n".join(lines[2:]))
if missing:
    print("\nMissing:\n  " + "\n  ".join(missing))
    sys.exit(1)
