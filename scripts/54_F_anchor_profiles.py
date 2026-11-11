"""Error-by-MIC-position profiles under four labels, for the R6 robustness figure (panel a).
Common set: isolate-drug pairs with a binary benchmark label, reported phenotype, CLSI-2025 and EUCAST-2025
re-interpretation, and an informative MIC position. All four are placed on the SAME MIC position (relative to our
estimated breakpoint, as in Fig. 6), so only the label used to score the predictions differs.
Predictions: LightGBM-unitigs, random CV (trained on the benchmark label).
Output: tables/F_robust_anchor_profiles.tsv (+ within-cohort MH OR near-breakpoint per label)"""
from pathlib import Path
import sys
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent)); from stats_utils import mh_full
ROOT = Path(__file__).resolve().parents[1]
d = pd.read_parquet(ROOT / "data/derived/isolate_label_sources.parquet")
d = d[d.k.notna() & d.y.isin([0, 1]) & d.rep.isin([0, 1]) & d.clsi.isin([0, 1]) & d.eucast.isin([0, 1])].copy()
d["k"] = d.k.clip(-4, 5); d["near"] = d.k.isin([0, 1])
LAB = {"y": "Benchmark label, data-derived breakpoint", "rep": "Source-reported phenotype",
       "clsi": "CLSI 2025 re-interpretation", "eucast": "EUCAST 2025 re-interpretation"}
out, ors = [], []
for col, name in LAB.items():
    d["err"] = d.y_pred_rnd != d[col]
    out.append(d.groupby("k").agg(n=("err", "size"), lgbm_error=("err", "mean")).reset_index().assign(anchor=name))
    t = []
    for _, g in d.groupby(["species", "antibiotic"]):
        a = (g.near & g.err).sum(); b = (g.near & ~g.err).sum(); c = (~g.near & g.err).sum(); e = (~g.near & ~g.err).sum()
        if (a + b) and (c + e) and (a + c) and (b + e): t.append(np.array([[a, b], [c, e]], float))
    o, lo, hi, p, _ = mh_full(t); ors.append(dict(anchor=name, mh_or=o, lo=lo, hi=hi, p=p, cohorts=len(t), common_set_pairs=len(d), common_set_cohorts=d[["species", "antibiotic"]].drop_duplicates().shape[0]))
t = pd.concat(out)[["anchor", "k", "n", "lgbm_error"]]
t.to_csv(ROOT / "tables/F_robust_anchor_profiles.tsv", sep="\t", index=False)
pd.DataFrame(ors).to_csv(ROOT / "tables/F_robust_anchor_or.tsv", sep="\t", index=False)
print(f"common set: {len(d):,} isolate-drug pairs, {d[['species', 'antibiotic']].drop_duplicates().shape[0]} cohorts")
print(t.pivot_table(index="k", columns="anchor", values="lgbm_error").round(3)); print(pd.DataFrame(ors).round(3))
