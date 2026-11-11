"""Q3c: are "methods-limited" misses (resistant, ResFinder call for the drug, missed by the model) explained by how many
training examples of the determinant the model saw? For each resistant isolate with a ResFinder call, "training support" =
number of resistant isolates with a ResFinder call in the training folds of that isolate's lineage-aware test fold (i.e.
in the other four folds). LightGBM, unitigs and gene copy number, lineage-aware and random CV; ResFinder-covered cohorts.
Note: support counts any ResFinder call for the drug, not the same gene, so it is an upper bound on gene-specific support.
Outputs: tables/KA_training_support_by_isolate.tsv (lineage-aware), tables/KA_training_support_summary.tsv
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
pl = pd.read_parquet(ROOT / "data/derived/predictions_long.parquet",
                     columns=["species", "antibiotic", "sample_id", "fold", "y_true", "y_pred", "model", "representation", "cv_strategy"],
                     filters=[("model", "in", ["lightgbm", "resfinder"])])
rf = pl[pl.model == "resfinder"].groupby(["species", "antibiotic", "sample_id"]).y_pred.max().rename("call").reset_index()
cov = pd.read_csv(ROOT / "tables/B_ml_vs_resfinder_by_cohort.tsv", sep="\t").query("coverage_class == 'covered'")[["species", "antibiotic"]].drop_duplicates()
out, rows = [], []
for (rep, cv), g in pl[pl.model == "lightgbm"].groupby(["representation", "cv_strategy"]):
    if rep not in ("unitigs", "gene_cn"):
        continue
    g = g.drop_duplicates(["species", "antibiotic", "sample_id"]).merge(cov).merge(rf, how="left")
    g["call"] = g.call.fillna(0).astype(int)
    g["Rc"] = ((g.y_true == 1) & (g.call == 1)).astype(int)
    tot = g.groupby(["species", "antibiotic"]).Rc.transform("sum")
    infold = g.groupby(["species", "antibiotic", "fold"]).Rc.transform("sum")
    g["support"] = tot - infold
    x = g[g.Rc == 1].copy()
    x["missed"] = (x.y_pred == 0).astype(int)
    x["representation"], x["cv"] = rep, cv
    x["support_bin"] = pd.cut(x.support, [-1, 0, 10, 30, 100, np.inf], labels=["0", "1-10", "11-30", "31-100", ">100"])
    if cv == "lineage_aware":
        out.append(x[["species", "antibiotic", "representation", "sample_id", "fold", "support", "missed"]])
    s = x.groupby("support_bin", observed=True).agg(isolates=("missed", "size"), missed=("missed", "sum"), miss_rate=("missed", "mean")).reset_index()
    s["share_of_misses"] = s.missed / s.missed.sum()
    s["representation"], s["cv"] = rep, cv
    rows.append(s)
    # how concentrated: share of all R-with-call isolates sitting in the cohort's single largest fold
S = pd.concat(rows)
S.to_csv(ROOT / "tables/KA_training_support_summary.tsv", sep="\t", index=False)
I = pd.concat(out); I.to_csv(ROOT / "tables/KA_training_support_by_isolate.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(S.round(3).to_string(index=False))
for rep, g in I.groupby("representation"):
    m = g[g.missed == 1]
    print(f"\n{rep}, lineage-aware: {len(m)} methods-limited misses in {m.groupby(['species','antibiotic']).ngroups} cohorts; "
          f"median training support of missed {m.support.median():.0f} vs called {g[g.missed == 0].support.median():.0f}; "
          f"misses with <= 10 training examples: {(m.support <= 10).mean():.0%}")
