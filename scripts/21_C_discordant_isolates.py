"""Storyline C2b — direct shortcut test on random CV.

An isolate is *lineage-discordant* if its phenotype disagrees with the
lineage-only prediction (the resistance prevalence of its cluster in the
training folds, same folds as the models). A model that relies on lineage
shortcuts should be accurate on lineage-concordant isolates but fail on
discordant ones. For each cohort x configuration (random CV) we report
accuracy on concordant vs discordant isolates, and the sensitivity for
resistant isolates that sit in mostly-susceptible lineages.

"Match" = the representation can encode the causal determinant for the
mechanism: acquired -> gene_pa / gene_cn / unitigs; mutational -> variants /
unitigs; mixed -> unitigs only (both types needed). Everything else = mismatch.
Output: tables/C_discordant_accuracy.tsv
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DER, TAB = ROOT / "data" / "derived", ROOT / "tables"
MATCH = {"acquired": {"gene_pa", "gene_cn", "unitigs"}, "mutational": {"variants", "unitigs"}, "mixed": {"unitigs"}}

pr = pd.read_parquet(DER / "predictions_long.parquet", filters=[("cv_strategy", "==", "random")],
                     columns=["species", "antibiotic", "representation", "model", "sample_id", "fold", "y_true", "y_pred"])
for c in ["species", "antibiotic", "representation", "model", "sample_id"]:
    pr[c] = pr[c].astype(str)
pr = pr[pr.model.isin(["lightgbm", "random_forest", "sgd_log_loss", "kover"])]
cl = pd.read_parquet(DER / "isolate_clusters.parquet")
ref = pr[(pr.model == "lightgbm") & (pr.representation == "unitigs")][["species", "antibiotic", "sample_id", "fold", "y_true"]]
ref = ref.merge(cl, on=["species", "antibiotic", "sample_id"])
lin = []
for (sp, ab), g in ref.groupby(["species", "antibiotic"]):
    yl = np.empty(len(g))
    for f in g.fold.unique():
        te = (g.fold == f).to_numpy()
        tr = g[~te]
        yl[te] = g.loc[te, "cluster"].map(tr.groupby("cluster").y_true.mean()).fillna(tr.y_true.mean()).to_numpy()
    lin.append(g.assign(y_lineage=(yl >= 0.5).astype(int))[["species", "antibiotic", "sample_id", "y_lineage"]])
lin = pd.concat(lin)
d = pr.merge(lin, on=["species", "antibiotic", "sample_id"])
d["discordant"] = d.y_true != d.y_lineage
d["correct"] = d.y_true == d.y_pred
out = d.groupby(["species", "antibiotic", "representation", "model", "discordant"]).agg(
    n=("correct", "size"), acc=("correct", "mean")).reset_index()
out = out.pivot_table(index=["species", "antibiotic", "representation", "model"], columns="discordant",
                      values=["acc", "n"]).reset_index()
out.columns = ["species", "antibiotic", "representation", "model", "acc_concordant", "acc_discordant", "n_concordant", "n_discordant"]
cov = pd.read_csv(DER / "cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "mechanism"]]
out = out.merge(cov)
out["match"] = [r in MATCH[m] for r, m in zip(out.representation, out.mechanism)]
out.to_csv(TAB / "C_discordant_accuracy.tsv", sep="\t", index=False)

pd.set_option("display.width", 250)
x = out[(out.model == "lightgbm") & (out.n_discordant >= 10)]
print("cohorts with >=10 discordant isolates:", x[["species", "antibiotic"]].drop_duplicates().shape[0])
print("\nLightGBM median accuracy on lineage-DISCORDANT isolates (random CV), mech x rep:")
print(x.pivot_table(index="mechanism", columns="representation", values="acc_discordant", aggfunc="median").round(3))
print("\n... and on lineage-CONCORDANT isolates:")
print(x.pivot_table(index="mechanism", columns="representation", values="acc_concordant", aggfunc="median").round(3))
print("\nmedian discordant accuracy, match vs mismatch, by model:")
print(out[out.n_discordant >= 10].pivot_table(index="model", columns="match", values="acc_discordant", aggfunc="median").round(3))
print("\nshare of isolates that are lineage-discordant, by species:")
print(d[(d.model == "lightgbm") & (d.representation == "unitigs")].groupby("species").discordant.mean().round(3))
