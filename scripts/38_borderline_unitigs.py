"""Q7: training without borderline-MIC isolates, LightGBM with UNITIGS (server run, tiers 1-2: six species, E. coli pending).

Same design and outcomes as the gene copy-number pilot (pilot/borderline_training/scripts/03_summarise.py):
  A = release LightGBM-unitigs model (all training isolates; predictions_long), C = clear-MIC training isolates only,
  D = random training isolates with an MIC, size-matched to C (one draw per fold on the server; the pilot used three).
  Included cohorts: every fold's C training set has >= 20 resistant and >= 20 susceptible isolates (sensitivity: 100).
  Per cohort, model and test group, predictions are POOLED over folds; A is restricted to the same folds as C and D.
  Outcomes: F1-macro on clear test isolates (main), share of borderline test isolates misclassified, F1-macro on no-MIC
  test isolates. Paired cohort differences C-D, C-A, D-A: median with bootstrap 95% CI (10,000 resamples of cohorts),
  IQR, Wilcoxon signed-rank P, share better / worse by > 0.02. Both CV schemes.
  Comparison with the gene copy-number pilot on the same cohorts (random and lineage-aware pilot summaries).
Inputs: data/external/borderline_unitigs_out/borderline_unitigs_results/{random,lineage_aware}/<species>__<drug>/fold*_{C,D}.parquet/.json
        handover/outgoing/borderline_unitigs/isolate_groups.tsv.gz; data/derived/predictions_long.parquet
Outputs: tables/BU_by_cohort.tsv, tables/BU_paired.tsv, tables/BU_vs_gene_cn.tsv
"""
from pathlib import Path
import glob
import json
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import f1_score

ROOT = Path(__file__).resolve().parents[1]
SRV = ROOT / "data/external/borderline_unitigs_out/borderline_unitigs_results"
PILOT = ROOT / "pilot/borderline_training/results"
rng = np.random.default_rng(20261019)
cov = pd.read_csv(ROOT / "data/derived/cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "mechanism"]]
groups = pd.read_csv(ROOT / "handover/outgoing/borderline_unitigs/isolate_groups.tsv.gz", sep="\t", dtype={"sample_id": str})


def metrics(t, p, group):
    out = dict(n=len(t), error=float(np.mean(t != p)))
    if group == "borderline":
        out.update(error_R=float(np.mean(p[t == 1] == 0)) if (t == 1).any() else np.nan,
                   error_S=float(np.mean(p[t == 0] == 1)) if (t == 0).any() else np.nan)
    if (t == 1).any() and (t == 0).any():
        out.update(f1_macro=f1_score(t, p, average="macro"))
    return out


def boot_ci(x, B=10000):
    x = np.asarray(x); idx = rng.integers(0, len(x), (B, len(x)))
    return np.quantile(np.median(x[idx], axis=1), [0.025, 0.975])


per_all, sizes = [], []
for cv in ["random", "lineage_aware"]:
    parts = []
    for f in glob.glob(str(SRV / cv / "*" / "fold*_[CD].parquet")):
        sp, ab = Path(f).parent.name.split("__", 1)
        x = pd.read_parquet(f); x["species"], x["antibiotic"] = sp, ab; parts.append(x)
        j = json.load(open(f.replace(".parquet", ".json")))
        sizes.append(dict(cv=cv, species=sp, antibiotic=ab, fold=j["fold"], arm=j["arm"], n_train=j["n_train"], n_train_R=j["n_train_R"]))
    d = pd.concat(parts, ignore_index=True)
    a = pd.read_parquet(ROOT / "data/derived/predictions_long.parquet", columns=["species", "antibiotic", "sample_id", "fold", "y_true", "y_pred", "model", "representation", "cv_strategy"],
                        filters=[("model", "==", "lightgbm"), ("representation", "==", "unitigs"), ("cv_strategy", "==", cv)])
    a = a.merge(d[["species", "antibiotic", "fold"]].drop_duplicates(), on=["species", "antibiotic", "fold"])   # same folds as C/D
    a = a.merge(groups[["species", "antibiotic", "sample_id", "group"]], on=["species", "antibiotic", "sample_id"], how="left")
    a["group"] = a.group.fillna("no_mic"); a["arm"] = "A"
    d = pd.concat([d[["species", "antibiotic", "sample_id", "fold", "y_true", "y_pred", "group", "arm"]],
                   a[["species", "antibiotic", "sample_id", "fold", "y_true", "y_pred", "group", "arm"]]], ignore_index=True)
    for (sp, ab, grp, arm), g in d.groupby(["species", "antibiotic", "group", "arm"]):
        per_all.append(dict(cv=cv, species=sp, antibiotic=ab, group=grp, model=arm, **metrics(g.y_true.to_numpy(), g.y_pred.to_numpy().astype(int), grp)))
per = pd.DataFrame(per_all).merge(cov, on=["species", "antibiotic"], how="left")
sz = pd.DataFrame(sizes)
cs = sz[sz.arm == "C"].assign(C_S=lambda x: x.n_train - x.n_train_R).groupby(["cv", "species", "antibiotic"]).agg(C_R=("n_train_R", "min"), C_S=("C_S", "min")).reset_index()
per = per.merge(cs, on=["cv", "species", "antibiotic"])
per.to_csv(ROOT / "tables/BU_by_cohort.tsv", sep="\t", index=False)

rows = []
outcomes = [("clear", "f1_macro"), ("borderline", "error"), ("borderline", "error_R"), ("borderline", "error_S"), ("no_mic", "f1_macro")]
for mpc in [20, 100]:
    for cv in ["random", "lineage_aware"]:
        p = per[(per.cv == cv) & (per.C_R >= mpc) & (per.C_S >= mpc)]
        for grp, met in outcomes:
            w = p[p.group == grp].pivot_table(index=["species", "antibiotic", "mechanism"], columns="model", values=met).reset_index()
            for a_, b_ in [("C", "D"), ("C", "A"), ("D", "A")]:
                x = (w[a_] - w[b_]).dropna()
                if len(x) < 5:
                    continue
                lo, hi = boot_ci(x)
                err = met.startswith("error")
                rows.append(dict(min_per_class=mpc, cv=cv, test_group=grp, metric=met, comparison=f"{a_} - {b_}", cohorts=len(x),
                                 median=x.median(), ci_lo=lo, ci_hi=hi, q25=x.quantile(.25), q75=x.quantile(.75),
                                 p_wilcoxon=stats.wilcoxon(x[x != 0]).pvalue if (x != 0).sum() > 0 else np.nan,
                                 share_better=((x < -0.02) if err else (x > 0.02)).mean(), share_worse=((x > 0.02) if err else (x < -0.02)).mean(),
                                 median_first=w[a_].median(), median_second=w[b_].median()))
paired = pd.DataFrame(rows)
paired.to_csv(ROOT / "tables/BU_paired.tsv", sep="\t", index=False)

# gene copy-number pilot on the same cohorts (random and lineage-aware)
cmp = []
for cv, suf in [("random", ""), ("lineage_aware", "_lineage_aware")]:
    f = PILOT / f"summary_by_cohort_min20{suf}.tsv"
    if not f.exists():
        continue
    g = pd.read_csv(f, sep="\t"); u = per[(per.cv == cv) & (per.C_R >= 20) & (per.C_S >= 20)]
    for grp, met in [("clear", "f1_macro"), ("borderline", "error")]:
        wg = g[g.group == grp].pivot_table(index=["species", "antibiotic"], columns="model", values=met)
        wu = u[u.group == grp].pivot_table(index=["species", "antibiotic"], columns="model", values=met)
        both = wg.index.intersection(wu.index)
        for a_, b_ in [("C", "D"), ("C", "A")]:
            xg, xu = (wg.loc[both, a_] - wg.loc[both, b_]).dropna(), (wu.loc[both, a_] - wu.loc[both, b_]).dropna()
            cmp.append(dict(cv=cv, test_group=grp, metric=met, comparison=f"{a_} - {b_}", cohorts=len(both),
                            gene_cn_median=xg.median(), unitigs_median=xu.median(),
                            gene_cn_first=wg.loc[both, a_].median(), unitigs_first=wu.loc[both, a_].median()))
pd.DataFrame(cmp).to_csv(ROOT / "tables/BU_vs_gene_cn.tsv", sep="\t", index=False)

pd.set_option("display.width", 250, "display.max_rows", 200)
print("cohorts included (>=20 per class in every C):", per[(per.C_R >= 20) & (per.C_S >= 20)].groupby("cv")[["species", "antibiotic"]].apply(lambda x: len(x.drop_duplicates())).to_dict())
show = paired[(paired.min_per_class == 20)][["cv", "test_group", "metric", "comparison", "cohorts", "median", "ci_lo", "ci_hi", "p_wilcoxon", "share_better", "share_worse", "median_first", "median_second"]]
print(show.round(4).to_string(index=False))
print("\n=== vs gene copy-number pilot, same cohorts ==="); print(pd.DataFrame(cmp).round(4).to_string(index=False))
