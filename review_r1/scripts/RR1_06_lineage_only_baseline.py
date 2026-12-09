"""RR1_06: lineage-only baseline under both CV schemes (review round 1, point M2). Copy of
lineage_only_baseline() in scripts/20_C_lineage_gap.py, run on the random folds (reproduction check: median 0.642, IQR
0.539-0.727, tables/C_lineage_only_baseline.tsv) and on the strain-grouped folds.
Predictor: each test isolate gets the resistance prevalence of its strain (cluster) in the training folds; a strain absent
from training gets the training prevalence (the prior); resistant if >= 0.5. F1-macro pooled over folds, as in the original;
the fold-mean F1-macro is also given.
Reads data/derived/predictions_long.parquet and isolate_clusters.parquet (read-only). Writes only review_r1/tables/.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import f1_score

W = Path(__file__).resolve().parents[2]
DER, OUT = W / "data" / "derived", W / "review_r1" / "tables"
SOURCE = {"random": ("resfinder", "unitigs"),          # as in the original script (fold assignment only)
          "lineage_aware": ("lightgbm", "unitigs")}   # folds are shared across models and representations


def baseline(cv):
    model, rep = SOURCE[cv]
    pr = pd.read_parquet(DER / "predictions_long.parquet",
                         filters=[("model", "==", model), ("representation", "==", rep), ("cv_strategy", "==", cv)],
                         columns=["species", "antibiotic", "sample_id", "fold", "y_true"])
    for c in ["species", "antibiotic", "sample_id"]:
        pr[c] = pr[c].astype(str)
    cl = pd.read_parquet(DER / "isolate_clusters.parquet")
    d = pr.merge(cl, on=["species", "antibiotic", "sample_id"], how="left")
    assert d.cluster.notna().all()
    out = []
    for (sp, ab), g in d.groupby(["species", "antibiotic"]):
        y_hat = np.empty(len(g))
        seen = np.empty(len(g), bool)
        fold_f1 = []
        for f in g.fold.unique():
            te = (g.fold == f).to_numpy()
            tr = g[~te]
            prev = tr.groupby("cluster").y_true.mean()
            p = g.loc[te, "cluster"].map(prev)
            seen[te] = p.notna().to_numpy()
            y_hat[te] = p.fillna(tr.y_true.mean()).to_numpy()
            fold_f1.append(f1_score(g.y_true[te], (y_hat[te] >= 0.5).astype(int), average="macro", zero_division=0))
        yp = (y_hat >= 0.5).astype(int)
        out.append(dict(cv_strategy=cv, species=sp, antibiotic=ab, n=len(g),
                        lineage_only_f1m=f1_score(g.y_true, yp, average="macro", zero_division=0),
                        lineage_only_f1m_fold_mean=float(np.mean(fold_f1)),
                        share_test_in_seen_cluster=seen.mean(),
                        majority_share=max(g.y_true.mean(), 1 - g.y_true.mean())))
    return pd.DataFrame(out)


def main():
    res = pd.concat([baseline("random"), baseline("lineage_aware")])
    res["prior_only_f1m_analytic"] = res.majority_share / (1 + res.majority_share)
    res.to_csv(OUT / "RR1_06_lineage_only_baseline.tsv", sep="\t", index=False)
    s = res.groupby("cv_strategy").agg(
        cohorts=("antibiotic", "size"),
        median_pooled=("lineage_only_f1m", "median"),
        q25=("lineage_only_f1m", lambda x: x.quantile(.25)), q75=("lineage_only_f1m", lambda x: x.quantile(.75)),
        median_fold_mean=("lineage_only_f1m_fold_mean", "median"),
        median_share_seen=("share_test_in_seen_cluster", "median"),
        median_analytic_prior=("prior_only_f1m_analytic", "median")).reset_index()
    s.to_csv(OUT / "RR1_06_lineage_only_summary.tsv", sep="\t", index=False)
    print(s.round(3).to_string(index=False))
    old = pd.read_csv(W / "tables" / "C_lineage_only_baseline.tsv", sep="\t")
    m = res[res.cv_strategy == "random"].merge(old[["species", "antibiotic", "lineage_only_f1m"]], on=["species", "antibiotic"], suffixes=("", "_published"))
    print("random CV, max |new - published| per cohort:", float((m.lineage_only_f1m - m.lineage_only_f1m_published).abs().max()))


if __name__ == "__main__":
    main()
