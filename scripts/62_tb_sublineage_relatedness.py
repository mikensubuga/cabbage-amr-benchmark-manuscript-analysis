#!/usr/bin/env python
"""How closely related are held-out M. tuberculosis groups to the training folds? (DR comment, 2026-11-02)

M. tuberculosis strains are fastlin sublineage calls at the deepest level reported (118 groups). fastlin labels form a
hierarchy (4.6.1 and 4.6.2 share the parent 4.6), and neighbouring sublineages can differ by only tens of SNPs. For
every test isolate in the benchmark's stored strain-grouped folds, this finds the training group sharing the deepest
common ancestor with it.

Outputs:
  tables/TB_sublineage_relatedness.tsv   per cohort: share of test isolates by depth of the deepest shared ancestor,
                                         and the share with a sibling or parent/child sublineage in training
  tables/TB_grouping_fold_balance.tsv    fold balance per cohort if TB had been grouped at the main lineage, at the
                                         second level (e.g. 4.6) or at the deepest sublineage (used)

Inputs: data/fastlin_cluster_map.tsv (Cluster, Lineage, N_samples; written by fastlin_to_clusters.py on the server),
        data/derived/isolate_clusters.parquet, data/derived/predictions_long.parquet.
The fold-balance table re-splits with StratifiedGroupKFold(5, shuffle, seed 0), not the benchmark's seeds; fold sizes
are driven by group sizes, so it illustrates each grouping rather than reproducing the benchmark folds.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold

ROOT = Path(__file__).resolve().parents[1]
MAP = ROOT / "data/fastlin_cluster_map.tsv"
TAB = ROOT / "tables"
SP = "Mycobacterium_tuberculosis"


def parts(lab):
    return None if lab == "unassigned" else lab.split(".")


def shared_depth(a, b):
    n = 0
    for u, v in zip(a, b):
        if u != v:
            break
        n += 1
    return n


def main():
    m = pd.read_csv(MAP, sep="\t", dtype={"Lineage": str})
    cl = pd.read_parquet(ROOT / "data/derived/isolate_clusters.parquet")
    cl = cl[cl.species == SP].drop_duplicates("sample_id").assign(Cluster=lambda d: d.cluster.astype(int))
    lab = cl.merge(m[["Cluster", "Lineage"]], on="Cluster", how="left")[["sample_id", "Lineage"]]
    assert lab.Lineage.notna().all(), "isolate without a fastlin label"
    lab["main"] = lab.Lineage.str.split(".").str[0]
    lab["lvl2"] = lab.Lineage.where(lab.Lineage == "unassigned", lab.Lineage.str.split(".").str[:2].str.join("."))

    # ---- relatedness in the benchmark's own strain-grouped folds ----
    folds = pd.read_parquet(ROOT / "data/derived/predictions_long.parquet",
                            columns=["antibiotic", "sample_id", "fold"],
                            filters=[("species", "==", SP), ("cv_strategy", "==", "lineage_aware"),
                                     ("model", "==", "lightgbm"), ("representation", "==", "unitigs")])
    d = folds.merge(lab, on="sample_id")
    rows = []
    for ab, g in d.groupby("antibiotic"):
        for k, te in g.groupby("fold"):
            train = [parts(t) for t in set(g.loc[g.fold != k, "Lineage"]) if t != "unassigned"]
            for L, n in te.Lineage.value_counts().items():
                tp = parts(L)
                if tp is None:
                    continue
                c = max([shared_depth(tp, q) for q in train] or [0])
                rows.append(dict(antibiotic=ab, fold=k, depth=len(tp), shared=c, n=n,
                                 sibling_or_parent=c >= max(len(tp) - 1, 1)))
    r = pd.DataFrame(rows)
    per = (r.groupby("antibiotic")
             .apply(lambda x: pd.Series({
                 "test_isolates": x.n.sum(),
                 "pct_sibling_or_parent_in_training": 100 * x.loc[x.sibling_or_parent, "n"].sum() / x.n.sum(),
                 **{f"pct_shared_level_{lv}": 100 * x.loc[x.shared == lv, "n"].sum() / x.n.sum() for lv in range(5)}}))
             .reset_index())
    tot = r.n.sum()
    pooled = {"antibiotic": "ALL (pooled)", "test_isolates": tot,
              "pct_sibling_or_parent_in_training": 100 * r.loc[r.sibling_or_parent, "n"].sum() / tot,
              **{f"pct_shared_level_{lv}": 100 * r.loc[r.shared == lv, "n"].sum() / tot for lv in range(5)}}
    per = pd.concat([per, pd.DataFrame([pooled])], ignore_index=True).round(1)
    per.to_csv(TAB / "TB_sublineage_relatedness.tsv", sep="\t", index=False)

    # ---- fold balance under three groupings ----
    y = (pd.read_parquet(ROOT / "data/derived/predictions_long.parquet",
                         columns=["antibiotic", "sample_id", "y_true"],
                         filters=[("species", "==", SP), ("model", "==", "resfinder"), ("cv_strategy", "==", "random")])
           .drop_duplicates(["antibiotic", "sample_id"]).merge(lab, on="sample_id"))
    bal = []
    for ab, g in y.groupby("antibiotic"):
        for scheme, col in [("main lineage", "main"), ("second level", "lvl2"), ("deepest sublineage (used)", "Lineage")]:
            grp = g[col].astype(str).values
            yy = g.y_true.values
            k = min(5, len(set(grp)))
            sizes, one = [], 0
            for _, te in StratifiedGroupKFold(n_splits=k, shuffle=True, random_state=0).split(np.zeros(len(g)), yy, grp):
                sizes.append(len(te) / len(g))
                one += len(set(yy[te])) < 2
            bal.append(dict(antibiotic=ab, grouping=scheme, groups=len(set(grp)), folds=k,
                            largest_fold=max(sizes), smallest_fold=min(sizes), one_class_folds=one))
    pd.DataFrame(bal).round(3).to_csv(TAB / "TB_grouping_fold_balance.tsv", sep="\t", index=False)

    print(f"test isolates: {tot:,}")
    print(f"with a sibling or parent/child sublineage in training: {pooled['pct_sibling_or_parent_in_training']:.1f}%")
    print("per cohort: median {:.0f}% (range {:.0f}-{:.0f}%)".format(
        *per.iloc[:-1].pct_sibling_or_parent_in_training.agg(["median", "min", "max"])))
    for lv, name in enumerate(["different main lineage", "main lineage", "2nd level", "3rd level", "4th level"]):
        print(f"   deepest shared ancestor at {name:22s} {pooled[f'pct_shared_level_{lv}']:5.1f}%")
    b = pd.DataFrame(bal)
    print(b.groupby("grouping", sort=False).agg(median_groups=("groups", "median"),
                                                median_largest=("largest_fold", "median"),
                                                median_smallest=("smallest_fold", "median"),
                                                one_class_folds=("one_class_folds", "sum")).round(3).to_string())


if __name__ == "__main__":
    main()
