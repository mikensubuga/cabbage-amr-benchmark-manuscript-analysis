"""Storyline C — robustness to unseen lineages is a property of
representation x model.

C1  Matched generalisation gap per cohort x configuration:
        gap = F1m(random CV) - F1m(lineage-aware CV), same (representation, model).
    Summaries by rep x model, by species, by mechanism.
C2  Lineage-only baseline ("how much of the phenotype is predictable from
    lineage alone?"): on the stored random-CV folds, each test isolate gets
    the resistance prevalence of its cluster in the training folds (unseen
    cluster -> training prevalence); R if >= 0.5. Its F1-macro is the
    lineage-shortcut ceiling for that cohort. Also Cramer's V (cluster x phenotype).
C3  Model selection on random CV: pick the best (rep, model) by random F1m and
    report its lineage F1m vs the best achievable under lineage CV.
Outputs: tables/C_*.tsv (mixed models in R/C_mixed_model.R)
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import f1_score

ROOT = Path(__file__).resolve().parents[1]
DER, TAB = ROOT / "data" / "derived", ROOT / "tables"
ML = ["lightgbm", "random_forest", "sgd_log_loss", "kover"]


def lineage_only_baseline():
    pr = pd.read_parquet(DER / "predictions_long.parquet",
                         filters=[("model", "==", "resfinder"), ("representation", "==", "unitigs"), ("cv_strategy", "==", "random")],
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
        for f in g.fold.unique():
            te = (g.fold == f).to_numpy()
            tr = g[~te]
            prev = tr.groupby("cluster").y_true.mean()
            p = g.loc[te, "cluster"].map(prev)
            seen[te] = p.notna().to_numpy()
            y_hat[te] = p.fillna(tr.y_true.mean()).to_numpy()
        yp = (y_hat >= 0.5).astype(int)
        out.append(dict(species=sp, antibiotic=ab, lineage_only_f1m=f1_score(g.y_true, yp, average="macro"),
                        share_test_in_seen_cluster=seen.mean()))
    return pd.DataFrame(out)


def main():
    cells = pd.read_parquet(DER / "analysis_cells.parquet")
    cov = pd.read_csv(DER / "cohort_covariates.tsv", sep="\t")
    w = cells.pivot_table(index=["species", "antibiotic", "representation", "model"], columns="cv_strategy",
                          values="f1_macro").reset_index()
    w["gap"] = w["random"] - w["lineage_aware"]
    base = lineage_only_baseline()
    w = w.merge(cov, on=["species", "antibiotic"]).merge(base, on=["species", "antibiotic"])
    w.to_csv(TAB / "C_matched_gaps.tsv", sep="\t", index=False)
    base.merge(cov, on=["species", "antibiotic"]).to_csv(TAB / "C_lineage_only_baseline.tsv", sep="\t", index=False)

    pd.set_option("display.width", 250, "display.max_rows", 200)
    ml = w[w.model.isin(ML)]
    print("=== C1 median matched gap: model x representation ===")
    print(ml.pivot_table(index="model", columns="representation", values="gap", aggfunc="median").round(3))
    print("ResFinder median gap:", round(w[w.model == "resfinder"].gap.median(), 4),
          "| AMRrules (Ng):", round(w[w.model == "amrrules"].gap.median(), 4))
    print("\n=== share of cohorts with gap > 0.05, model x rep ===")
    print(ml.assign(big=ml.gap > 0.05).pivot_table(index="model", columns="representation", values="big", aggfunc="mean").round(2))
    print("\n=== LightGBM median gap by species x rep ===")
    print(ml[ml.model == "lightgbm"].pivot_table(index="species", columns="representation", values="gap", aggfunc="median").round(3))
    print("\n=== LightGBM median gap by mech x rep ===")
    print(ml[ml.model == "lightgbm"].pivot_table(index="mechanism", columns="representation", values="gap", aggfunc="median").round(3))

    print("\n=== C2 lineage-only baseline (random CV folds) ===")
    b = base.merge(cov, on=["species", "antibiotic"])
    print(b.groupby("species")[["lineage_only_f1m", "cramers_v", "share_test_in_seen_cluster", "n_clusters"]].median().round(3))
    from scipy.stats import spearmanr
    for (m, r), g in ml[ml.model.isin(["lightgbm", "random_forest"])].groupby(["model", "representation"]):
        rho, p = spearmanr(g.lineage_only_f1m, g.gap)
        rho2, p2 = spearmanr(g[g.species != "Mycobacterium_tuberculosis"].lineage_only_f1m, g[g.species != "Mycobacterium_tuberculosis"].gap)
        print(f"  rho(lineage-only F1m, gap) {m:14s} {r:9s}: {rho:+.2f} (p={p:.1e}); excl. Mtb {rho2:+.2f} (p={p2:.1e})")

    # C3 selection under random CV
    sel = ml.loc[ml.groupby(["species", "antibiotic"])["random"].idxmax()]
    orc = ml.groupby(["species", "antibiotic"])["lineage_aware"].max().rename("oracle_lineage")
    sel = sel.set_index(["species", "antibiotic"]).join(orc).reset_index()
    sel["selection_loss"] = sel.oracle_lineage - sel.lineage_aware
    sel.to_csv(TAB / "C_selection_under_random_cv.tsv", sep="\t", index=False)
    print("\n=== C3 config chosen by random CV ===")
    print(sel.groupby(["model", "representation"]).size().rename("n_cohorts_selected").to_string())
    print("selection loss under lineage CV: median %.4f, mean %.4f, share >0.02: %.2f, share >0.05: %.2f" % (
        sel.selection_loss.median(), sel.selection_loss.mean(), (sel.selection_loss > 0.02).mean(), (sel.selection_loss > 0.05).mean()))
    print(sel.groupby("species").selection_loss.agg(["median", "mean", lambda x: (x > 0.02).mean()]).round(3))


if __name__ == "__main__":
    main()
