"""Storyline B — machine learning versus curated catalogues (release v2).

Primary ML comparator (pre-specified): LightGBM on unitigs (the most robust
representation across resistance categories). Sensitivity: LightGBM best
representation per cohort; best of all 16 ML configurations.

B1  Catalogue coverage per cohort (from metadata/resfinder_drug_map_v2.tsv):
      covered  = ResFinder has a phenotype for the drug (exact, name fix or
                 surrogate) AND calls resistance in at least one isolate
      silent   = ResFinder has the drug but never calls resistance
      absent   = no ResFinder phenotype for the drug
B2  Covered cohorts: per-cohort D = F1m(ML) - F1m(ResFinder), both CVs;
    isolate-level McNemar (BH); sensitivity/specificity decomposition.
B3  Random -> lineage shift (Hu et al. replication): share of cohorts where
    ResFinder is within 0.01 of, or better than, ML; matched drops.
B4  Complementarity (random CV): ResFinder OR ML, ResFinder AND ML.
AMRrules (N. gonorrhoeae only) is reported separately and never pooled.
Outputs: tables/B_*.tsv
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import f1_score

ROOT = Path(__file__).resolve().parents[1]
DER, TAB = ROOT / "data" / "derived", ROOT / "tables"
REL = ROOT / "data" / "results_release"
KEY = ["species", "antibiotic"]


def main():
    pd.set_option("display.width", 250, "display.max_rows", 200)
    cells = pd.read_parquet(DER / "analysis_cells.parquet")
    cov = pd.read_csv(DER / "cohort_covariates.tsv", sep="\t")
    dm = pd.read_csv(REL / "metadata" / "resfinder_drug_map_v2.tsv", sep="\t")
    dm["coverage_class"] = np.where(dm.coverage == "absent", "absent", np.where(dm.never_R, "silent", "covered"))
    cov = cov.merge(dm[KEY + ["coverage_class", "coverage", "resfinder_terms"]], on=KEY)
    print("=== B1 coverage classes ===")
    print(pd.crosstab(cov.species, cov.coverage_class, margins=True))
    print(pd.crosstab(cov.mechanism, cov.coverage_class))

    wide = cells.pivot_table(index=KEY + ["cv_strategy"], columns=["model", "representation"], values="f1_macro")
    ml = cells[cells.model.isin(["lightgbm", "random_forest", "sgd_log_loss", "kover"])]
    best16 = ml.groupby(KEY + ["cv_strategy"]).f1_macro.max()
    bestlgbm = ml[ml.model == "lightgbm"].groupby(KEY + ["cv_strategy"]).f1_macro.max()
    d = pd.DataFrame({"ml_lgbm_unitigs": wide[("lightgbm", "unitigs")], "ml_lgbm_best": bestlgbm, "ml_best16": best16,
                      "resfinder": wide[("resfinder", "catalogue")]}).reset_index()
    sens = cells[cells.model.isin(["resfinder"]) | ((cells.model == "lightgbm") & (cells.representation == "unitigs"))].copy()
    sens["sens"] = 1 - sens.VME
    sens["spec"] = 1 - sens.ME
    ss = sens.pivot_table(index=KEY + ["cv_strategy"], columns="model", values=["sens", "spec"])
    ss.columns = [f"{a}_{b}" for a, b in ss.columns]
    d = d.merge(ss.reset_index(), on=KEY + ["cv_strategy"]).merge(cov, on=KEY)
    for c in ["ml_lgbm_unitigs", "ml_lgbm_best", "ml_best16"]:
        d[f"D_{c}"] = d[c] - d.resfinder
    d.to_csv(TAB / "B_ml_vs_resfinder_by_cohort.tsv", sep="\t", index=False)

    cv_ = d[d.coverage_class == "covered"]
    print("\n=== B2 covered cohorts: D = LGBM-unitigs - ResFinder ===")
    def summ(x):
        return pd.Series(dict(n=len(x), median=x.median(), q25=x.quantile(.25), q75=x.quantile(.75),
                              ml_better=(x > 0.02).mean(), tie=(x.abs() <= 0.02).mean(), rf_better=(x < -0.02).mean()))
    print(cv_.groupby(["cv_strategy", "mechanism"]).D_ml_lgbm_unitigs.apply(summ).unstack().round(3))
    print(cv_.groupby(["cv_strategy", "species"]).D_ml_lgbm_unitigs.apply(summ).unstack().round(3))
    print(cv_.groupby(["cv_strategy", "drug_class_broad"]).D_ml_lgbm_unitigs.apply(summ).unstack().query("n >= 4").round(3))
    print("\nsensitivity/specificity (covered, random): medians")
    r = cv_[cv_.cv_strategy == "random"]
    print(r.groupby("mechanism")[["sens_resfinder", "sens_lightgbm", "spec_resfinder", "spec_lightgbm"]].median().round(3))
    print("\nsensitivity analyses (covered): median D by comparator")
    print(cv_.groupby("cv_strategy")[["D_ml_lgbm_unitigs", "D_ml_lgbm_best", "D_ml_best16"]].median().round(3))

    # isolate-level McNemar, LGBM-unitigs vs ResFinder
    pr = pd.read_parquet(DER / "predictions_long.parquet",
                         filters=[("model", "in", ["lightgbm", "resfinder"]), ("representation", "==", "unitigs")],
                         columns=["species", "antibiotic", "model", "cv_strategy", "sample_id", "y_true", "y_pred"])
    for c in ["species", "antibiotic", "model", "cv_strategy", "sample_id"]:
        pr[c] = pr[c].astype(str)
    w = pr.pivot_table(index=KEY + ["cv_strategy", "sample_id", "y_true"], columns="model", values="y_pred", observed=True).reset_index()
    rows, comp = [], []
    for (sp, ab, cv), g in w.groupby(KEY + ["cv_strategy"]):
        ok_ml, ok_rf = g.lightgbm == g.y_true, g.resfinder == g.y_true
        b, c = int((ok_ml & ~ok_rf).sum()), int((~ok_ml & ok_rf).sum())
        rows.append(dict(species=sp, antibiotic=ab, cv_strategy=cv, ml_only_correct=b, rf_only_correct=c,
                         p=stats.binomtest(b, b + c).pvalue if b + c else 1.0))
        if cv == "random":
            y = g.y_true.to_numpy()
            for name, yp in [("resfinder", g.resfinder), ("lightgbm_unitigs", g.lightgbm),
                             ("either_R", ((g.resfinder == 1) | (g.lightgbm == 1)).astype(int)),
                             ("both_R", ((g.resfinder == 1) & (g.lightgbm == 1)).astype(int))]:
                yp = yp.to_numpy().astype(int)
                comp.append(dict(species=sp, antibiotic=ab, rule=name, f1_macro=f1_score(y, yp, average="macro"),
                                 VME=1 - yp[y == 1].mean(), ME=yp[y == 0].mean()))
    mc = pd.DataFrame(rows).merge(cov[KEY + ["mechanism", "coverage_class"]], on=KEY)
    mc["q"] = mc.groupby("cv_strategy").p.transform(stats.false_discovery_control)
    mc["result"] = np.where(mc.q < 0.05, np.where(mc.ml_only_correct > mc.rf_only_correct, "ML better", "ResFinder better"), "no detectable difference")
    mc.to_csv(TAB / "B_mcnemar_lgbm_unitigs_vs_resfinder.tsv", sep="\t", index=False)
    print("\n=== B2 isolate-level McNemar (covered cohorts) ===")
    print(pd.crosstab([mc[mc.coverage_class == "covered"].cv_strategy, mc[mc.coverage_class == "covered"].mechanism],
                      mc[mc.coverage_class == "covered"].result))

    print("\n=== B3 random -> lineage (covered) ===")
    for cv, g in cv_.groupby("cv_strategy"):
        print(f"{cv:14s} ResFinder within 0.01 or better: {(g.D_ml_lgbm_unitigs <= 0.01).mean():.2f} | ResFinder better by >0.01: {(g.D_ml_lgbm_unitigs < -0.01).mean():.2f} | median D {g.D_ml_lgbm_unitigs.median():+.3f}")
    p = cv_.pivot_table(index=KEY, columns="cv_strategy", values=["ml_lgbm_unitigs", "resfinder"])
    drop_ml = p[("ml_lgbm_unitigs", "random")] - p[("ml_lgbm_unitigs", "lineage_aware")]
    drop_rf = p[("resfinder", "random")] - p[("resfinder", "lineage_aware")]
    print(f"matched drop: ML median {drop_ml.median():.3f}, ResFinder median {drop_rf.median():.3f}; Wilcoxon p = {stats.wilcoxon(drop_ml, drop_rf).pvalue:.1e}")
    flips = p[(p[("ml_lgbm_unitigs", "random")] - p[("resfinder", "random")] > 0.01) & (p[("ml_lgbm_unitigs", "lineage_aware")] - p[("resfinder", "lineage_aware")] < -0.01)]
    print("ML ahead (>0.01) under random but ResFinder ahead (>0.01) under lineage:", len(flips), list(flips.index)[:12])

    comp = pd.DataFrame(comp).merge(cov[KEY + ["mechanism", "coverage_class"]], on=KEY)
    comp.to_csv(TAB / "B_combination_rules.tsv", sep="\t", index=False)
    print("\n=== B4 complementarity (covered, random CV): medians ===")
    print(comp[comp.coverage_class == "covered"].groupby(["mechanism", "rule"])[["f1_macro", "VME", "ME"]].median().unstack(0).round(3))

    print("\n=== silent / absent cohorts: best ML F1m (random) ===")
    x = d[(d.coverage_class != "covered") & (d.cv_strategy == "random")]
    print(x[KEY + ["coverage_class", "mechanism", "ml_lgbm_unitigs", "resfinder"]].round(3).to_string(index=False))

    a = cells[(cells.model.isin(["amrrules", "resfinder"])) | ((cells.model == "lightgbm") & (cells.representation == "unitigs"))]
    a = a[a.species == "Neisseria_gonorrhoeae"].pivot_table(index=["antibiotic", "cv_strategy"], columns="model", values="f1_macro")
    print("\n=== N. gonorrhoeae: AMRrules vs ResFinder vs LGBM-unitigs ===")
    print(a.round(3))
    a.reset_index().to_csv(TAB / "B_ngonorrhoeae_amrrules.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
