"""Metric robustness: are the main conclusions unchanged when performance is measured with MCC or balanced
accuracy instead of F1-macro?

1. Fold-level confusion counts for every cell (all models incl. legacy kover_bound) from predictions_long, and
   metrics: accuracy, sensitivity, specificity, PPV (precision), NPV, F1 (resistant), F1 (susceptible), F1-macro,
   balanced accuracy, MCC (0 when undefined, as in scikit-learn); AUROC / AUPRC from analysis_folds (score-based
   models only). Cell = mean over folds.
   -> tables/supp_metrics_by_cell.tsv (Supplementary table), data/derived/metric_cells.parquet
   QC: F1-macro and MCC must equal the values in analysis_folds.
2. Agreement between metrics: Spearman correlation over cells; within each cohort x CV, Kendall tau between the
   rankings of the 16 ML configurations, and whether the top configuration is the same.
3. Main comparisons re-run per metric, with the same definitions as the F1-macro analyses:
   R2 (scripts/10): LightGBM, D = unitigs - other representation per cohort, pooled by mechanism; median, bootstrap
       CI, share |D| <= margin, Holm-adjusted TOST equivalence.
   R3 (scripts/20 + R/C_mixed_model.R): matched gap (random - lineage-aware) per cohort x model x representation;
       medians here, the match x model mixed model in R/metric_robustness_models.R.
   R4 (scripts/30): D = LightGBM-unitigs - ResFinder in covered cohorts, by CV x mechanism.
Equivalence margins, fixed before running: F1-macro 0.02, balanced accuracy 0.02, MCC 0.04. MCC runs on twice the
scale: for balanced classes it approaches Youden's J = 2 x balanced accuracy - 1, so 0.02 in balanced accuracy
corresponds to about 0.04 in MCC.
Outputs: tables/M_*.tsv, tables/supp_metrics_by_cell.tsv, data/derived/metric_gaps.tsv (for the R models)
"""
from __future__ import annotations

from pathlib import Path
import importlib.util

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
DER, TAB = ROOT / "data" / "derived", ROOT / "tables"
REL = ROOT / "data" / "results_release"
KEY = ["species", "antibiotic", "representation", "model", "cv_strategy"]
ML = ["lightgbm", "random_forest", "sgd_log_loss", "kover"]
METRICS = {"f1_macro": 0.02, "balanced_accuracy": 0.02, "mcc": 0.04}
MATCH = {"acquired": {"gene_pa", "gene_cn", "unitigs"}, "mutational": {"variants", "unitigs"}, "mixed": {"unitigs"}}

spec = importlib.util.spec_from_file_location("a1", ROOT / "scripts" / "10_A1_representation_equivalence.py")
a1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(a1)


def sdiv(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return np.divide(a, b, out=np.zeros_like(a), where=b > 0)


def fold_metrics():
    df = pd.read_parquet(DER / "predictions_long.parquet", columns=KEY + ["fold", "y_true", "y_pred"])
    for c in KEY:
        df[c] = df[c].astype(str)
    rules = df.model.isin(["resfinder", "amrrules"])
    df = df[~(rules & (df.representation != "unitigs"))].copy()
    df.loc[df.model.isin(["resfinder", "amrrules"]), "representation"] = "catalogue"
    t, p = df.y_true.astype(bool), df.y_pred.astype(bool)
    df["tp"], df["fp"], df["tn"], df["fn"] = (t & p), (~t & p), (~t & ~p), (t & ~p)
    f = df.groupby(KEY + ["fold"], sort=False)[["tp", "fp", "tn", "fn"]].sum().reset_index()
    tp, fp, tn, fn = (f[c].to_numpy(float) for c in ["tp", "fp", "tn", "fn"])
    n = tp + fp + tn + fn
    f["accuracy"] = (tp + tn) / n
    f["sensitivity"], f["specificity"] = sdiv(tp, tp + fn), sdiv(tn, tn + fp)
    f["ppv"], f["npv"] = sdiv(tp, tp + fp), sdiv(tn, tn + fn)
    f["f1_resistant"], f["f1_susceptible"] = sdiv(2 * tp, 2 * tp + fp + fn), sdiv(2 * tn, 2 * tn + fn + fp)
    # as scikit-learn / the pipeline: average over the classes present in y_true or y_pred
    has_r, has_s = (tp + fn + fp) > 0, (tn + fp + fn) > 0
    f["f1_macro"] = np.where(has_r & has_s, (f.f1_resistant + f.f1_susceptible) / 2,
                             np.where(has_r, f.f1_resistant, f.f1_susceptible))
    f["balanced_accuracy"] = (f.sensitivity + f.specificity) / 2
    den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    f["mcc_undefined"] = den == 0
    f["mcc"] = sdiv(tp * tn - fp * fn, den)
    return f


def main():
    pd.set_option("display.width", 250, "display.max_rows", 300)
    f = fold_metrics()
    af = pd.concat([pd.read_parquet(DER / "analysis_folds.parquet"), pd.read_parquet(DER / "analysis_folds_kover_bound.parquet")])
    for c in KEY:
        af[c] = af[c].astype(str)
    q = f.merge(af[KEY + ["fold", "f1_macro", "mcc", "auroc", "auprc"]], on=KEY + ["fold"], suffixes=("", "_ref"))
    for m in ["f1_macro", "mcc"]:
        print(f"QC {m}: n={len(q)} of {len(f)}  max|diff| = {np.abs(q[m] - q[m + '_ref']).max():.1e}")
    f = q.drop(columns=["f1_macro_ref", "mcc_ref"])
    print(f"folds with undefined MCC (one predicted or true class only; set to 0): {f.mcc_undefined.sum()} "
          f"({f.mcc_undefined.mean():.1%}); by model: {f[f.mcc_undefined].model.value_counts().to_dict()}")

    cols = ["accuracy", "sensitivity", "specificity", "ppv", "npv", "f1_resistant", "f1_susceptible", "f1_macro",
            "balanced_accuracy", "mcc", "auroc", "auprc"]
    cells = f.groupby(KEY).agg(n_folds=("fold", "size"), **{c: (c, "mean") for c in cols},
                               f1_macro_sd=("f1_macro", "std"), balanced_accuracy_sd=("balanced_accuracy", "std"),
                               mcc_sd=("mcc", "std"), n_folds_mcc_undefined=("mcc_undefined", "sum")).reset_index()
    cov = pd.read_csv(DER / "cohort_covariates.tsv", sep="\t")
    cells = cells.merge(cov[["species", "antibiotic", "mechanism", "drug_class_broad", "pct_R", "n_clusters"]], on=["species", "antibiotic"])
    cells.to_parquet(DER / "metric_cells.parquet", index=False)
    supp = cells.copy()
    supp["model"] = supp.model.replace({"kover": "kover_cv"})
    supp["note"] = np.where(supp.model == "kover_bound", "legacy (bound selection; single rule)", "")
    supp = supp.sort_values(["species", "antibiotic", "cv_strategy", "model", "representation"])
    supp.round(4).to_csv(TAB / "supp_metrics_by_cell.tsv", sep="\t", index=False)
    cells = cells[cells.model != "kover_bound"]
    ml = cells[cells.model.isin(ML)]

    # ---- 2. agreement between metrics --------------------------------------
    rows = []
    for cv, g in ml.groupby("cv_strategy"):
        for a, b in [("f1_macro", "mcc"), ("f1_macro", "balanced_accuracy"), ("mcc", "balanced_accuracy")]:
            rows.append(dict(level="cells (16 ML configurations x cohorts)", cv_strategy=cv, pair=f"{a} vs {b}",
                             value=stats.spearmanr(g[a], g[b]).statistic, stat="Spearman rho"))
        for m in ["mcc", "balanced_accuracy"]:
            taus, same = [], []
            for _, h in g.groupby(["species", "antibiotic"]):
                taus.append(stats.kendalltau(h.f1_macro, h[m]).statistic)
                same.append(h.f1_macro.idxmax() == h[m].idxmax())
            rows.append(dict(level="within cohort: ranking of 16 ML configurations", cv_strategy=cv, pair=f"f1_macro vs {m}",
                             value=np.nanmedian(taus), stat="median Kendall tau"))
            rows.append(dict(level="within cohort: top configuration", cv_strategy=cv, pair=f"f1_macro vs {m}",
                             value=np.mean(same), stat="share of cohorts with the same top configuration"))
    agree = pd.DataFrame(rows)
    agree.to_csv(TAB / "M_metric_agreement.tsv", sep="\t", index=False)
    print("\n=== metric agreement ===\n", agree.round(3).to_string(index=False))

    # ---- 3. main comparisons per metric ------------------------------------
    r2, r3, r4, gaps = [], [], [], []
    dm = pd.read_csv(REL / "metadata" / "resfinder_drug_map_v2.tsv", sep="\t")
    covered = dm[(dm.coverage != "absent") & ~dm.never_R][["species", "antibiotic"]]
    for m, delta in METRICS.items():
        a1.DELTA = delta
        lg = ml[ml.model == "lightgbm"].assign(f1_macro=lambda x: x[m])  # a1.deltas reads the column 'f1_macro'
        D = a1.deltas(lg, "lightgbm").merge(cov[["species", "antibiotic", "mechanism"]], on=["species", "antibiotic"])
        for (cv, comp, mech), g in D.groupby(["cv_strategy", "comparison", "mechanism"]):
            r2.append(dict(metric=m, margin=delta, cv_strategy=cv, comparison=comp, mechanism=mech, **a1.summarise(g.D)))
        w = ml.pivot_table(index=["species", "antibiotic", "representation", "model"], columns="cv_strategy", values=m).reset_index()
        w["gap"] = w["random"] - w["lineage_aware"]
        w = w.merge(cells.drop_duplicates(["species", "antibiotic"])[["species", "antibiotic", "mechanism", "pct_R", "n_clusters"]])
        w["match"] = [r in MATCH[k] for r, k in zip(w.representation, w.mechanism)]
        gaps.append(w.assign(metric=m))
        for (mod, mt), g in w.dropna(subset=["gap"]).groupby(["model", "match"]):
            r3.append(dict(metric=m, model=mod, match=mt, n=len(g), median_gap=g.gap.median(),
                           median_random=g["random"].median(), median_lineage=g["lineage_aware"].median()))
        wide = cells.pivot_table(index=["species", "antibiotic", "cv_strategy", "mechanism"], columns=["model", "representation"], values=m)
        d = (wide[("lightgbm", "unitigs")] - wide[("resfinder", "catalogue")]).rename("D").reset_index().merge(covered)
        for (cv, mech), g in pd.concat([d, d.assign(mechanism="all")]).groupby(["cv_strategy", "mechanism"]):
            r4.append(dict(metric=m, margin=delta, cv_strategy=cv, mechanism=mech, n=len(g), median=g.D.median(),
                           ml_better=(g.D > delta).mean(), tie=(g.D.abs() <= delta).mean(), rf_better=(g.D < -delta).mean(),
                           p_wilcoxon=stats.wilcoxon(g.D[g.D != 0]).pvalue))
    r2 = pd.DataFrame(r2)
    r2["p_tost_holm"] = r2.groupby(["metric", "cv_strategy", "comparison"]).p_tost.transform(a1.holm)
    r2["equivalent"] = r2.p_tost_holm < 0.05
    r2.to_csv(TAB / "M_R2_representation.tsv", sep="\t", index=False)
    pd.DataFrame(r3).to_csv(TAB / "M_R3_lineage_gap.tsv", sep="\t", index=False)
    pd.concat(gaps).to_csv(DER / "metric_gaps.tsv", sep="\t", index=False)
    pd.DataFrame(r4).to_csv(TAB / "M_R4_ml_vs_resfinder.tsv", sep="\t", index=False)

    print("\n=== R2: LightGBM, unitigs - gene_cn and unitigs - variants (median D, share within margin, equivalent) ===")
    x = r2[r2.comparison.isin(["unitigs - gene_cn", "unitigs - variants"])]
    print(x.pivot_table(index=["comparison", "cv_strategy", "mechanism"], columns="metric",
                        values=["median", "share_within_delta", "equivalent"], aggfunc="first").round(3).to_string())
    print("\n=== R3: median lineage gap, matched vs not ===")
    print(pd.DataFrame(r3).pivot_table(index=["model", "match"], columns="metric", values="median_gap").round(3).to_string())
    print("\n=== R4: LightGBM-unitigs - ResFinder, covered cohorts ===")
    print(pd.DataFrame(r4).pivot_table(index=["cv_strategy", "mechanism"], columns="metric",
                                       values=["median", "ml_better", "tie", "rf_better"]).round(3).to_string())


if __name__ == "__main__":
    main()
