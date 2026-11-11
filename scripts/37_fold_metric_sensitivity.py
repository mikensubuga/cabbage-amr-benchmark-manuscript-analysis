"""Sensitivity of the benchmark's per-cohort metrics to how folds are combined (2026-10-19).
Lineage-aware folds (StratifiedGroupKFold) can be very unequal in size, and 36 test folds hold one class only. The release
reports a cohort's F1-macro as the unweighted MEAN OVER FOLDS. Here every cell (cohort x representation x model x CV) is also
scored from its POOLED out-of-fold predictions (one F1 over all isolates), and the headline findings are recomputed both ways.
Outputs: tables/FS_fold_sizes.tsv, tables/FS_cells_pooled.tsv, tables/FS_headline_comparison.tsv
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
p = pd.read_parquet(ROOT / "data/derived/predictions_long.parquet",
                    columns=["species", "antibiotic", "fold", "y_true", "y_pred", "model", "representation", "cv_strategy"])
p = p[p.model.isin(["lightgbm", "kover", "random_forest", "sgd_log_loss", "resfinder"])]
K = ["cv_strategy", "species", "antibiotic", "representation", "model"]
p["tp"] = (p.y_true == 1) & (p.y_pred == 1); p["tn"] = (p.y_true == 0) & (p.y_pred == 0)
p["fp"] = (p.y_true == 0) & (p.y_pred == 1); p["fn"] = (p.y_true == 1) & (p.y_pred == 0)
fc = p.groupby(K + ["fold"])[["tp", "tn", "fp", "fn"]].sum().reset_index()


def f1m(d, sk=True):
    """F1-macro from counts; sk=True mimics scikit-learn (average over labels present in y_true or y_pred)."""
    f1R = np.where(2 * d.tp + d.fp + d.fn > 0, 2 * d.tp / (2 * d.tp + d.fp + d.fn).replace(0, np.nan), np.nan)
    f1S = np.where(2 * d.tn + d.fn + d.fp > 0, 2 * d.tn / (2 * d.tn + d.fn + d.fp).replace(0, np.nan), np.nan)
    return np.nanmean(np.vstack([f1R, f1S]), axis=0)


fc["f1"] = f1m(fc); fc["n"] = fc[["tp", "tn", "fp", "fn"]].sum(axis=1); fc["nR"] = fc.tp + fc.fn
fc["one_class"] = (fc.nR == 0) | (fc.nR == fc.n)
sizes = fc[(fc.model == "lightgbm") & (fc.representation == "unitigs")].copy()
sizes["share"] = sizes.n / sizes.groupby(["cv_strategy", "species", "antibiotic"]).n.transform("sum")
sizes.to_csv(ROOT / "tables/FS_fold_sizes.tsv", sep="\t", index=False)

cell = fc.groupby(K).apply(lambda d: pd.Series(dict(
    f1_fold_mean=d.f1.mean(), f1_two_class=d.f1[~d.one_class].mean(),
    any_one_class=d.one_class.any())), include_groups=False).reset_index()
pool = fc.groupby(K)[["tp", "tn", "fp", "fn"]].sum().reset_index(); pool["f1_pooled"] = f1m(pool)
cell = cell.merge(pool[K + ["f1_pooled"]], on=K)
cell.to_csv(ROOT / "tables/FS_cells_pooled.tsv", sep="\t", index=False)

mech = pd.read_csv(ROOT / "data/derived/cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "mechanism"]]
cell = cell.merge(mech, on=["species", "antibiotic"], how="left")
MATCH = {"acquired": {"gene_pa", "gene_cn", "unitigs"}, "mutational": {"variants", "unitigs"}, "mixed": {"unitigs"}}
rows = []
for m in ["f1_fold_mean", "f1_pooled"]:
    c = cell.pivot_table(index=["species", "antibiotic", "mechanism", "representation", "model"], columns="cv_strategy", values=m).reset_index()
    ml = c[c.model != "resfinder"]
    lg = ml[(ml.model == "lightgbm") & (ml.representation == "unitigs")]
    rows += [(m, "LightGBM-unitigs median F1, lineage-aware", lg.lineage_aware.median()),
             (m, "LightGBM-unitigs median F1, random", lg.random.median()),
             (m, "LightGBM-unitigs median drop (random - lineage-aware)", (lg.random - lg.lineage_aware).median()),
             (m, "LightGBM-unitigs cohorts >= 0.9, lineage-aware", int((lg.lineage_aware >= 0.9).sum()))]
    rank = ml.groupby(["model", "representation"]).lineage_aware.median().sort_values(ascending=False)
    rows += [(m, "best configuration, lineage-aware", " ".join(rank.index[0])), (m, "worst configuration, lineage-aware", " ".join(rank.index[-1])),
             (m, "range of configuration medians, lineage-aware", f"{rank.min():.3f}-{rank.max():.3f}")]
    w = ml[ml.model == "lightgbm"].pivot_table(index=["species", "antibiotic", "mechanism"], columns="representation", values="lineage_aware").reset_index()
    for mech_, a, b in [("acquired", "unitigs", "gene_cn"), ("mutational", "unitigs", "gene_cn"), ("mixed", "unitigs", "gene_cn"),
                        ("mutational", "unitigs", "variants"), ("acquired", "unitigs", "variants")]:
        dd = (w[w.mechanism == mech_][a] - w[w.mechanism == mech_][b]).dropna()
        rows.append((m, f"{mech_}: median {a} - {b} (LightGBM, lineage-aware)", dd.median()))
        if mech_ == "acquired" and b == "gene_cn":
            rows.append((m, "acquired: share of cohorts |unitigs - gene_cn| < 0.02", (dd.abs() < 0.02).mean()))
    ml = ml.assign(match=[r in MATCH.get(me, set()) for r, me in zip(ml.representation, ml.mechanism)], dloss=ml.random - ml.lineage_aware)
    for mod in ["lightgbm", "kover", "random_forest", "sgd_log_loss"]:
        x = ml[ml.model == mod]
        rows.append((m, f"{mod}: median drop mismatched - matched", x[~x.match].dloss.median() - x[x.match].dloss.median()))
    rf = c[(c.model == "resfinder") & (c.representation == "unitigs")][["species", "antibiotic", "lineage_aware", "random"]]
    j = lg.merge(rf, on=["species", "antibiotic"], suffixes=("", "_rf"))
    cov = pd.read_csv(ROOT / "tables/B_ml_vs_resfinder_by_cohort.tsv", sep="\t"); cov = cov[cov.coverage_class == "covered"][["species", "antibiotic"]].drop_duplicates()
    j = j.merge(cov, on=["species", "antibiotic"])
    dj = j.lineage_aware - j.lineage_aware_rf
    rows += [(m, "ML - ResFinder median, lineage-aware (covered cohorts)", dj.median()),
             (m, "ML better/within/worse by 0.02, lineage-aware", f"{(dj > 0.02).sum()}/{(dj.abs() <= 0.02).sum()}/{(dj < -0.02).sum()}")]
out = pd.DataFrame(rows, columns=["metric_version", "finding", "value"])
t = out.pivot(index="finding", columns="metric_version", values="value")
t.to_csv(ROOT / "tables/FS_headline_comparison.tsv", sep="\t")
pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 80)
print(t.to_string())
la = sizes[sizes.cv_strategy == "lineage_aware"]; ra = sizes[sizes.cv_strategy == "random"]
print(f"\nlineage-aware folds: smallest fold < 5% of cohort in {int((la.groupby(['species','antibiotic']).share.min() < 0.05).sum())} of 150 cohorts; "
      f"< 1% in {int((la.groupby(['species','antibiotic']).share.min() < 0.01).sum())}; one-class folds {int(la.one_class.sum())}")
print(f"random folds: smallest fold share min {ra.share.min():.3f}")
d = cell[cell.cv_strategy == "lineage_aware"]; diff = (d.f1_pooled - d.f1_fold_mean).abs()
print(f"lineage-aware cells: |pooled - fold mean| median {diff.median():.3f}, 90th pct {diff.quantile(.9):.3f}, max {diff.max():.3f}")
