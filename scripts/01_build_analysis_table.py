"""Formal analysis tables built from the isolate-level store (release v2).

1. QC: recompute every fold metric from predictions with the pipeline's own
   compute_metrics and compare with aggregates/master_log.tsv.
2. data/derived/analysis_folds.parquet : one row per cell x fold
3. data/derived/analysis_cells.parquet : one row per cell (species, antibiotic,
   representation, model, cv_strategy) with fold-mean metrics, pooled VME/ME,
   and cohort covariates:
     mechanism, drug_class_broad, tier, resfinder coverage / never_R,
     n, n_R, pct_R, n_clusters, cluster_entropy (normalised), cramers_v
     (cluster x phenotype, bias-corrected), cluster labels from data/external.
Bound Kover (model 'kover_bound') goes to analysis_*_kover_bound.parquet; model 'kover' is kover_cv.\nResFinder and AMRrules (Ng only) are kept once per cohort (representation =
'catalogue'); they are identical across representations.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from class_map import load_class_mapping

ROOT = Path(__file__).resolve().parents[1]
DER = ROOT / "data" / "derived"
REL = ROOT / "data" / "results_release"
EXT = ROOT / "data" / "external"
sys.path.insert(0, str(ROOT / "CABBAGE_analyses" / "scripts"))
from benchmark.evaluate import compute_metrics  # noqa: E402

METRICS = ["accuracy", "precision", "recall", "f1", "f1_macro", "auroc", "auprc", "mcc", "specificity"]
KEY = ["species", "antibiotic", "representation", "model", "cv_strategy"]


def cluster_file(sp):
    if sp == "Mycobacterium_tuberculosis":
        return EXT / "clustering" / sp / "fastlin_clusters" / "fastlin_clusters_clusters.csv"
    return EXT / "clustering" / sp / "poppunk_clusters" / "poppunk_clusters_clusters.csv"


def cramers_v(a, b):
    """Bias-corrected Cramer's V (Bergsma 2013)."""
    t = pd.crosstab(a, b).to_numpy()
    n = t.sum()
    if min(t.shape) < 2:
        return np.nan
    e = t.sum(1, keepdims=True) * t.sum(0, keepdims=True) / n
    chi2 = ((t - e) ** 2 / e).sum()
    r, k = t.shape
    phi2 = max(0.0, chi2 / n - (k - 1) * (r - 1) / (n - 1))
    rc, kc = r - (r - 1) ** 2 / (n - 1), k - (k - 1) ** 2 / (n - 1)
    return float(np.sqrt(phi2 / min(kc - 1, rc - 1))) if min(kc, rc) > 1 else np.nan


def main():
    df = pd.read_parquet(DER / "predictions_long.parquet")
    for c in KEY + ["sample_id"]:
        df[c] = df[c].astype(str)
    rules = df.model.isin(["resfinder", "amrrules"])  # untrained; identical across representations
    df = df[~(rules & (df.representation != "unitigs"))].copy()
    df.loc[df.model.isin(["resfinder", "amrrules"]), "representation"] = "catalogue"
    has_prob = df.model.isin(["random_forest", "lightgbm", "sgd_log_loss"])

    # ---- fold metrics + QC -------------------------------------------------
    rows = []
    for k, d in df.groupby(KEY + ["fold"], sort=False):
        prob = d.y_prob.to_numpy() if has_prob.loc[d.index[0]] else None
        m = compute_metrics(d.y_true.to_numpy(), d.y_pred.to_numpy(), prob, METRICS)
        rows.append(dict(zip(KEY + ["fold"], k), n_test=len(d), n_test_R=int(d.y_true.sum()), **m))
    folds = pd.DataFrame(rows)

    ml = pd.read_csv(REL / "aggregates" / "master_log_with_train_time.tsv", sep="\t", low_memory=False)
    ml["model"] = ml.model.str.strip().replace({"kover_cv": "kover"})  # as in scripts/00
    rules = ml.model.isin(["resfinder", "amrrules"])
    ml = ml[~(rules & (ml.representation != "unitigs"))].copy()
    ml.loc[rules, "representation"] = "catalogue"
    qc = folds.merge(ml[KEY + ["fold", "f1_macro", "mcc", "train_time_s"]], on=KEY + ["fold"], how="left", suffixes=("", "_log"))
    for m in ["f1_macro", "mcc"]:
        dev = (qc[m] - qc[f"{m}_log"]).abs()
        print(f"QC {m}: rows={len(qc)} missing_in_log={qc[f'{m}_log'].isna().sum()} max|diff|={dev.max():.2e} n>5e-5={(dev > 5e-5).sum()}")
    folds = qc.drop(columns=["f1_macro_log", "mcc_log"])
    # kover_bound (legacy single-rule Kover) is kept out of the main tables; see *_kover_bound.parquet
    folds[folds.model == "kover_bound"].to_parquet(DER / "analysis_folds_kover_bound.parquet", index=False)
    folds = folds[folds.model != "kover_bound"]
    folds.to_parquet(DER / "analysis_folds.parquet", index=False)

    # ---- cell level --------------------------------------------------------
    agg = folds.groupby(KEY).agg(
        n_folds=("fold", "size"), f1_macro=("f1_macro", "mean"), f1_macro_sd=("f1_macro", "std"),
        mcc=("mcc", "mean"), mcc_sd=("mcc", "std"), auprc=("auprc", "mean"), auroc=("auroc", "mean"),
        train_time_s=("train_time_s", "sum")).reset_index()
    df["vme"] = (df.y_true == 1) & (df.y_pred == 0)
    df["me"] = (df.y_true == 0) & (df.y_pred == 1)
    pooled = df.groupby(KEY).agg(n=("y_true", "size"), n_R=("y_true", "sum"), n_vme=("vme", "sum"), n_me=("me", "sum")).reset_index()
    pooled["VME"] = pooled.n_vme / pooled.n_R
    pooled["ME"] = pooled.n_me / (pooled.n - pooled.n_R)
    cells = agg.merge(pooled, on=KEY)

    # ---- cohort covariates -------------------------------------------------
    cm = load_class_mapping()
    cm["species"] = cm.species.str.replace(" ", "_")
    cm["antibiotic"] = cm.antibiotic.str.replace("/", "_").str.replace(" ", "_")
    cm = cm[["species", "antibiotic", "tier", "drug_class_broad", "mechanism"]]
    rfm = pd.read_csv(REL / "metadata" / "resfinder_drug_map_v2.tsv", sep="\t")[["species", "antibiotic", "coverage", "never_R"]]
    rfm = rfm.rename(columns={"coverage": "rf_coverage", "never_R": "rf_never_R"})

    iso = df[(df.model == "resfinder") & (df.cv_strategy == "random")][["species", "antibiotic", "sample_id", "y_true"]]
    cl = pd.concat([pd.read_csv(cluster_file(sp), dtype=str).assign(species=sp) for sp in iso.species.unique()])
    cl = cl.rename(columns={"Taxon": "sample_id", "Cluster": "cluster"})
    iso = iso.merge(cl, on=["species", "sample_id"], how="left")
    print("isolates without cluster label:", iso.cluster.isna().sum())
    iso[["species", "antibiotic", "sample_id", "cluster"]].to_parquet(DER / "isolate_clusters.parquet", index=False)
    cov = []
    for (sp, ab), g in iso.groupby(["species", "antibiotic"]):
        p = g.cluster.value_counts(normalize=True).to_numpy()
        ent = float(-(p * np.log(p)).sum() / np.log(len(p))) if len(p) > 1 else 0.0
        cov.append(dict(species=sp, antibiotic=ab, pct_R=g.y_true.mean() * 100, n_clusters=g.cluster.nunique(),
                        cluster_entropy=ent, cramers_v=cramers_v(g.cluster, g.y_true),
                        top_cluster_share=float(p.max())))
    cov = pd.DataFrame(cov)
    cohort = cm.merge(rfm, on=["species", "antibiotic"], how="left").merge(cov, on=["species", "antibiotic"], how="left")
    assert cohort.mechanism.notna().all() and len(cohort) == 150
    cohort.to_csv(DER / "cohort_covariates.tsv", sep="\t", index=False)

    cells = cells.merge(cohort, on=["species", "antibiotic"], how="left")
    cells[cells.model == "kover_bound"].to_parquet(DER / "analysis_cells_kover_bound.parquet", index=False)
    cells = cells[cells.model != "kover_bound"]
    cells.to_parquet(DER / "analysis_cells.parquet", index=False)
    print(f"cells: {len(cells)}  folds: {len(folds)}")
    print(cells.groupby(["model", "cv_strategy"]).size().unstack())


if __name__ == "__main__":
    main()
