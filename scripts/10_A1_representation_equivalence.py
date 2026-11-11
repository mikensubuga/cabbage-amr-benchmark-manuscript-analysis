"""Analysis A1 — is a gene matrix equivalent to unitigs, and does that depend
on resistance architecture?

Pre-specified configuration: LightGBM (the default model), each
representation, both CV strategies. Sensitivity: best model per representation.

Cohort-level paired differences  D = F1m(unitigs) - F1m(other rep)
for other in {gene_cn, gene_pa, variants}.

Per group (pooled x mechanism; species x mechanism; class x mechanism; n >= 5):
  median D + bootstrap 95% CI, share of cohorts with |D| <= delta,
  Wilcoxon signed-rank (D != 0), and TOST equivalence
  (two one-sided Wilcoxon tests against -delta and +delta; p = max).
  Holm correction within each (layer, comparison, cv) family.
Isolate level, per cohort: exact McNemar LGBM-unitigs vs LGBM-gene_cn (BH).

delta = 0.02 F1-macro (declared in ANALYSIS_PLAN.md before running).
Outputs: tables/A1_*.tsv
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
DER, TAB = ROOT / "data" / "derived", ROOT / "tables"
TAB.mkdir(exist_ok=True)
DELTA = 0.02
REPS = ["unitigs", "gene_cn", "gene_pa", "variants"]
rng = np.random.default_rng(20260928)


def holm(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    idx = np.argsort(p[ok])
    m = ok.sum()
    adj = np.maximum.accumulate((m - np.arange(m)) * p[ok][idx])
    tmp = np.empty(m)
    tmp[idx] = np.minimum(adj, 1)
    out[ok] = tmp
    return out


def boot_median_ci(x, B=10000):
    b = rng.choice(x, (B, len(x)), replace=True)
    return np.percentile(np.median(b, axis=1), [2.5, 97.5])


def summarise(d):
    x = d.to_numpy()
    n = len(x)
    lo, hi = boot_median_ci(x)
    nz = x[x != 0]
    p_diff = stats.wilcoxon(nz).pvalue if len(nz) >= 1 else np.nan
    p_lo = stats.wilcoxon(x + DELTA, alternative="greater").pvalue  # D > -delta
    p_hi = stats.wilcoxon(x - DELTA, alternative="less").pvalue     # D < +delta
    return pd.Series(dict(n=n, median=np.median(x), ci_lo=lo, ci_hi=hi, mean=x.mean(),
                          share_within_delta=np.mean(np.abs(x) <= DELTA),
                          share_unitigs_better=np.mean(x > DELTA), share_other_better=np.mean(x < -DELTA),
                          p_wilcoxon=p_diff, p_tost=max(p_lo, p_hi)))


def deltas(cells, model_sel):
    rows = []
    for cv, g in cells.groupby("cv_strategy"):
        w = g.pivot_table(index=["species", "antibiotic"], columns="representation", values="f1_macro")
        for other in ["gene_cn", "gene_pa", "variants"]:
            rows.append(pd.DataFrame({"cv_strategy": cv, "comparison": f"unitigs - {other}",
                                      "D": w["unitigs"] - w[other], "model_sel": model_sel}).reset_index())
    return pd.concat(rows)


def main():
    cells = pd.read_parquet(DER / "analysis_cells.parquet")
    cov = pd.read_csv(DER / "cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "mechanism", "drug_class_broad"]]
    ml = cells[cells.representation.isin(REPS) & cells.model.isin(["lightgbm", "random_forest", "sgd_log_loss", "kover"])]
    lg = ml[ml.model == "lightgbm"]
    best = ml.groupby(["species", "antibiotic", "representation", "cv_strategy"], as_index=False).f1_macro.max()
    D = pd.concat([deltas(lg, "lightgbm"), deltas(best, "best_of_4")]).merge(cov, on=["species", "antibiotic"])
    D.to_csv(TAB / "A1_cohort_deltas.tsv", sep="\t", index=False)

    out = []
    layers = {"pooled": ["mechanism"], "species": ["species", "mechanism"], "class": ["drug_class_broad", "mechanism"]}
    for layer, by in layers.items():
        for keys, g in D.groupby(["model_sel", "cv_strategy", "comparison"] + by):
            if len(g) < 5:
                continue
            s = summarise(g.D)
            out.append(dict(layer=layer, **dict(zip(["model_sel", "cv_strategy", "comparison"] + by, keys)), **s))
    res = pd.DataFrame(out)
    fam = ["layer", "model_sel", "cv_strategy", "comparison"]
    res["p_tost_holm"] = res.groupby(fam).p_tost.transform(holm)
    res["p_wilcoxon_holm"] = res.groupby(fam).p_wilcoxon.transform(holm)
    res["equivalent"] = res.p_tost_holm < 0.05
    res.to_csv(TAB / "A1_group_tests.tsv", sep="\t", index=False)

    # isolate-level McNemar, LGBM unitigs vs gene_cn, per cohort x cv
    pr = pd.read_parquet(DER / "predictions_long.parquet", filters=[("model", "==", "lightgbm"), ("representation", "in", ["unitigs", "gene_cn"])])
    for c in ["species", "antibiotic", "representation", "cv_strategy", "sample_id"]:
        pr[c] = pr[c].astype(str)
    pr["ok"] = (pr.y_true == pr.y_pred)
    w = pr.pivot_table(index=["species", "antibiotic", "cv_strategy", "sample_id"], columns="representation", values="ok", observed=True).reset_index()
    mc = []
    for (sp, ab, cv), g in w.groupby(["species", "antibiotic", "cv_strategy"]):
        u, gc = g.unitigs.astype(bool), g.gene_cn.astype(bool)
        b = int((u & ~gc).sum())  # unitigs right, gene wrong
        c = int((~u & gc).sum())
        p = stats.binomtest(b, b + c, 0.5).pvalue if b + c else 1.0
        mc.append(dict(species=sp, antibiotic=ab, cv_strategy=cv, n=len(g), unitigs_only_correct=b, gene_cn_only_correct=c,
                       net_isolates_per_1000=1000 * (b - c) / len(g), p_mcnemar=p))
    mc = pd.DataFrame(mc).merge(cov, on=["species", "antibiotic"])
    mc["q_bh"] = mc.groupby("cv_strategy").p_mcnemar.transform(lambda p: stats.false_discovery_control(p))
    mc.to_csv(TAB / "A1_mcnemar_unitigs_vs_genecn.tsv", sep="\t", index=False)

    # ---- console summary ---------------------------------------------------
    pd.set_option("display.width", 250, "display.max_rows", 300)
    show = ["layer", "cv_strategy", "comparison", "species", "drug_class_broad", "mechanism", "n", "median", "ci_lo", "ci_hi",
            "share_within_delta", "share_unitigs_better", "p_tost_holm", "p_wilcoxon_holm", "equivalent"]
    r = res[(res.model_sel == "lightgbm")]
    for layer in ["pooled", "species", "class"]:
        x = r[(r.layer == layer) & (r.comparison != "unitigs - gene_pa")]
        print(f"\n=== {layer} (LightGBM) ===")
        print(x[[c for c in show if c in x.columns and x[c].notna().any()]].round(4).to_string(index=False))
    print("\n=== McNemar unitigs vs gene_cn: cohorts with q<0.05, by mech ===")
    mc["sig"] = np.where(mc.q_bh < 0.05, np.where(mc.net_isolates_per_1000 > 0, "unitigs better", "gene_cn better"), "n.s.")
    print(pd.crosstab([mc.cv_strategy, mc.mechanism], mc.sig))
    print(mc.groupby(["cv_strategy", "mechanism"]).net_isolates_per_1000.median().round(1))
    print("\n=== sensitivity: best_of_4 / v3 labels, pooled ===")
    s = res[(res.layer.isin(["pooled"])) & (res.comparison == "unitigs - gene_cn")]
    print(s[["layer", "model_sel", "cv_strategy", "mechanism", "n", "median", "share_within_delta", "equivalent"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
