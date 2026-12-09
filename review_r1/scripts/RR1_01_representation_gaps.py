"""RR1_01: representation gaps (review round 1, point M1). Copy of scripts/10_A1_representation_equivalence.py.

Reads (read-only): data/derived/analysis_cells.parquet, data/derived/cohort_covariates.tsv (v5 mechanism labels).
Writes only to review_r1/tables/:
  RR1_01_group_tests_full.tsv     the original pooled/species/class tests, same seed and call order (reproduction check)
  RR1_01_group_tests_noMtb.tsv    the same tests with M. tuberculosis removed
  RR1_01_species_gaps.tsv         per-species median gap from unitigs (LightGBM, all mechanisms, both CV schemes, no n filter)
The pooled_v3labels layer of the original is left out (v5 labels only); it ran after the pooled layer, so it does not change
the random-number sequence used for the pooled results.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

W = Path(__file__).resolve().parents[2]            # repository root
DER = W / "data" / "derived"
OUT = W / "review_r1" / "tables"
OUT.mkdir(parents=True, exist_ok=True)
DELTA = 0.02
REPS = ["unitigs", "gene_cn", "gene_pa", "variants"]
MTB = "Mycobacterium_tuberculosis"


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


def make_summarise(rng):
    def boot_median_ci(x, B=10000):
        b = rng.choice(x, (B, len(x)), replace=True)
        return np.percentile(np.median(b, axis=1), [2.5, 97.5])

    def summarise(d):
        x = d.to_numpy()
        lo, hi = boot_median_ci(x)
        nz = x[x != 0]
        p_diff = stats.wilcoxon(nz).pvalue if len(nz) >= 1 else np.nan
        p_lo = stats.wilcoxon(x + DELTA, alternative="greater").pvalue
        p_hi = stats.wilcoxon(x - DELTA, alternative="less").pvalue
        return pd.Series(dict(n=len(x), n_species=np.nan, median=np.median(x), ci_lo=lo, ci_hi=hi, mean=x.mean(),
                              share_within_delta=np.mean(np.abs(x) <= DELTA),
                              share_unitigs_better=np.mean(x > DELTA), share_other_better=np.mean(x < -DELTA),
                              p_wilcoxon=p_diff, p_tost=max(p_lo, p_hi)))
    return summarise


def deltas(cells, model_sel):
    rows = []
    for cv, g in cells.groupby("cv_strategy"):
        w = g.pivot_table(index=["species", "antibiotic"], columns="representation", values="f1_macro")
        for other in ["gene_cn", "gene_pa", "variants"]:
            rows.append(pd.DataFrame({"cv_strategy": cv, "comparison": f"unitigs - {other}",
                                      "D": w["unitigs"] - w[other], "model_sel": model_sel}).reset_index())
    return pd.concat(rows)


def group_tests(D):
    rng = np.random.default_rng(20260928)          # same seed as the original, reset for each data set
    summarise = make_summarise(rng)
    out = []
    layers = {"pooled": ["mechanism"], "species": ["species", "mechanism"], "class": ["drug_class_broad", "mechanism"]}
    for layer, by in layers.items():
        for keys, g in D.groupby(["model_sel", "cv_strategy", "comparison"] + by):
            if len(g) < 5:
                continue
            s = summarise(g.D)
            s["n_species"] = g.species.nunique()
            out.append(dict(layer=layer, **dict(zip(["model_sel", "cv_strategy", "comparison"] + by, keys)), **s))
    res = pd.DataFrame(out)
    fam = ["layer", "model_sel", "cv_strategy", "comparison"]
    res["p_tost_holm"] = res.groupby(fam).p_tost.transform(holm)
    res["p_wilcoxon_holm"] = res.groupby(fam).p_wilcoxon.transform(holm)
    res["equivalent"] = res.p_tost_holm < 0.05
    return res


def main():
    cells = pd.read_parquet(DER / "analysis_cells.parquet")
    cov = pd.read_csv(DER / "cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "mechanism", "drug_class_broad"]]
    ml = cells[cells.representation.isin(REPS) & cells.model.isin(["lightgbm", "random_forest", "sgd_log_loss", "kover"])]
    lg = ml[ml.model == "lightgbm"]
    best = ml.groupby(["species", "antibiotic", "representation", "cv_strategy"], as_index=False).f1_macro.max()
    D = pd.concat([deltas(lg, "lightgbm"), deltas(best, "best_of_4")]).merge(cov, on=["species", "antibiotic"])

    full = group_tests(D)
    full.to_csv(OUT / "RR1_01_group_tests_full.tsv", sep="\t", index=False)
    nomtb = group_tests(D[D.species != MTB])
    nomtb.to_csv(OUT / "RR1_01_group_tests_noMtb.tsv", sep="\t", index=False)

    # per-species medians, LightGBM, every mechanism, no minimum n; sign convention: other - unitigs (negative = below unitigs)
    L = D[D.model_sel == "lightgbm"].copy()
    L["other_minus_unitigs"] = -L.D
    sp = (L.groupby(["cv_strategy", "mechanism", "comparison", "species"])
            .agg(n_cohorts=("D", "size"), median_other_minus_unitigs=("other_minus_unitigs", "median"),
                 n_below_minus_0_02=("other_minus_unitigs", lambda x: int((x < -DELTA).sum())),
                 n_above_plus_0_02=("other_minus_unitigs", lambda x: int((x > DELTA).sum())))
            .reset_index())
    sp["comparison"] = sp.comparison.str.replace("unitigs - ", "", regex=False) + " - unitigs"
    sp.to_csv(OUT / "RR1_01_species_gaps.tsv", sep="\t", index=False)

    key = lambda r: r[(r.layer == "pooled") & (r.model_sel == "lightgbm") & (r.cv_strategy == "lineage_aware")]
    cols = ["comparison", "mechanism", "n", "n_species", "median", "ci_lo", "ci_hi", "p_wilcoxon_holm", "p_tost_holm", "equivalent"]
    print("== full data, pooled, LightGBM, strain-grouped ==")
    print(key(full)[cols].to_string(index=False))
    print("\n== without M. tuberculosis ==")
    print(key(nomtb)[cols].to_string(index=False))
    print("\n== per species, mutational, strain-grouped ==")
    print(sp[(sp.cv_strategy == "lineage_aware") & (sp.mechanism == "mutational")].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
