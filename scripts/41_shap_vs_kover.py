"""Does LightGBM (SHAP) select the same biology as Kover? (SHAP section, step 2c-2d.)
Kover and LightGBM were trained on the same feature matrices, so feature IDs are directly comparable.
Unit = run: cohort x representation x CV scheme (16 cohorts x 4 representations x 2 CV; E. coli sulfisoxazole unitigs missing).
(1) Is LightGBM's top SHAP feature a known determinant of the drug? Share by matched vs mismatched representation and CV,
    alongside Kover's share of folds whose top rule is a known determinant in the same runs (Fig 4e definition).
    Known determinant within the top 5 / 10 SHAP features as well. Data for the mixed model -> R/shap_glmm.R.
(2) Direct agreement: Kover's modal top rule (most frequent over the five folds) - is it LightGBM's rank-1 SHAP feature,
    or within its top 5 / 10 / 20? Same category (known determinant or not) for the two models' top feature?
(3) Lineage reliance: share of SHAP importance (sum of mean |SHAP| over the top 20 features) carried by known determinants,
    lineage-aware vs random CV, paired by cohort x representation.
Outputs: tables/SHAP_vs_kover_runs.tsv, tables/SHAP_vs_kover_summary.tsv, tables/SHAP_known_share_by_cv.tsv
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
s = pd.read_csv(ROOT / "tables/SHAP_top_features_classified.tsv", sep="\t")
k = pd.read_csv(ROOT / "tables/C_kover_marker_known.tsv", sep="\t").rename(columns={"rep": "representation", "cv": "cv_strategy"})
K = ["species", "antibiotic", "representation", "cv_strategy"]
k = k.merge(s[K].drop_duplicates(), on=K)
s["known"] = s.category == "known determinant"

runs = []
for key, g in s.groupby(K):
    g = g.sort_values("rank")
    kv = k.set_index(K).loc[[key]] if key in k.set_index(K).index else None
    row = dict(zip(K, key), mechanism=g.mechanism.iloc[0], match=bool(g.match.iloc[0]),
               shap_top1_known=bool(g.known.iloc[0]), shap_top1_category=g.category.iloc[0], shap_top1=g.feature.iloc[0],
               shap_top1_names=g.names.iloc[0], shap_top1_amr=g.amr.iloc[0],
               shap_known_in_top5=bool(g.known.head(5).any()), shap_known_in_top10=bool(g.known.head(10).any()),
               shap_first_known_rank=int(g[g.known]["rank"].min()) if g.known.any() else np.nan)
    if kv is not None:
        tops = kv.top.dropna()
        row.update(kover_known_share=(kv.category == "known determinant").mean(), kover_folds=len(kv))
        if len(tops):
            modal = tops.value_counts().index[0]
            ranks = g.set_index("feature")["rank"]
            r_ = ranks.get(modal, np.nan)
            row.update(kover_modal_top=modal, kover_modal_folds=int((tops == modal).sum()),
                       kover_modal_category=kv[kv.top == modal].category.iloc[0],
                       kover_modal_shap_rank=r_, agree_rank1=r_ == 1, agree_top5=r_ <= 5, agree_top10=r_ <= 10, agree_top20=r_ <= 20,
                       same_category=(kv[kv.top == modal].category.iloc[0] == "known determinant") == bool(g.known.iloc[0]))
    runs.append(row)
R = pd.DataFrame(runs)
R.to_csv(ROOT / "tables/SHAP_vs_kover_runs.tsv", sep="\t", index=False)

summ = []
for (cv, m), g in R.groupby(["cv_strategy", "match"]):
    summ.append(dict(cv=cv, match=m, runs=len(g), shap_top1_known=g.shap_top1_known.mean(), shap_known_top5=g.shap_known_in_top5.mean(),
                     shap_known_top10=g.shap_known_in_top10.mean(), kover_top_known=g.kover_known_share.mean(),
                     agree_rank1=g.agree_rank1.mean(), agree_top5=g.agree_top5.mean(), agree_top10=g.agree_top10.mean(),
                     agree_top20=g.agree_top20.mean(), same_category=g.same_category.mean()))
S = pd.DataFrame(summ)
S.to_csv(ROOT / "tables/SHAP_vs_kover_summary.tsv", sep="\t", index=False)

# (3) share of top-20 SHAP importance on known determinants, by CV
t20 = s[s["rank"] <= 20]
sh = t20.groupby(K).apply(lambda g: g.mean_abs_shap[g.known].sum() / g.mean_abs_shap.sum(), include_groups=False).rename("known_share").reset_index()
w = sh.pivot_table(index=["species", "antibiotic", "representation"], columns="cv_strategy", values="known_share").dropna()
w = w.reset_index().merge(R[["species", "antibiotic", "representation", "match"]].drop_duplicates(), on=["species", "antibiotic", "representation"])
w.to_csv(ROOT / "tables/SHAP_known_share_by_cv.tsv", sep="\t", index=False)

pd.set_option("display.width", 220)
print(S.round(3).to_string(index=False))
print("\nruns:", len(R), "| with Kover:", R.kover_folds.notna().sum())
for m, g in w.groupby("match"):
    d = g.lineage_aware - g.random
    print(f"match={m}: share of top-20 SHAP importance on known determinants, lineage-aware {g.lineage_aware.median():.3f} vs random "
          f"{g.random.median():.3f}; median paired diff {d.median():+.3f}, Wilcoxon P={stats.wilcoxon(d[d != 0]).pvalue if (d != 0).sum() > 5 else np.nan:.2g} (n={len(g)})")
