"""Are the missed resistant isolates that no catalogue explains clustered in particular lineages? (error dive, follow-up to Q6)
LightGBM with unitigs, lineage-aware CV; resistant isolates only. Groups: correct; missed with a known determinant (ResFinder
call); missed without one ("uncatalogued misses"; also the subset that is not label-limited, i.e. MIC known and neither
borderline nor conflicting).
(1) Concentration: per cohort with >= 10 uncatalogued misses, the number of distinct lineages they fall in, against 5,000
    random draws of the same number of resistant isolates from the cohort (one-sided permutation P that they are in fewer
    lineages; BH across cohorts); also the share in the single largest lineage. Misses with a known determinant as a comparison.
(2) Rarity: number of resistant isolates in the isolate's own lineage (its resistant "relatives" in the cohort), uncatalogued
    misses vs correctly called resistant isolates; per-cohort medians and a paired Wilcoxon test across cohorts.
Outputs: tables/UC_clustering_by_cohort.tsv, tables/UC_lineage_size.tsv
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, false_discovery_control

ROOT = Path(__file__).resolve().parents[1]
src = (ROOT / "scripts/34_error_attribution_feasibility.py").read_text().split("def classify")[0]
exec(src.replace("Path(__file__).resolve().parents[1]", f'Path("{ROOT}")'))
cl = pd.read_parquet(ROOT / "data/derived/isolate_clusters.parquet")
R = d[d.y_true == 1].merge(cl, on=["species", "antibiotic", "sample_id"], how="left")
lab = R.conflict.fillna(False).astype(bool) | R.border.fillna(False).astype(bool)
R["group"] = np.select([R.pred_lineage == 1, R.det_R.fillna(False).astype(bool)], ["correct", "missed, known determinant"], "missed, uncatalogued")
R["uncat_notlabel"] = (R.group == "missed, uncatalogued") & R.has_mic & ~lab
rng = np.random.default_rng(20261020)
B = 5000
rows = []
for (sp, ab), g in R.groupby(["species", "antibiotic"]):
    lin = g.cluster.astype(str).to_numpy()
    codes, inv = np.unique(lin, return_inverse=True)
    sizeR = pd.Series(lin).map(pd.Series(lin).value_counts()).to_numpy()
    for grp, mask in [("missed, uncatalogued", (g.group == "missed, uncatalogued").to_numpy()),
                      ("missed, uncatalogued, not label-limited", g.uncat_notlabel.to_numpy()),
                      ("missed, known determinant", (g.group == "missed, known determinant").to_numpy())]:
        n = int(mask.sum())
        if n < 10:
            continue
        k_obs = len(np.unique(inv[mask]))
        top_obs = np.bincount(inv[mask]).max() / n
        perm = np.array([len(np.unique(rng.choice(inv, n, replace=False))) for _ in range(B)])
        rows.append(dict(species=sp, antibiotic=ab, group=grp, n_misses=n, n_resistant=len(g), lineages_resistant=len(codes),
                         lineages_obs=k_obs, lineages_exp=perm.mean(), ratio=k_obs / perm.mean(),
                         p_fewer=(np.sum(perm <= k_obs) + 1) / (B + 1), top_lineage_share=top_obs,
                         median_relatives_misses=np.median(sizeR[mask]),
                         median_relatives_correct=np.median(sizeR[(g.group == "correct").to_numpy()]) if (g.group == "correct").any() else np.nan))
T = pd.DataFrame(rows)
for grp, idx in T.groupby("group").groups.items():
    T.loc[idx, "q"] = false_discovery_control(T.loc[idx, "p_fewer"].to_numpy(), method="bh")
T.to_csv(ROOT / "tables/UC_clustering_by_cohort.tsv", sep="\t", index=False)

pd.set_option("display.width", 220)
for grp, g in T.groupby("group"):
    dd = np.log2(g.median_relatives_misses / g.median_relatives_correct).dropna()
    print(f"\n{grp}: {len(g)} cohorts with >= 10 misses")
    print(f"  in fewer lineages than random resistant isolates: median ratio observed/expected {g.ratio.median():.2f}; "
          f"significant (q < 0.05) in {int((g.q < 0.05).sum())} of {len(g)} cohorts")
    print(f"  median share in the single largest lineage: {g.top_lineage_share.median():.2f}")
    print(f"  resistant relatives in own lineage, misses vs correct: median per-cohort log2 ratio {dd.median():.2f}; "
          f"Wilcoxon P = {wilcoxon(dd[dd != 0]).pvalue if (dd != 0).sum() > 5 else np.nan:.2g}; lower in {(dd < 0).mean():.0%} of cohorts")
    print(g.groupby("species").agg(cohorts=("ratio", "size"), ratio=("ratio", "median"), sig=("q", lambda q: int((q < 0.05).sum())),
                                   top=("top_lineage_share", "median")).round(2).to_string())
