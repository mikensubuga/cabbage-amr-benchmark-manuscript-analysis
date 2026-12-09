"""RR1_07: do the 46 capped cohorts differ from the other 104? (handoff task 2, co-author comment)
Capped = cohort larger than its species cap before capping (amr_benchmark_results_v2/metadata/cohorts_index_full.tsv, n_total,
written by the server cohort builder); checked against n at the cap in data/precomputed/R1_cohorts.tsv (5,000 E. coli; 10,000 S. enterica, M. tuberculosis).
Per cohort: LightGBM + unitigs F1-macro under random and strain-grouped CV (data/derived/analysis_cells.parquet), loss =
random - strain-grouped, % resistant, resistant isolates, mechanism (v5, scripts/class_map.py).
Tests: two-sided Wilcoxon rank-sum (here) and a linear mixed model with species as random intercept (RR1_07_capped_lmm.R).
Learning-curve check: for the 12 training-size cohorts, the full training set (100%) relative to the cohort before capping.
Reads only; writes review_r1/tables/RR1_07_*.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

W = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(W / "scripts"))
from class_map import load_class_mapping  # noqa: E402

OUT = W / "review_r1" / "tables"
CAP = {"Escherichia_coli": 5000, "Salmonella_enterica": 10000, "Mycobacterium_tuberculosis": 10000}
key = lambda s: s.astype(str).str.strip().str.lower().str.replace(r"[\s/-]+", "_", regex=True)

coh = pd.read_csv(W / "data" / "precomputed" / "R1_cohorts.tsv", sep="\t")[["species", "antibiotic", "n", "n_R", "pct_R"]]
man = pd.read_csv(W / "amr_benchmark_results_v2" / "metadata" / "cohorts_index_full.tsv", sep="\t").rename(columns={"n_total": "n_full", "n_resistant": "R_full"})
man["species"] = man.species.str.replace(" ", "_")
man["cap"] = man.species.map(CAP)
for d in (coh, man):
    d["k"] = key(d.species) + "|" + key(d.antibiotic)
coh = coh.merge(man[["k", "cap", "n_full", "R_full"]], on="k", how="left", validate="one_to_one")
assert coh.n_full.notna().all()
coh["capped"] = coh.n_full > coh.cap   # NaN cap (uncapped species) compares False
coh["at_cap"] = coh.species.map(CAP).eq(coh.n)
cm = load_class_mapping()
cm["k"] = key(cm.species) + "|" + key(cm.antibiotic)
coh = coh.merge(cm[["k", "mechanism"]], on="k", how="left", validate="one_to_one")
assert coh.mechanism.notna().all() and len(coh) == 150

cells = pd.read_parquet(W / "data" / "derived" / "analysis_cells.parquet",
                        filters=[("model", "==", "lightgbm"), ("representation", "==", "unitigs")],
                        columns=["species", "antibiotic", "cv_strategy", "f1_macro"])
f1 = cells.pivot_table(index=["species", "antibiotic"], columns="cv_strategy", values="f1_macro").reset_index()
f1["k"] = key(f1.species) + "|" + key(f1.antibiotic)
coh = coh.merge(f1[["k", "random", "lineage_aware"]], on="k", how="left", validate="one_to_one")
coh = coh.rename(columns={"random": "f1_random", "lineage_aware": "f1_strain_grouped"})
coh["loss"] = coh.f1_random - coh.f1_strain_grouped
assert coh[["f1_random", "f1_strain_grouped"]].notna().all().all()
coh.drop(columns="k").to_csv(OUT / "RR1_07_cohorts.tsv", sep="\t", index=False)

# --- checks on the definition --------------------------------------------------
chk = [("capped (cohort index: n before capping > cap)", int(coh.capped.sum())),
       ("n at the cap (R1_cohorts)", int(coh.at_cap.sum())),
       ("capped and at the cap", int((coh.capped & coh.at_cap).sum())),
       ("capped but n below the cap", int((coh.capped & ~coh.at_cap).sum())),
       ("capped-species cohorts below the cap (kept whole)", int((coh.species.isin(CAP) & ~coh.capped).sum()))]
for sp in CAP:
    chk.append((f"capped: {sp}", int((coh.capped & (coh.species == sp)).sum())))
chk.append(("check: median LightGBM unitigs F1 random (published 0.929)", round(coh.f1_random.median(), 3)))
chk.append(("check: median LightGBM unitigs F1 strain-grouped (published 0.886)", round(coh.f1_strain_grouped.median(), 3)))
pd.DataFrame(chk, columns=["check", "value"]).to_csv(OUT / "RR1_07_cap_definition.tsv", sep="\t", index=False)

# --- descriptives and rank-sum tests ---------------------------------------------
rows = []
vars_ = {"f1_random": "F1-macro, random CV", "f1_strain_grouped": "F1-macro, strain-grouped CV",
         "loss": "Loss in F1-macro (random - strain-grouped)", "pct_R": "% resistant", "n_R": "Resistant isolates",
         "n": "Isolates (benchmark)"}
for sub, d in [("all species", coh), ("E. coli, S. enterica, M. tuberculosis only", coh[coh.species.isin(CAP)])]:
    a, b = d[d.capped], d[~d.capped]
    for v, lab in vars_.items():
        p = mannwhitneyu(a[v], b[v], alternative="two-sided").pvalue
        rows.append(dict(comparison=sub, variable=lab, n_capped=len(a), n_other=len(b),
                         median_capped=a[v].median(), q25_capped=a[v].quantile(.25), q75_capped=a[v].quantile(.75),
                         median_other=b[v].median(), q25_other=b[v].quantile(.25), q75_other=b[v].quantile(.75),
                         ranksum_p=p))
desc = pd.DataFrame(rows)
desc.to_csv(OUT / "RR1_07_capped_vs_other.tsv", sep="\t", index=False)
mech = pd.crosstab(coh.capped.map({True: "capped", False: "other"}), coh.mechanism)
mech.to_csv(OUT / "RR1_07_mechanism_mix.tsv", sep="\t")

# --- learning-curve cohorts: is "all of the training data" below the cohort's full size? ------------------
lc = pd.read_csv(W / "tables" / "LC_all_results.tsv", sep="\t")
full_fit = lc[(lc.scheme == "full") & (lc.frac == 1.0)].groupby(["species", "antibiotic"]).n_train.mean().rename("n_train_100pct")
ls = pd.read_csv(W / "tables" / "LC_summary.tsv", sep="\t")[["species", "antibiotic", "representation", "f1_gain_last_doubling", "f1_full"]]
ls = ls.merge(full_fit.reset_index(), on=["species", "antibiotic"])
ls["k"] = key(ls.species) + "|" + key(ls.antibiotic)
ls = ls.merge(coh[["k", "capped", "n", "n_full", "n_R", "R_full"]], on="k", how="left", validate="one_to_one").drop(columns="k")
ls["train_share_of_benchmark_cohort"] = ls.n_train_100pct / ls.n
ls["train_share_of_cohort_before_cap"] = ls.n_train_100pct / ls.n_full
ls.to_csv(OUT / "RR1_07_learning_curve_cap.tsv", sep="\t", index=False)

pd.set_option("display.width", 250)
print(pd.DataFrame(chk, columns=["check", "value"]).to_string(index=False))
print(desc.round(4).to_string(index=False))
print(mech)
print(ls.round(3).to_string(index=False))
