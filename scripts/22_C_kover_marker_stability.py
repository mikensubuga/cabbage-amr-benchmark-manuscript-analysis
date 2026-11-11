"""Storyline C: does Kover pick the same genomic marker when different lineages are held out?

For every completed Kover cell (manifest status OK), reads the rules learned in each outer fold.
  model "kover"       = release kover_cv (rule count chosen by nested CV; 0-10 rules per fold)
  model "kover_bound" = release kover_bound (bound selection; ~always 1 rule)
Per cell:
  n_same     : folds whose most important rule (highest Kover importance) is the cell's most common one.
               A fold with no rule (constant prediction) counts as "no marker" and never agrees.
  jaccard    : mean pairwise Jaccard overlap of the folds' rule sets (feature + presence/absence).
  top_in_all : the most common top feature is in the rule set of every fold.
  mean_rules : mean number of rules per fold.
Output: tables/C_kover_marker_stability.tsv
"""
from itertools import combinations
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
REL = ROOT / "amr_benchmark_results_v2"
NAMES = {"kover_cv": "kover", "kover_bound": "kover_bound"}

man = pd.read_csv(REL / "MANIFEST_completeness.tsv", sep="\t")
for c in man.select_dtypes(["object", "string"]):
    man[c] = man[c].str.replace(r"\s+", "", regex=True)
man = man[man.model.isin(NAMES) & (man.status == "OK")]
cov = pd.read_csv(ROOT / "data/derived/cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "mechanism"]]

rows = []
for r in man.itertuples():
    d = REL / "results" / r.species / r.antibiotic / r.representation / r.model / r.cv_strategy / r.run_id
    tops, sets, nr = [], [], []
    for k in range(int(r.observed_folds)):
        f = d / f"kover_rules_fold{k}.json"
        rules = json.load(open(f))["rules"] if f.exists() else []
        tops.append(max(rules, key=lambda x: x["importance"])["feature"] if rules else None)
        sets.append({(x["feature"], x["condition"]) for x in rules})
        nr.append(len(rules))
    named = pd.Series([t for t in tops if t is not None])
    top, n_same = (named.value_counts().index[0], int(named.value_counts().iloc[0])) if len(named) else (None, 0)
    jac = np.mean([len(a & b) / len(a | b) if (a | b) else 0.0 for a, b in combinations(sets, 2)])
    rows.append(dict(species=r.species, antibiotic=r.antibiotic, rep=r.representation, cv=r.cv_strategy,
                     model=NAMES[r.model], n_same=n_same, n_folds=int(r.observed_folds), jaccard=jac,
                     top_in_all=bool(top) and all(top in {f for f, _ in s} for s in sets), mean_rules=np.mean(nr)))
out = pd.DataFrame(rows).merge(cov, on=["species", "antibiotic"])
out.to_csv(ROOT / "tables/C_kover_marker_stability.tsv", sep="\t", index=False)
la = out[(out.cv == "lineage_aware") & (out.n_folds == 5)]
print(la.groupby(["model", "rep"]).agg(cohorts=("n_same", "size"), same_5of5=("n_same", lambda s: (s == 5).mean()),
                                       same_4plus=("n_same", lambda s: (s >= 4).mean()), jaccard=("jaccard", "mean"),
                                       mean_rules=("mean_rules", "mean")).round(2).to_string())
