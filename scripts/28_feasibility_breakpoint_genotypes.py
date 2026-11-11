"""FEASIBILITY CHECK 2 (2026-10-14): what genotypes sit at the breakpoint? Fluoroquinolones as the test case.

Textbook expectation: one target-site (QRDR) mutation in gyrA/parC/gyrB/parE, or a plasmid-mediated qnr / aac(6')-Ib-cr
gene alone, gives low-level resistance near the breakpoint; two or more QRDR mutations give high-level resistance.
For quinolone cohorts outside M. tuberculosis we count, per isolate, AMRFinderPlus QRDR point mutations and PMQR genes,
and tabulate them by MIC position k relative to the cohort's breakpoint (0 = highest S dilution, +1 = lowest R).
Output: tables/feasibility_breakpoint_genotypes.tsv and a printed summary.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
QRDR = ("gyrA", "gyrB", "parC", "parE")
f = pd.read_parquet(ROOT / "data/derived/isolate_error_floor.parquet",
                    columns=["species", "antibiotic", "sample_id", "y_true", "k", "consensus_error", "lgbm_error"])
cov = pd.read_csv(ROOT / "data/derived/cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "drug_class_broad"]]
f = f.merge(cov)
f = f[(f.drug_class_broad == "Quinolones") & (f.species != "Mycobacterium_tuberculosis") & f.k.notna()]
out = []
for sp, g in f.groupby("species"):
    a = pd.read_csv(ROOT / f"data/external/AMRFinder/{sp}/amrfinder_results.tsv", sep="\t", dtype=str,
                    usecols=["Name", "Gene symbol", "Element type", "Element subtype", "Class"])
    a = a[(a["Element type"] == "AMR") & a.Class.fillna("").str.contains("QUINOLONE")]
    pt = a[(a["Element subtype"] == "POINT") & a["Gene symbol"].str.split("_").str[0].isin(QRDR)]
    n_mut = pt.groupby("Name").size()
    pmqr = set(a[(a["Element subtype"] != "POINT") & a["Gene symbol"].str.contains(r"^qnr|aac\(6'\)-Ib-cr|^qep|^oqx", regex=True)
                 & ~a["Gene symbol"].str.startswith("oqx")].Name)        # oqxAB is intrinsic in K. pneumoniae: excluded
    out.append(g.assign(n_qrdr=g.sample_id.map(n_mut).fillna(0).astype(int), pmqr=g.sample_id.isin(pmqr)))
d = pd.concat(out)
d["genotype"] = np.select([d.n_qrdr >= 2, d.n_qrdr == 1, d.pmqr], ["≥2 QRDR mutations", "1 QRDR mutation", "PMQR only"], "none")
d["genotype"] = np.where((d.n_qrdr == 1) & d.pmqr, "1 QRDR mutation + PMQR", d.genotype)
d["kc"] = d.k.clip(-3, 5)
tab = pd.crosstab([d.kc], d.genotype, normalize="index").round(3)
cnt = d.groupby("kc").size().rename("n")
print(f"quinolone cohorts: {d[['species', 'antibiotic']].drop_duplicates().shape[0]}; isolates with MIC: {len(d):,}")
print(pd.concat([cnt, tab], axis=1).to_string())
r = d[d.y_true == 1]
print("\nresistant isolates at +1 (lowest R dilution) vs >= +3:")
for lab, x in [("+1", r[r.k == 1]), (">= +3", r[r.k >= 3])]:
    print(f"  {lab}: n={len(x):,}; >=2 QRDR {np.mean(x.n_qrdr >= 2):.1%}; exactly 1 QRDR {np.mean(x.n_qrdr == 1):.1%}; "
          f"PMQR only {np.mean((x.n_qrdr == 0) & x.pmqr):.1%}; none {np.mean((x.n_qrdr == 0) & ~x.pmqr):.1%}")
e = r[r.k == 1]
print("\npersistent errors among resistant isolates at +1, by genotype:")
print(e.groupby("genotype").agg(n=("consensus_error", "size"), persistent_error=("consensus_error", "mean"),
                                lgbm_error=("lgbm_error", "mean")).round(3).to_string())
print("\nby species (resistant, >=2 QRDR share at +1 vs >= +3):")
for sp, x in r.groupby("species"):
    a1, a3 = x[x.k == 1], x[x.k >= 3]
    if len(a1) >= 30 and len(a3) >= 30:
        print(f"  {sp}: +1 {np.mean(a1.n_qrdr >= 2):.1%} (n={len(a1)}) vs >=+3 {np.mean(a3.n_qrdr >= 2):.1%} (n={len(a3)})")
d.groupby(["species", "kc", "genotype"]).size().rename("n").reset_index().to_csv(ROOT / "tables/feasibility_breakpoint_genotypes.tsv", sep="\t", index=False)
