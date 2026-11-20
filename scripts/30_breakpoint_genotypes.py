"""What sits at the breakpoint? Genotypes of isolates by MIC position (k = doubling dilutions from the cohort's breakpoint;
0 = highest susceptible dilution, +1 = lowest resistant dilution), and the error floor by genotype.

(1) Fluoroquinolones (outside M. tuberculosis; nalidixic acid excluded, see below): per isolate, AMRFinderPlus QRDR point mutations (gyrA, gyrB, parC, parE)
    and plasmid-mediated quinolone resistance genes (qnr, aac(6')-Ib-cr, qep; oqxAB excluded as intrinsic). Genotypes:
    none < PMQR only < 1 QRDR mutation (with or without PMQR) < >= 2 QRDR mutations (stepwise model of resistance).
(2) All drug classes (outside M. tuberculosis): number of drug-specific determinants per isolate (scripts/drug_determinants.py
    rules; elements in >= 50% of the cohort's susceptible isolates treated as intrinsic): 0, 1 or >= 2.
Error outcomes: persistent error (all 16 ML configurations wrong, random CV) and LightGBM-unitigs error.
Outputs: data/derived/breakpoint_genotypes.parquet; tables/BG_quinolone_by_k.tsv, BG_error_by_genotype.tsv,
         BG_tests.tsv (cohort-stratified Mantel-Haenszel ORs), BG_allclass_by_k.tsv.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from stats_utils import mh_full  # noqa: E402
from drug_determinants import CLS, drug_rule  # noqa: E402

QRDR = ("gyrA", "gyrB", "parC", "parE")
GENO = ["none", "PMQR only", "1 QRDR mutation", "≥2 QRDR mutations"]


def wilson(k, n, z=1.96):
    if n == 0:
        return np.nan, np.nan
    p = k / n; d = 1 + z ** 2 / n; c = p + z ** 2 / (2 * n); h = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2))
    return (c - h) / d, (c + h) / d


f = pd.read_parquet(ROOT / "data/derived/isolate_error_floor.parquet",
                    columns=["species", "antibiotic", "sample_id", "y_true", "k", "consensus_error", "lgbm_error"])
cov = pd.read_csv(ROOT / "data/derived/cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "drug_class_broad"]]
f = f.merge(cov)
f = f[(f.species != "Mycobacterium_tuberculosis") & f.k.notna() & f.drug_class_broad.isin(CLS)].copy()
f["cohort"] = f.species + " " + f.antibiotic

parts = []
for sp, g in f.groupby("species"):
    a = pd.read_csv(ROOT / f"data/external/AMRFinder/{sp}/amrfinder_results.tsv", sep="\t", dtype=str,
                    usecols=["Name", "Gene symbol", "Element type", "Element subtype", "Class", "Subclass"])
    a = a[(a["Element type"] == "AMR") & (a.Class != "EFFLUX")].fillna({"Subclass": "", "Class": ""})
    q = a[a.Class.str.contains("QUINOLONE")]
    n_qrdr = q[(q["Element subtype"] == "POINT") & q["Gene symbol"].str.split("_").str[0].isin(QRDR)].groupby("Name").size()
    pmqr = set(q[(q["Element subtype"] != "POINT") & q["Gene symbol"].str.contains(r"^qnr|aac\(6'\)-Ib-cr|^qep", regex=True)].Name)
    for ab, h in g.groupby("antibiotic"):
        cls = h.drug_class_broad.iloc[0]
        rule = drug_rule(ab, cls, sp)
        if rule is None:
            su = set(a[a.Class.str.contains("SULFONAMIDE")].Name); tm = set(a[a.Class.str.contains("TRIMETHOPRIM")].Name)
            hit = a[a.Name.isin(su & tm) & (a.Class.str.contains("SULFONAMIDE") | a.Class.str.contains("TRIMETHOPRIM"))]
        else:
            hit = a[pd.Series([rule(c, sc) for c, sc in zip(a.Class, a.Subclass)], index=a.index)]
        s_ids = set(h[h.y_true == 0].sample_id)
        prev = hit[hit.Name.isin(s_ids)].groupby("Gene symbol").Name.nunique() / max(len(s_ids), 1)
        hit = hit[~hit["Gene symbol"].isin(prev[prev >= 0.5].index)]
        n_det = hit.groupby("Name")["Gene symbol"].nunique()
        parts.append(h.assign(n_det=h.sample_id.map(n_det).fillna(0).astype(int),
                              n_qrdr=h.sample_id.map(n_qrdr).fillna(0).astype(int), pmqr=h.sample_id.isin(pmqr)))
d = pd.concat(parts)
d["geno_q"] = np.select([d.n_qrdr >= 2, d.n_qrdr == 1, d.pmqr], GENO[::-1][:3], "none")
d["det_cat"] = np.select([d.n_det >= 2, d.n_det == 1], ["≥2 determinants", "1 determinant"], "no determinant")
d.to_parquet(ROOT / "data/derived/breakpoint_genotypes.parquet", index=False)

# (1) fluoroquinolones: genotype composition by k
# nalidixic acid (a non-fluorinated quinolone) is excluded: one gyrA mutation already gives high-level resistance to it,
# so the stepwise model applies to fluoroquinolones only
q = d[(d.drug_class_broad == "Quinolones") & (d.antibiotic != "nalidixic_acid")].assign(kc=lambda x: x.k.clip(-3, 5))
rows = []
for kc, g in q.groupby("kc"):
    for ge in GENO:
        kk = int((g.geno_q == ge).sum()); lo, hi = wilson(kk, len(g))
        rows.append(dict(k=kc, genotype=ge, n=len(g), share=kk / len(g), lo=lo, hi=hi))
pd.DataFrame(rows).to_csv(ROOT / "tables/BG_quinolone_by_k.tsv", sep="\t", index=False)

# error at the lowest resistant dilution by genotype (fluoroquinolones) and by determinant count (all classes)
err = []
for lab, x, col, levels in [("fluoroquinolones", q[(q.y_true == 1) & (q.k == 1)], "geno_q", GENO),
                            ("all classes", d[(d.y_true == 1) & (d.k == 1)], "det_cat", ["no determinant", "1 determinant", "≥2 determinants"])]:
    for lv in levels:
        g = x[x[col] == lv]
        for out in ["consensus_error", "lgbm_error"]:
            kk = int(g[out].sum()); lo, hi = wilson(kk, len(g))
            err.append(dict(scope=lab, genotype=lv, outcome=out, n=len(g), rate=kk / max(len(g), 1), lo=lo, hi=hi))
pd.DataFrame(err).to_csv(ROOT / "tables/BG_error_by_genotype.tsv", sep="\t", index=False)

# tests: cohort-stratified Mantel-Haenszel ORs
def mh(df, expo, outc):
    t = []
    for _, g in df.groupby("cohort"):
        a_ = int((g[expo] & g[outc]).sum()); b_ = int((g[expo] & ~g[outc]).sum()); c_ = int((~g[expo] & g[outc]).sum()); d_ = int((~g[expo] & ~g[outc]).sum())
        if min(a_ + b_, c_ + d_) > 0 and min(a_ + c_, b_ + d_) > 0:
            t.append([[a_, b_], [c_, d_]])
    return (len(t), *mh_full(t)) if t else (0, np.nan, np.nan, np.nan, np.nan, np.nan)


tests = []
rq = q[q.y_true == 1].assign(at_bp=lambda x: x.k == 1, high=lambda x: x.n_qrdr >= 2)
rq2 = rq[(rq.k == 1) | (rq.k >= 3)]
tests.append(("FQ resistant: >=2 QRDR mutations at +1 vs >= +3 (OR for >=2 QRDR, at +1)", *mh(rq2, "at_bp", "high")))
e1 = rq[rq.k == 1].assign(low=lambda x: x.n_qrdr < 2, err=lambda x: x.consensus_error.astype(bool))
tests.append(("FQ resistant at +1: persistent error, <2 vs >=2 QRDR mutations", *mh(e1, "low", "err")))
ra = d[(d.y_true == 1)].assign(at_bp=lambda x: x.k == 1, multi=lambda x: x.n_det >= 2)
tests.append(("All classes resistant: >=2 determinants at +1 vs >= +3", *mh(ra[(ra.k == 1) | (ra.k >= 3)], "at_bp", "multi")))
e2 = ra[ra.k == 1].assign(nodet=lambda x: x.n_det == 0, err=lambda x: x.consensus_error.astype(bool))
tests.append(("All classes resistant at +1: persistent error, no determinant vs any", *mh(e2, "nodet", "err")))
e2[["species", "antibiotic", "sample_id", "nodet", "err"]].to_parquet(ROOT / "data/derived/bg_resistant_at_breakpoint.parquet", index=False)  # read by 58
tt = pd.DataFrame(tests, columns=["test", "cohorts", "mh_or", "lo", "hi", "cmh_p", "breslow_day_p"])
tt.to_csv(ROOT / "tables/BG_tests.tsv", sep="\t", index=False)

# (2) all classes: determinant count among resistant isolates by k, by class
al = d[d.y_true == 1].assign(kc=lambda x: x.k.clip(1, 5)).groupby(["drug_class_broad", "kc"]).agg(
    n=("n_det", "size"), mean_det=("n_det", "mean"), share_none=("n_det", lambda s: (s == 0).mean()),
    share_multi=("n_det", lambda s: (s >= 2).mean())).reset_index()
al.to_csv(ROOT / "tables/BG_allclass_by_k.tsv", sep="\t", index=False)

pd.set_option("display.width", 220)
print(f"fluoroquinolone cohorts {q.cohort.nunique()}, isolates {len(q):,}; all-class cohorts {d.cohort.nunique()}, isolates {len(d):,}")
print(pd.DataFrame(err).round(3).to_string(index=False))
print(tt.round(4).to_string(index=False))
print(al[al.n >= 100].round(3).to_string(index=False))
