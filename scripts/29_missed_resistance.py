"""Why is resistance missed? Very major errors split by whether the genome carries a known determinant of the drug.

For every resistant isolate (by phenotype) in every cohort, under random and lineage-aware CV:
  missed  = predicted susceptible by the model (LightGBM unitigs; LightGBM gene copy number as a robustness check)
  det     = the genome carries a known determinant of THIS drug:
              six species: an AMRFinderPlus element whose drug-level subclass confers resistance to the drug
                           (e.g. CEPHALOSPORIN for cefotaxime, CARBAPENEM for meropenem, GENTAMICIN for gentamicin;
                           trimethoprim-sulfamethoxazole needs a sul AND a dfr gene), or a point mutation in a gene named in
                           the cohort's curated mechanism annotation; elements present in >= 50% of the cohort's
                           susceptible isolates are treated as intrinsic and not counted (efflux class excluded);
              M. tuberculosis: AMRFinderPlus reports no TB mutations, so ResFinder/PointFinder's resistance call for the
                           drug is used (PointFinder calls resistance only for catalogued mutations).
Groups of missed resistant isolates: "missed despite a known determinant" vs "unexplained by current catalogues".
Outputs (tables/):
  missed_resistance_isolates.parquet (data/derived)  isolate-level table
  MR_summary.tsv            pooled shares with cohort-cluster bootstrap 95% CIs, by CV x species group / basis / species
  MR_association.tsv        cohort-stratified Mantel-Haenszel OR for being missed: no determinant vs determinant
  MR_specificity.tsv        per cohort: share of susceptible isolates carrying a counted determinant
  MR_robustness.tsv         share with determinant under alternative intrinsic thresholds and for LightGBM gene_cn
  MR_resfinder_agreement.tsv  among missed-with-determinant isolates, share that ResFinder calls resistant
"""
from pathlib import Path
import re
import sys
import numpy as np
import pandas as pd
from class_map import load_class_mapping

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from stats_utils import mh_full  # noqa: E402

from drug_determinants import CLS, PEN, CARB, MRSA, drug_rule  # noqa: E402
THRESHOLDS = [0.5, 0.2, 1.01]   # intrinsic cut-off: main, stricter, none
RNG = np.random.default_rng(20261014)


cov = pd.read_csv(ROOT / "data/derived/cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "drug_class_broad", "mechanism"]]
cm = load_class_mapping().assign(species=lambda d: d.species.str.replace(" ", "_"))
norm = lambda s: s.str.lower().str.replace(r"[^a-z0-9]", "", regex=True)
cov = cov.assign(k=norm(cov.antibiotic)).merge(cm.assign(k=norm(cm.antibiotic))[["species", "k", "key_resistance_mechanisms"]],
                                               on=["species", "k"], how="left").drop(columns="k")
pred = pd.read_parquet(ROOT / "data/derived/predictions_long.parquet",
                       filters=[("model", "in", ["lightgbm", "resfinder"]), ("representation", "in", ["unitigs", "gene_cn"])],
                       columns=["sample_id", "y_true", "y_pred", "species", "antibiotic", "cv_strategy", "model", "representation"])
lg = pred[(pred.model == "lightgbm") & (pred.representation == "unitigs")]
lg_cn = pred[(pred.model == "lightgbm") & (pred.representation == "gene_cn")][["species", "antibiotic", "cv_strategy", "sample_id", "y_pred"]].rename(columns={"y_pred": "y_pred_cn"})
rf = pred[(pred.model == "resfinder") & (pred.representation == "unitigs") & (pred.cv_strategy == "random")][["species", "antibiotic", "sample_id", "y_pred"]].rename(columns={"y_pred": "resfinder_R"})

carriers = {}      # (species, antibiotic, threshold) -> set of sample ids
spec_rows = []
for sp, cs in cov.groupby("species"):
    if sp == "Mycobacterium_tuberculosis":
        for r in cs.itertuples():
            ids = set(rf[(rf.species == sp) & (rf.antibiotic == r.antibiotic) & (rf.resfinder_R == 1)].sample_id)
            for t in THRESHOLDS:
                carriers[(sp, r.antibiotic, t)] = ids
        continue
    a = pd.read_csv(ROOT / f"data/external/AMRFinder/{sp}/amrfinder_results.tsv", sep="\t", dtype=str,
                    usecols=["Name", "Gene symbol", "Element type", "Element subtype", "Class", "Subclass"])
    a = a[(a["Element type"] == "AMR") & (a.Class != "EFFLUX")].fillna({"Subclass": "", "Class": ""})
    a["gene"] = a["Gene symbol"].str.split("_").str[0].str.lower()
    for r in cs.itertuples():
        if r.drug_class_broad not in CLS:
            continue
        genes = {t.lower() for t in re.split(r"[^A-Za-z0-9]+", str(r.key_resistance_mechanisms)) if re.fullmatch(r"[a-z]{3,4}[A-Z][A-Za-z0-9]*", t)}
        rule = drug_rule(r.antibiotic, r.drug_class_broad, sp)
        if rule is None:
            su = set(a[a.Class.str.contains("SULFONAMIDE")].Name); tm = set(a[a.Class.str.contains("TRIMETHOPRIM")].Name)
            hit = a[a.Name.isin(su & tm) & (a.Class.str.contains("SULFONAMIDE") | a.Class.str.contains("TRIMETHOPRIM"))]
        else:
            hit = a[pd.Series([rule(c, sc) for c, sc in zip(a.Class, a.Subclass)], index=a.index)
                    | ((a["Element subtype"] == "POINT") & a.gene.isin(genes))]
        coh = lg[(lg.species == sp) & (lg.antibiotic == r.antibiotic) & (lg.cv_strategy == "random")]
        s_ids = set(coh[coh.y_true == 0].sample_id)
        prev_s = hit[hit.Name.isin(s_ids)].groupby("Gene symbol").Name.nunique() / max(len(s_ids), 1)
        for t in THRESHOLDS:
            keep = hit[~hit["Gene symbol"].isin(prev_s[prev_s >= t].index)]
            carriers[(sp, r.antibiotic, t)] = set(keep.Name)
        c_main = carriers[(sp, r.antibiotic, 0.5)]
        spec_rows.append(dict(species=sp, antibiotic=r.antibiotic, n_S=len(s_ids), s_carry=len(s_ids & c_main) / max(len(s_ids), 1),
                              r_carry=len(set(coh[coh.y_true == 1].sample_id) & c_main) / max((coh.y_true == 1).sum(), 1)))
pd.DataFrame(spec_rows).to_csv(ROOT / "tables/MR_specificity.tsv", sep="\t", index=False)

# ---- isolate-level table of resistant isolates ----------------------------------------------------------------
R = lg[lg.y_true == 1].merge(lg_cn, on=["species", "antibiotic", "cv_strategy", "sample_id"], how="left") \
      .merge(rf, on=["species", "antibiotic", "sample_id"], how="left").merge(cov[["species", "antibiotic", "mechanism", "drug_class_broad"]])
R = R[[(s, a, 0.5) in carriers for s, a in zip(R.species, R.antibiotic)]]
for t in THRESHOLDS:
    R[f"det_{t}"] = [sid in carriers[(s, a, t)] for s, a, sid in zip(R.species, R.antibiotic, R.sample_id)]
R["det"] = R["det_0.5"]
R["missed"] = R.y_pred == 0
R["missed_cn"] = R.y_pred_cn == 0
R["group"] = np.where(R.species == "Mycobacterium_tuberculosis", "M. tuberculosis (ResFinder/PointFinder)", "Six species (AMRFinderPlus)")
R["cohort"] = R.species + " " + R.antibiotic
R.to_parquet(ROOT / "data/derived/missed_resistance_isolates.parquet", index=False)


def share_ci(df, col="det", B=2000):
    """Pooled share of `col` among missed isolates, 95% CI by resampling cohorts within species."""
    m = df[df.missed]
    if m.empty:
        return np.nan, np.nan, np.nan
    by = m.groupby(["species", "cohort"])[col].agg(["sum", "size"]).reset_index()
    est = by["sum"].sum() / by["size"].sum()
    boots = []
    for _ in range(B):
        parts = [g.sample(len(g), replace=True, random_state=int(RNG.integers(1e9))) for _, g in by.groupby("species")]
        bb = pd.concat(parts); boots.append(bb["sum"].sum() / bb["size"].sum())
    return est, *np.percentile(boots, [2.5, 97.5])


rows = []
for cv in ["lineage_aware", "random"]:
    x = R[R.cv_strategy == cv]
    for level, keys in [("group", "group"), ("basis", "mechanism"), ("species", "species")]:
        for k, g in x.groupby(keys):
            est, lo, hi = share_ci(g)
            miss_det = g[g.det].missed.mean(); miss_nodet = g[~g.det].missed.mean()
            rows.append(dict(cv=cv, level=level, stratum=k, n_R=len(g), n_missed=int(g.missed.sum()),
                             share_missed_with_det=est, lo=lo, hi=hi, share_detected_with_det=g[~g.missed].det.mean(),
                             miss_rate_with_det=miss_det, miss_rate_without_det=miss_nodet, n_cohorts=g.cohort.nunique()))
pd.DataFrame(rows).to_csv(ROOT / "tables/MR_summary.tsv", sep="\t", index=False)

assoc = []
for cv in ["lineage_aware", "random"]:
    for grp, x in R[R.cv_strategy == cv].groupby("group"):
        t = []
        for _, g in x.groupby("cohort"):
            a_ = int((~g.det & g.missed).sum()); b_ = int((~g.det & ~g.missed).sum()); c_ = int((g.det & g.missed).sum()); d_ = int((g.det & ~g.missed).sum())
            if min(a_ + b_, c_ + d_) > 0 and min(a_ + c_, b_ + d_) > 0:
                t.append([[a_, b_], [c_, d_]])
        or_, lo, hi, p, bd = mh_full(t)
        assoc.append(dict(cv=cv, group=grp, cohorts=len(t), mh_or_missed_no_det=or_, lo=lo, hi=hi, cmh_p=p, breslow_day_p=bd))
pd.DataFrame(assoc).to_csv(ROOT / "tables/MR_association.tsv", sep="\t", index=False)

rob = []
for cv in ["lineage_aware", "random"]:
    x = R[(R.cv_strategy == cv) & (R.group == "Six species (AMRFinderPlus)")]
    for t in THRESHOLDS:
        rob.append(dict(cv=cv, variant=f"intrinsic threshold {'none' if t > 1 else t}", share=x[x.missed][f"det_{t}"].mean(),
                        s_carry=np.nan))
    y = x[x.missed_cn.notna()]
    rob.append(dict(cv=cv, variant="LightGBM gene copy number", share=y[y.missed_cn.astype(bool)].det.mean(), s_carry=np.nan))
pd.DataFrame(rob).to_csv(ROOT / "tables/MR_robustness.tsv", sep="\t", index=False)

agr = R[R.missed & R.det & (R.group == "Six species (AMRFinderPlus)")].groupby("cv_strategy").resfinder_R.mean().rename("resfinder_calls_R").reset_index()
agr.to_csv(ROOT / "tables/MR_resfinder_agreement.tsv", sep="\t", index=False)

pd.set_option("display.width", 220)
s = pd.read_csv(ROOT / "tables/MR_summary.tsv", sep="\t")
print(s[s.level != "species"][["cv", "level", "stratum", "n_missed", "share_missed_with_det", "lo", "hi", "miss_rate_with_det", "miss_rate_without_det"]].round(3).to_string(index=False))
print(pd.DataFrame(assoc).round(3).to_string(index=False))
print(pd.DataFrame(rob).round(3).to_string(index=False))
print(agr.round(3).to_string(index=False))
sp_ = pd.DataFrame(spec_rows); print(f"susceptible carriage of counted determinants: median {sp_.s_carry.median():.3f} (IQR {sp_.s_carry.quantile(.25):.3f}-{sp_.s_carry.quantile(.75):.3f}); resistant carriage median {sp_.r_carry.median():.3f}")

# ---- alternative determinant definition for the six species: ResFinder's own call (same proxy as for M. tuberculosis) ----
# restricted to cohorts where ResFinder makes resistance calls for the drug (coverage 'covered', 135 cohorts overall)
covd = pd.read_csv(ROOT / "tables/B_ml_vs_resfinder_by_cohort.tsv", sep="\t")
covd = covd[covd.coverage_class == "covered"][["species", "antibiotic"]].drop_duplicates()
Rr = R[R.group == "Six species (AMRFinderPlus)"].merge(covd).assign(det_rf=lambda x: x.resfinder_R == 1)
alt = []
for cv, x in Rr.groupby("cv_strategy"):
    est, lo, hi = share_ci(x, col="det_rf")
    est_a, lo_a, hi_a = share_ci(x, col="det")
    agree = (x[x.missed].det_rf == x[x.missed].det).mean()
    alt.append(dict(cv=cv, cohorts=x.cohort.nunique(), n_missed=int(x.missed.sum()),
                    share_missed_resfinder=est, lo=lo, hi=hi, share_missed_amrfinder_same_cohorts=est_a, lo_a=lo_a, hi_a=hi_a,
                    agreement_on_missed=agree, miss_rate_rf_R=x[x.det_rf].missed.mean(), miss_rate_rf_S=x[~x.det_rf].missed.mean()))
alt = pd.DataFrame(alt)
alt.to_csv(ROOT / "tables/MR_resfinder_definition.tsv", sep="\t", index=False)
print("\nResFinder call as the determinant definition (six species, ResFinder-covered cohorts):")
print(alt.round(3).to_string(index=False))
by_sp = Rr[Rr.missed].groupby(["cv_strategy", "species"]).agg(n=("det_rf", "size"), resfinder=("det_rf", "mean"), amrfinder=("det", "mean")).round(3)
print(by_sp.to_string())

# ---- PRIMARY definition (decided 2026-10-14): ResFinder's call for all seven species ----------------------------------
# six species restricted to ResFinder-covered cohorts; M. tuberculosis uses ResFinder/PointFinder as before.
# AMRFinderPlus (drug-level) is kept as the supplementary robustness definition (MR_summary.tsv, MR_association.tsv).
Rp = pd.concat([R[R.group == "Six species (AMRFinderPlus)"].merge(covd), R[R.group != "Six species (AMRFinderPlus)"]])
Rp = Rp.assign(det=lambda x: x.resfinder_R == 1,
               group=lambda x: np.where(x.species == "Mycobacterium_tuberculosis", "M. tuberculosis", "Six species"))
Rp.to_parquet(ROOT / "data/derived/missed_resistance_isolates_resfinder.parquet", index=False)
rows = []
for cv in ["lineage_aware", "random"]:
    x = Rp[Rp.cv_strategy == cv]
    for level, keys in [("all", None), ("group", "group"), ("species", "species")]:
        groups = [("All seven species", x)] if keys is None else list(x.groupby(keys))
        for k, g in groups:
            est, lo, hi = share_ci(g)
            rows.append(dict(cv=cv, level=level, stratum=k, n_R=len(g), n_missed=int(g.missed.sum()), share_missed_with_det=est,
                             lo=lo, hi=hi, miss_rate_with_det=g[g.det].missed.mean(), miss_rate_without_det=g[~g.det].missed.mean(),
                             n_cohorts=g.cohort.nunique()))
pd.DataFrame(rows).to_csv(ROOT / "tables/MR_summary_resfinder.tsv", sep="\t", index=False)
assoc = []
for cv in ["lineage_aware", "random"]:
    t = []
    for _, g in Rp[Rp.cv_strategy == cv].groupby("cohort"):
        a_ = int((~g.det & g.missed).sum()); b_ = int((~g.det & ~g.missed).sum()); c_ = int((g.det & g.missed).sum()); d_ = int((g.det & ~g.missed).sum())
        if min(a_ + b_, c_ + d_) > 0 and min(a_ + c_, b_ + d_) > 0:
            t.append([[a_, b_], [c_, d_]])
    or_, lo, hi, p, bd = mh_full(t)
    assoc.append(dict(cv=cv, cohorts=len(t), mh_or_missed_no_det=or_, lo=lo, hi=hi, cmh_p=p, breslow_day_p=bd))
pd.DataFrame(assoc).to_csv(ROOT / "tables/MR_association_resfinder.tsv", sep="\t", index=False)
print("\nPRIMARY (ResFinder, seven species):")
print(pd.DataFrame(rows).query("level != 'species'").round(3).to_string(index=False))
print(pd.DataFrame(assoc).round(3).to_string(index=False))
