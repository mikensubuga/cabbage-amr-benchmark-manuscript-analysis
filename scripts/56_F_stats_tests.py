"""Formal tests for R6 (errors concentrate at the breakpoint) and its robustness strata.
For each stratum: Mantel-Haenszel OR stratified by cohort with Robins-Breslow-Greenland 95% CI, Cochran-Mantel-
Haenszel test, Breslow-Day test of homogeneity across cohorts, and a species-cluster bootstrap CI (cohorts resampled
within species). Also: replicate straddling (MH by cohort), within-label probability-MIC trend (sign test over
cohorts), determinant counts at +1 missed vs correct (MH-weighted cohort comparison + Wilcoxon signed-rank on
cohort means). Outputs: tables/F_stats_tests.tsv"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import sys; sys.path.insert(0, str(Path(__file__).parent)); from stats_utils import mh_full
ROOT = Path(__file__).resolve().parents[1]
TAB, DER = ROOT / "tables", ROOT / "data/derived"
KEY = ["species", "antibiotic"]
rng = np.random.default_rng(1)


def tables(df, out, exp):
    t = []
    for _, g in df.groupby(KEY):
        a = (g[exp] & g[out]).sum(); b = (g[exp] & ~g[out]).sum(); c = (~g[exp] & g[out]).sum(); d = (~g[exp] & ~g[out]).sum()
        if (a + b) and (c + d) and (a + c) and (b + d):
            t.append(np.array([[a, b], [c, d]], float))
    return t


def mh(t):
    num = sum(x[0, 0] * x[1, 1] / x.sum() for x in t); den = sum(x[0, 1] * x[1, 0] / x.sum() for x in t)
    return num / den if den else np.nan


def test(df, out, exp, name, nboot=2000):
    t = tables(df, out, exp)
    or_, lo, hi, p, bd = mh_full(t)
    # species-cluster bootstrap over cohorts
    sp = df[KEY].drop_duplicates().reset_index(drop=True)
    tt = {k: x for k, x in zip([tuple(r) for r in df.groupby(KEY).size().index], [None] * 0)}
    idx = {}
    for (k, g) in df.groupby(KEY):
        x = tables(g, out, exp)
        if x: idx[k] = x[0]
    keys = list(idx); bysp = pd.Series(keys).groupby([k[0] for k in keys]).apply(list)
    boots = []
    for _ in range(nboot):
        s = [idx[k] for ks in bysp for k in [ks[i] for i in rng.integers(0, len(ks), len(ks))]]
        boots.append(mh(s))
    blo, bhi = np.nanpercentile(boots, [2.5, 97.5])
    return dict(stratum=name, n=len(df), cohorts=len(t), mh_or=or_, lo=lo, hi=hi, cmh_p=p,
                breslow_day_p=bd, boot_lo=blo, boot_hi=bhi)


f = pd.read_parquet(DER / "isolate_error_floor_robust.parquet")
f = f[f.k.notna()].copy()
f["near"] = f.k.isin([0, 1]); f["cons"] = f.consensus_error.astype(bool); f["lgb"] = f.lgbm_error.astype(bool)
db = f.database.fillna("").str.split("|").str[0].str.split(";").str[0]
strata = {"all": f, "broth dilution only": f[f.laboratory_typing_method == "broth dilution"],
          "uncensored MIC only": f[f.op == "="], "single record only": f[f.n_records == 1],
          "broth + uncensored + single": f[(f.laboratory_typing_method == "broth dilution") & (f.op == "=") & (f.n_records == 1)]}
for d in db.value_counts().index[:6]:
    strata[f"database: {d}"] = f[db == d]
for s in sorted(f.species.unique()):
    strata[f"species: {s}"] = f[f.species == s]
rows = []
for name, g in strata.items():
    rows.append(dict(outcome="persistent error", **test(g, "cons", "near", name)))
rows.append(dict(outcome="LightGBM error", **test(f, "lgb", "near", "all")))
lin = f[f.lgb_lin.notna()].copy(); lin["lgbl"] = lin.lgb_lin.astype(bool)
rows.append(dict(outcome="LightGBM error, lineage CV", **test(lin, "lgbl", "near", "all")))

# replicates
rp = pd.read_csv(TAB / "F_robust_replicates.tsv", sep="\t")
rp = rp.merge(f[KEY + ["sample_id", "cons"]], left_on=["species", "antibiotic", "BioSample_ID"], right_on=KEY + ["sample_id"])
if len(rp):
    rp["c"] = rp.cons
    rp["s"] = rp.straddles_bp.astype(bool); 
    rows.append(dict(outcome="persistent error", **test(rp, "c", "s", "replicates straddle breakpoint")))
r = pd.DataFrame(rows)

# probability tracks MIC within label: sign test over cohorts
pv = pd.read_csv(TAB / "F_robust_prob_vs_mic.tsv", sep="\t")
extra = []
for lab_, g in pv.groupby("side"):
    rho = g.rho.dropna()
    extra.append(dict(outcome="P(R) rises with MIC within label", stratum=f"label={lab_}", cohorts=len(rho),
                      mh_or=np.nan, cmh_p=stats.binomtest(int((rho > 0).sum()), len(rho)).pvalue,
                      note=f"rho>0 in {(rho > 0).mean():.0%}; median rho {rho.median():.2f}; Wilcoxon p {stats.wilcoxon(rho).pvalue:.1e}"))
# determinants at +1 missed vs correct (within cohort)
de = pd.read_parquet(DER / "isolate_determinants.parquet")
detcol = "n_det"
x = f.merge(de[KEY + ["sample_id", detcol]].drop_duplicates(KEY + ["sample_id"]), on=KEY + ["sample_id"])
x = x[(x.k == 1) & (x.y_true == 1)]
cm = x.groupby(KEY + ["lgb"])[detcol].mean().unstack().dropna()
extra.append(dict(outcome="determinants at +1: missed < correct", stratum="cohort means", cohorts=len(cm), mh_or=np.nan,
                  cmh_p=stats.wilcoxon(cm[True], cm[False]).pvalue,
                  note=f"missed lower in {(cm[True] < cm[False]).mean():.0%} of cohorts; mean {x[x.lgb][detcol].mean():.2f} vs {x[~x.lgb][detcol].mean():.2f}"))
# determinant trend with k among R isolates: Spearman per cohort, sign test
y = f.merge(de[KEY + ["sample_id", detcol]].drop_duplicates(KEY + ["sample_id"]), on=KEY + ["sample_id"]); y = y[(y.y_true == 1) & (y.k >= 1)]
rh = y.groupby(KEY).apply(lambda g: stats.spearmanr(g.k, g[detcol]).statistic if g.k.nunique() > 1 and g[detcol].nunique() > 1 else np.nan).dropna()
extra.append(dict(outcome="determinants rise with MIC (R isolates)", stratum="per-cohort Spearman", cohorts=len(rh), mh_or=np.nan,
                  cmh_p=stats.binomtest(int((rh > 0).sum()), len(rh)).pvalue, note=f"rho>0 in {(rh > 0).mean():.0%}; median {rh.median():.2f}"))
out = pd.concat([r, pd.DataFrame(extra)], ignore_index=True)
out.to_csv(TAB / "F_stats_tests.tsv", sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_columns", 20)
print(out.drop(columns=[c for c in ["note"] if c in out]).round(4).to_string(index=False))
print(out[["outcome", "note"]].dropna().to_string(index=False))
