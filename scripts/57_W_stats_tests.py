"""Formal tests for 'where resistance is missed' (LightGBM-unitigs, random CV, resistant isolates).
Exposure lineage-atypical (resistant isolate in a lineage mostly susceptible in the training folds); outcome very
major error. Cohort-stratified MH OR (RBG 95% CI, CMH p, Breslow-Day), per species and pooled, plus a species-cluster
bootstrap CI for the pooled OR; same for borderline MIC (k = +1) among isolates with an MIC.
Writes data/derived/W_resistant_isolates.parquet for the GLMM (R/W_vme_glmm.R) and tables/W_stats_tests.tsv"""
from pathlib import Path
import sys
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent)); from stats_utils import mh_full
ROOT = Path(__file__).resolve().parents[1]; DER, TAB = ROOT / "data/derived", ROOT / "tables"
KEY = ["species", "antibiotic"]; rng = np.random.default_rng(1)
pr = pd.read_parquet(DER / "predictions_long.parquet", filters=[("model", "==", "lightgbm"), ("representation", "==", "unitigs"),
                                                              ("cv_strategy", "==", "random")],
                     columns=["species", "antibiotic", "sample_id", "y_true", "y_pred"])
for c in KEY + ["sample_id"]:
    pr[c] = pr[c].astype(str)
R = pr.merge(pd.read_parquet(DER / "isolate_lineage_atypical.parquet"))
R = R[R.y_true == 1].assign(vme=lambda x: x.y_pred == 0, atyp=lambda x: x.atyp.astype(bool))
k = pd.read_parquet(DER / "isolate_error_floor_robust.parquet", columns=KEY + ["sample_id", "k"])
R = R.merge(k, how="left"); R["border"] = R.k == 1
R[KEY + ["sample_id", "vme", "atyp", "border", "k"]].to_parquet(DER / "W_resistant_isolates.parquet")


def tabs(df, exp):
    out = {}
    for key, g in df.groupby(KEY):
        a = (g[exp] & g.vme).sum(); b = (g[exp] & ~g.vme).sum(); c = (~g[exp] & g.vme).sum(); d = (~g[exp] & ~g.vme).sum()
        if (a + b) and (c + d) and (a + c) and (b + d):
            out[key] = np.array([[a, b], [c, d]], float)
    return out


def row(df, exp, name, boot=True):
    t = tabs(df, exp); or_, lo, hi, p, bd = mh_full(list(t.values()))
    r = dict(exposure=exp, stratum=name, n=len(df), cohorts=len(t), mh_or=or_, lo=lo, hi=hi, cmh_p=p, breslow_day_p=bd,
             cohorts_or_gt1=np.mean([(x[0, 0] + .5) * (x[1, 1] + .5) / ((x[0, 1] + .5) * (x[1, 0] + .5)) > 1 for x in t.values()]))
    if boot:
        keys = list(t); bysp = pd.Series(keys).groupby([q[0] for q in keys]).apply(list); bs = []
        for _ in range(1000):
            s = [t[ks[i]] for ks in bysp for i in rng.integers(0, len(ks), len(ks))]
            num = sum(x[0, 0] * x[1, 1] / x.sum() for x in s); den = sum(x[0, 1] * x[1, 0] / x.sum() for x in s); bs.append(num / den)
        r["boot_lo"], r["boot_hi"] = np.percentile(bs, [2.5, 97.5])
    return r


rows = [row(R, "atyp", "all")] + [row(g, "atyp", s, boot=False) for s, g in R.groupby("species")]
Rm = R[R.k.notna()]
rows += [row(Rm, "border", "isolates with an MIC"), row(Rm[Rm.atyp], "border", "lineage-atypical only", boot=False),
         row(Rm[~Rm.atyp], "border", "lineage-typical only", boot=False)]
out = pd.DataFrame(rows); out.to_csv(TAB / "W_stats_tests.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(out.round(4).to_string(index=False))
