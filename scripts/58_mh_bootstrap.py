"""Cohort-stratified Mantel-Haenszel odds ratios quoted in the Results (other than the headline breakpoint odds ratio
and its strata, which are in scripts/56_F_stats_tests.py), each with two 95% intervals:
Robins-Breslow-Greenland (isolates treated as independent) and a cluster bootstrap that resamples cohorts within
species (2,000 resamples), which respects the relatedness of isolates within a cohort.

Inputs: data/derived/isolate_error_floor.parquet (script 50), data/derived/bg_resistant_at_breakpoint.parquet (30).
Output: tables/MH_bootstrap.tsv
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from stats_utils import mh_full  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DER, TAB = ROOT / "data/derived", ROOT / "tables"
KEY = ["species", "antibiotic"]
B = 2000
rng = np.random.default_rng(20261120)


def cohort_tables(df, exp, out):
    """2x2 table [[exp&out, exp&~out], [~exp&out, ~exp&~out]] per cohort, kept when all margins are non-zero."""
    t = {}
    for k, g in df.groupby(KEY):
        e, o = g[exp].astype(bool), g[out].astype(bool)
        a, b, c, d = (e & o).sum(), (e & ~o).sum(), (~e & o).sum(), (~e & ~o).sum()
        if (a + b) and (c + d) and (a + c) and (b + d):
            t[k] = np.array([[a, b], [c, d]], float)
    return t


def mh(tabs):
    num = sum(x[0, 0] * x[1, 1] / x.sum() for x in tabs)
    den = sum(x[0, 1] * x[1, 0] / x.sum() for x in tabs)
    return num / den if den else np.nan


def run(name, df, exp, out):
    t = cohort_tables(df, exp, out)
    or_, lo, hi, p, _ = mh_full(list(t.values()))
    keys = list(t)
    by_sp = {}
    for k in keys:
        by_sp.setdefault(k[0], []).append(k)
    boots = []
    for _ in range(B):
        s = [t[ks[i]] for ks in by_sp.values() for i in rng.integers(0, len(ks), len(ks))]
        boots.append(mh(s))
    blo, bhi = np.nanpercentile(boots, [2.5, 97.5])
    e, o = df[exp].astype(bool), df[out].astype(bool)
    return dict(test=name, cohorts=len(t), species=len(by_sp), n=len(df),
                pct_out_exposed=100 * o[e].mean(), pct_out_unexposed=100 * o[~e].mean(),
                mh_or=or_, rbg_lo=lo, rbg_hi=hi, cmh_p=p, boot_lo=blo, boot_hi=bhi, boot_B=B)


f = pd.read_parquet(DER / "isolate_error_floor.parquet")
has = f[f.k.notna()].copy()
has["near"] = has.k.isin([0, 1])
has["disc"] = has.mic_label_discordant == 1
ce = f.dropna(subset=["Updated_phenotype_CLSI", "Updated_phenotype_EUCAST"]).copy()
for c in ["Updated_phenotype_CLSI", "Updated_phenotype_EUCAST"]:
    ce[c] = ce[c].str.lower().str.strip()
ok = ["resistant", "susceptible", "intermediate"]
ce = ce[ce.Updated_phenotype_CLSI.isin(ok) & ce.Updated_phenotype_EUCAST.isin(ok)].copy()
ce["std_disc"] = ce.Updated_phenotype_CLSI != ce.Updated_phenotype_EUCAST
bg = pd.read_parquet(DER / "bg_resistant_at_breakpoint.parquet")
cov = pd.read_csv(TAB / "B_ml_vs_resfinder_by_cohort.tsv", sep="\t")
cov = cov[cov.coverage_class == "covered"][KEY].drop_duplicates()   # ResFinder is scored only where it calls resistance
tb = f[(f.species == "Mycobacterium_tuberculosis") & (f.y_true == 1) & (f.k == 1)].merge(cov, on=KEY)
tb["no_call"] = tb.resfinder_error == 1                      # a resistant isolate with no ResFinder resistance call

# the headline odds ratio (near the breakpoint vs not) and its strata are in tables/F_stats_tests.tsv (script 56)
rows = [run("persistent error: MIC on the opposite side of the breakpoint from the label", has, "disc", "consensus_error"),
        run("persistent error: CLSI and EUCAST interpretations disagree", ce, "std_disc", "consensus_error"),
        run("persistent error, resistant at +1: no known determinant vs any", bg, "nodet", "err"),
        run("persistent error, M. tuberculosis resistant at +1: no ResFinder call vs call", tb, "no_call", "consensus_error")]
out = pd.DataFrame(rows)
out.to_csv(TAB / "MH_bootstrap.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(out.drop(columns=["n", "boot_B"]).round(3).to_string(index=False))
