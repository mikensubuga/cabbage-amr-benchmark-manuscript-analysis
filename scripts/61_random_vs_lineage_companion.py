"""Supplementary companion table: every headline Results number under strain-grouped and random CV.

The Results report strain-grouped CV from section 2 onwards; this table gives the random-CV value for each
headline number so that nothing reported is lost. Inputs are the analysis tables written by earlier scripts.
Output: tables/supp_random_vs_lineage_key_results.tsv
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "tables"
CVS = ["lineage_aware", "random"]
rows = []


def add(section, quantity, vals, unit=""):
    rows.append({"section": section, "quantity": quantity, "unit": unit,
                 "strain_grouped": vals["lineage_aware"], "random": vals["random"]})


# ---- Section 1: overall performance (LightGBM, unitigs) and the 16 configurations
cells = pd.read_parquet(ROOT / "data/derived/analysis_cells.parquet")
lu = cells[(cells.model == "lightgbm") & (cells.representation == "unitigs")]
add("Overview", "LightGBM-unitigs median F1-macro", {cv: round(lu[lu.cv_strategy == cv].f1_macro.median(), 3) for cv in CVS})
add("Overview", "Cohorts with F1-macro >= 0.9", {cv: int((lu[lu.cv_strategy == cv].f1_macro >= 0.9).sum()) for cv in CVS}, "of 150")
cfg = cells[cells.model.isin(["lightgbm", "random_forest", "sgd_log_loss", "kover"])].groupby(
    ["cv_strategy", "model", "representation"]).f1_macro.median()
add("Overview", "Range of median F1-macro across 16 configurations",
    {cv: f"{cfg[cv].min():.2f}-{cfg[cv].max():.2f}" for cv in CVS})

# ---- Section 2: representation (LightGBM, unitigs - gene copy number)
g = pd.read_csv(T / "A1_group_tests.tsv", sep="\t")
g = g[(g.layer == "pooled") & (g.model_sel == "lightgbm")]
for mech in ["acquired", "mixed", "mutational"]:
    x = g[(g.comparison == "unitigs - gene_cn") & (g.mechanism == mech)].set_index("cv_strategy")
    add("Representation", f"Unitigs - gene copy number, {mech}: median paired difference (95% CI)",
        {cv: f"{x.loc[cv, 'median']:.3f} ({x.loc[cv, 'ci_lo']:.3f} to {x.loc[cv, 'ci_hi']:.3f})" for cv in CVS})
x = g[(g.comparison == "unitigs - gene_cn") & (g.mechanism == "acquired")].set_index("cv_strategy")
add("Representation", "Acquired: cohorts within +-0.02 (unitigs vs gene copy number)",
    {cv: f"{x.loc[cv, 'share_within_delta']:.0%}" for cv in CVS})
add("Representation", "Acquired: equivalence (Holm-adjusted TOST P)", {cv: f"{x.loc[cv, 'p_tost_holm']:.1e}" for cv in CVS})
x = g[(g.comparison == "unitigs - variants") & (g.mechanism == "mutational")].set_index("cv_strategy")
add("Representation", "Mutational: unitigs - variants, median (Holm-adjusted TOST P)",
    {cv: f"{x.loc[cv, 'median']:.3f} (P = {x.loc[cv, 'p_tost_holm']:.2g})" for cv in CVS})
m = pd.read_csv(T / "A1_mcnemar_unitigs_vs_genecn.tsv", sep="\t")
n_acq = int(((m.cv_strategy == "random") & (m.mechanism == "acquired")).sum())
add("Representation", "Acquired: cohorts differing at isolate level (McNemar, FDR 5%)",
    {cv: int(((m.cv_strategy == cv) & (m.mechanism == "acquired") & (m.q_bh < 0.05)).sum()) for cv in CVS}, f"of {n_acq}")
med = pd.read_csv(T / "Fig2a_median_f1_by_rep.tsv", sep="\t").set_index(["cv_strategy", "mechanism", "representation"]).med
for mech, rep in [("acquired", "gene_cn"), ("acquired", "unitigs"), ("acquired", "variants"),
                  ("mutational", "gene_cn"), ("mutational", "unitigs"), ("mutational", "variants")]:
    add("Representation", f"Median F1-macro, {mech}, {rep}", {cv: round(med[(cv, mech, rep)], 3) for cv in CVS})
D = pd.read_csv(T / "A1_cohort_deltas.tsv", sep="\t")
D = D[(D.model_sel == "lightgbm") & (D.comparison == "unitigs - gene_cn") & (D.mechanism == "mutational")]
for sp in ["Mycobacterium_tuberculosis", "Neisseria_gonorrhoeae", "Staphylococcus_aureus", "Streptococcus_pneumoniae"]:
    add("Representation", f"Mutational, {sp.replace('_', ' ')}: unitigs - gene copy number (median)",
        {cv: round(D[(D.cv_strategy == cv) & (D.species == sp)].D.median(), 3) for cv in CVS})

# ---- Section 4: machine learning vs ResFinder (135 covered cohorts)
B = pd.read_csv(T / "B_ml_vs_resfinder_by_cohort.tsv", sep="\t")
cov = B[B.coverage_class == "covered"]
d = {cv: cov[cov.cv_strategy == cv].D_ml_lgbm_unitigs for cv in CVS}
add("Catalogue", "LightGBM-unitigs - ResFinder, median F1-macro difference", {cv: round(d[cv].median(), 3) for cv in CVS})
add("Catalogue", "Cohorts: ML better / within 0.02 / ResFinder better",
    {cv: f"{(d[cv] > 0.02).sum()} / {(d[cv].abs() <= 0.02).sum()} / {(d[cv] < -0.02).sum()}" for cv in CVS}, "of 135")
acq = {cv: cov[(cov.cv_strategy == cv) & (cov.mechanism == "acquired")] for cv in CVS}
add("Catalogue", "Acquired: median sensitivity, LightGBM vs ResFinder",
    {cv: f"{acq[cv].sens_lightgbm.median():.3f} vs {acq[cv].sens_resfinder.median():.3f}" for cv in CVS})
add("Catalogue", "Acquired: median specificity, LightGBM vs ResFinder",
    {cv: f"{acq[cv].spec_lightgbm.median():.3f} vs {acq[cv].spec_resfinder.median():.3f}" for cv in CVS})
nc = B[B.coverage_class != "covered"]
add("Catalogue", "No catalogue call: cohorts with F1-macro >= 0.8 (LightGBM-unitigs)",
    {cv: int((nc[nc.cv_strategy == cv].ml_lgbm_unitigs >= 0.8).sum()) for cv in CVS}, "of 15")

# ---- Section 5: clinical error rates (LightGBM, unitigs)
E = pd.read_csv(T / "E_error_rates_default.tsv", sep="\t")
L = {cv: E[(E.config == "LightGBM unitigs") & (E.cv_strategy == cv)] for cv in CVS}
add("Clinical", "Median VME", {cv: f"{L[cv].VME.median():.1%}" for cv in CVS})
add("Clinical", "Median ME", {cv: f"{L[cv].ME.median():.1%}" for cv in CVS})
add("Clinical", "Cohorts with VME > ME", {cv: f"{(L[cv].VME > L[cv].ME).mean():.0%}" for cv in CVS})
add("Clinical", "Cohorts meeting FDA criteria", {cv: int(L[cv].pass_fda.sum()) for cv in CVS}, "of 150")
add("Clinical", "Cohorts meeting VME <= 1.5% and ME <= 3% (point estimates)", {cv: int(L[cv].pass_strict.sum()) for cv in CVS}, "of 150")
add("Clinical", "Cohorts meeting relaxed benchmark (both <= 5%)", {cv: int(L[cv].pass_relaxed.sum()) for cv in CVS}, "of 150")
add("Clinical", "M. tuberculosis drugs meeting WHO TPP minimal requirements", {cv: int(L[cv].pass_who_tb.fillna(0).sum()) for cv in CVS}, "of 13")
th = pd.read_csv(T / "E_threshold_rules.tsv", sep="\t")
th = th[th.representation == "unitigs"]
for rule, lab in [("youden", "balanced threshold"), ("vme_capped", "VME-capping threshold")]:
    s = {cv: th[(th.cv_strategy == cv) & (th.rule == rule)] for cv in CVS}
    add("Clinical", f"Relaxed benchmark met, {lab}", {cv: int(s[cv].pass_relaxed.sum()) for cv in CVS}, "of 150")
    add("Clinical", f"Median VME / ME, {lab}", {cv: f"{s[cv].VME.median():.1%} / {s[cv].ME.median():.1%}" for cv in CVS})
gl = pd.read_csv(T / "E_vme_drivers_glmm.tsv", sep="\t")
for term, lab in [("log2_nR", "VME odds per doubling of resistant isolates"), ("mechanismmutational", "VME odds, mutational vs acquired")]:
    x = gl[gl.term == term].set_index("cv_strategy")
    add("Clinical", lab + " (OR, 95% CI)", {cv: f"{x.loc[cv, 'OR']:.2f} ({x.loc[cv, 'lo']:.2f}-{x.loc[cv, 'hi']:.2f})" for cv in CVS})

out = pd.DataFrame(rows)
out.to_csv(T / "supp_random_vs_lineage_key_results.tsv", sep="\t", index=False)
print(out.to_string(index=False))
