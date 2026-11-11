"""Storyline E — clinical error profile.

VME (very major error) = resistant isolate called susceptible; denominator =
resistant isolates. ME (major error) = susceptible isolate called resistant;
denominator = susceptible isolates. Both pooled over the five test folds.

E1  Per cohort x configuration x CV: VME, ME (+ exact Clopper-Pearson 95% CI). Targets:
      fda     FDA Class II Special Controls Guidance for AST systems (2009): ME < 3% and an exact 95% CI for the
              VME rate with lower bound < 1.5% and upper bound < 7.5% (the guidance's Table 8 rule)
      strict  point estimates VME <= 1.5% and ME <= 3% (the form commonly used in genome-based AMR studies)
      relaxed VME <= 5% and ME <= 5% (our own exploratory benchmark; no standard defines it)
      Mtb     minimal requirements of the WHO TPPs for drug-susceptibility testing (WHO 2024, DST chapter from 2021),
              phenotypic DST as reference: sensitivity > 95% RIF; > 90% INH and fluoroquinolones; >= 80% BDQ, LZD,
              CFZ, DLM, pretomanid, AMK, PZA; specificity >= 98% for all. Drugs without a TPP target: NaN.
    ISO 20776-2:2021 (which replaced the 2007 edition) evaluates MIC devices by essential agreement and bias and
    defines no categorical errors, so it is not used here.
    Configurations: LightGBM x 4 representations, ResFinder (covered cohorts),
    AMRrules (N. gonorrhoeae).
E2  Decision threshold chosen without leakage: for each test fold, the threshold
    is chosen on the pooled predictions of the other four folds and applied to
    the held-out fold. Rules: 'youden' (max sens + spec) and 'vme_capped'
    (smallest ME subject to VME <= 1.5% on the selection folds). LightGBM x 4
    representations. Also the rule 'ResFinder OR LightGBM-unitigs'.
Outputs: tables/E_*.tsv
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DER, TAB = ROOT / "data" / "derived", ROOT / "tables"
REL = ROOT / "data" / "results_release"
KEY = ["species", "antibiotic"]
GRID = np.round(np.arange(0.01, 1.0, 0.01), 2)


def clopper_pearson(k, n, a=0.05):
    """Exact binomial 95% CI (as in the FDA guidance's Table 8)."""
    from scipy.stats import beta
    k, n = np.asarray(k, float), np.asarray(n, float)
    lo = np.where(k > 0, beta.ppf(a / 2, k, n - k + 1), 0.0)
    hi = np.where(k < n, beta.ppf(1 - a / 2, k + 1, n - k), 1.0)
    return lo, hi


# WHO TPP minimal sensitivity targets for M. tuberculosis (">" or ">="); specificity >= 98% for every listed drug
WHO_TPP = {"rifampicin": (0.95, ">"), "isoniazid": (0.90, ">"),
           "levofloxacin": (0.90, ">"), "moxifloxacin": (0.90, ">"), "ofloxacin": (0.90, ">"), "ciprofloxacin": (0.90, ">"),
           "fluoroquinolones": (0.90, ">"), "bedaquiline": (0.80, ">="), "linezolid": (0.80, ">="), "clofazimine": (0.80, ">="),
           "delamanid": (0.80, ">="), "amikacin": (0.80, ">="), "pyrazinamide": (0.80, ">=")}


def flags(df):
    df["VME_lo"], df["VME_hi"] = clopper_pearson(df.n_vme, df.n_R)
    df["ME_lo"], df["ME_hi"] = clopper_pearson(df.n_me, df.n_S)
    df["pass_fda"] = (df.VME_lo < 0.015) & (df.VME_hi < 0.075) & (df.ME < 0.03)
    df["pass_strict"] = (df.VME <= 0.015) & (df.ME <= 0.03)
    df["pass_relaxed"] = (df.VME <= 0.05) & (df.ME <= 0.05)
    tb = df.species == "Mycobacterium_tuberculosis"
    tgt = df.antibiotic.map(lambda a: WHO_TPP.get(a, (np.nan, None)))
    df["who_sens_target"] = np.where(tb, [t[0] for t in tgt], np.nan)
    sens, spec = 1 - df.VME, 1 - df.ME
    meets_sens = [(sv > t) if op == ">" else (sv >= t) for sv, (t, op) in zip(sens, tgt)]
    df["pass_who_tb"] = np.where(tb & df.who_sens_target.notna(), np.array(meets_sens) & (spec >= 0.98), np.nan)
    return df


def choose(y, p, rule):
    P, N = y == 1, y == 0
    sens = np.array([(p[P] >= t).mean() for t in GRID])
    spec = np.array([(p[N] < t).mean() for t in GRID])
    if rule == "youden":
        return GRID[np.argmax(sens + spec)]
    ok = (1 - sens) <= 0.015
    return GRID[ok][np.argmax(spec[ok])] if ok.any() else GRID[0]


def main():
    cells = pd.read_parquet(DER / "analysis_cells.parquet")
    cov = pd.read_csv(DER / "cohort_covariates.tsv", sep="\t")
    dm = pd.read_csv(REL / "metadata" / "resfinder_drug_map_v2.tsv", sep="\t")
    dm["rf_covered"] = (dm.coverage != "absent") & ~dm.never_R
    sel = cells[((cells.model == "lightgbm") & cells.representation.isin(["unitigs", "gene_cn", "gene_pa", "variants"]))
                | cells.model.isin(["resfinder", "amrrules"])].copy()
    sel = sel.merge(dm[KEY + ["rf_covered"]], on=KEY)
    sel = sel[~((sel.model == "resfinder") & ~sel.rf_covered)]
    sel["config"] = np.where(sel.model == "lightgbm", "LightGBM " + sel.representation, sel.model)
    sel["n_S"] = sel.n - sel.n_R
    sel = flags(sel)
    out = sel[KEY + ["cv_strategy", "config", "n", "n_R", "n_S", "n_vme", "n_me", "VME", "VME_lo", "VME_hi", "ME", "ME_lo", "ME_hi",
                     "pass_fda", "pass_strict", "pass_relaxed", "who_sens_target", "pass_who_tb", "f1_macro", "mechanism", "drug_class_broad", "pct_R"]]
    out.to_csv(TAB / "E_error_rates_default.tsv", sep="\t", index=False)

    pd.set_option("display.width", 250, "display.max_rows", 200)
    print("=== E1 default threshold: medians and pass counts ===")
    s = out.groupby(["cv_strategy", "config"]).agg(n=("VME", "size"), VME=("VME", "median"), ME=("ME", "median"),
                                                  fda=("pass_fda", "sum"), strict=("pass_strict", "sum"),
                                                  relaxed=("pass_relaxed", "sum")).round(3)
    print(s)
    lg = out[(out.config == "LightGBM unitigs")]
    print("\nVME/ME ratio, LGBM-unitigs random: median", round((lg[lg.cv_strategy == "random"].VME / lg[lg.cv_strategy == "random"].ME.replace(0, np.nan)).median(), 2),
          "| share of cohorts with VME > ME:", round((lg[lg.cv_strategy == "random"].VME > lg[lg.cv_strategy == "random"].ME).mean(), 2))
    print("\nLGBM-unitigs by species (random): median VME, ME, relaxed passes")
    print(lg[lg.cv_strategy == "random"].groupby("species").agg(n=("VME", "size"), VME=("VME", "median"), ME=("ME", "median"),
                                                                relaxed=("pass_relaxed", "sum"), strict=("pass_strict", "sum")).round(3))
    print("\nLGBM-unitigs by class (random, n>=4):")
    print(lg[lg.cv_strategy == "random"].groupby("drug_class_broad").agg(n=("VME", "size"), VME=("VME", "median"), ME=("ME", "median"),
                                                                         relaxed=("pass_relaxed", "sum")).query("n >= 4").round(3))
    tb = out[(out.species == "Mycobacterium_tuberculosis") & (out.cv_strategy == "random")]
    print("\nMtb WHO TPP minimal targets (drug-specific), random CV: met / drugs with a target")
    print(tb.groupby("config").pass_who_tb.agg(["sum", "count"]))
    print(tb[tb.config.isin(["LightGBM unitigs", "resfinder"])].assign(sens=lambda x: 1 - x.VME, spec=lambda x: 1 - x.ME)
          .pivot_table(index="antibiotic", columns="config", values=["sens", "spec"]).round(3))

    # ---- E2 thresholds -------------------------------------------------------
    pr = pd.read_parquet(DER / "predictions_long.parquet", filters=[("model", "==", "lightgbm")],
                         columns=["species", "antibiotic", "representation", "cv_strategy", "sample_id", "fold", "y_true", "y_prob"])
    for c in ["species", "antibiotic", "representation", "cv_strategy", "sample_id"]:
        pr[c] = pr[c].astype(str)
    rows = []
    for (sp, ab, rep, cv), g in pr.groupby(KEY + ["representation", "cv_strategy"]):
        y, p, f = g.y_true.to_numpy(), g.y_prob.to_numpy(), g.fold.to_numpy()
        for rule in ["default", "youden", "vme_capped"]:
            yhat = np.empty_like(y)
            for k in np.unique(f):
                te = f == k
                t = 0.5 if rule == "default" else choose(y[~te], p[~te], rule)
                yhat[te] = (p[te] >= t).astype(int)
            P, N = y == 1, y == 0
            rows.append(dict(species=sp, antibiotic=ab, representation=rep, cv_strategy=cv, rule=rule,
                             n_R=int(P.sum()), n_S=int(N.sum()), n_vme=int((yhat[P] == 0).sum()), n_me=int(yhat[N].sum()),
                             VME=1 - yhat[P].mean(), ME=yhat[N].mean()))
    th = flags(pd.DataFrame(rows)).merge(cov[KEY + ["mechanism", "drug_class_broad", "pct_R"]], on=KEY)
    th.to_csv(TAB / "E_threshold_rules.tsv", sep="\t", index=False)
    print("\n=== E2 threshold rules (LightGBM): medians and pass counts ===")
    print(th.groupby(["cv_strategy", "representation", "rule"]).agg(VME=("VME", "median"), ME=("ME", "median"),
                                                                     fda=("pass_fda", "sum"), strict=("pass_strict", "sum"), relaxed=("pass_relaxed", "sum")).round(3))

    # ResFinder OR LightGBM-unitigs, covered cohorts
    rf = pd.read_parquet(DER / "predictions_long.parquet", filters=[("model", "==", "resfinder"), ("representation", "==", "unitigs")],
                         columns=["species", "antibiotic", "cv_strategy", "sample_id", "y_pred"])
    for c in ["species", "antibiotic", "cv_strategy", "sample_id"]:
        rf[c] = rf[c].astype(str)
    lu = pr[pr.representation == "unitigs"].assign(y_ml=lambda x: (x.y_prob >= 0.5).astype(int))
    m = lu.merge(rf.rename(columns={"y_pred": "y_rf"}), on=KEY + ["cv_strategy", "sample_id"]).merge(dm[KEY + ["rf_covered"]], on=KEY)
    m = m[m.rf_covered]
    m["y_or"] = ((m.y_ml == 1) | (m.y_rf == 1)).astype(int)
    comb = m.groupby(KEY + ["cv_strategy"]).apply(lambda g: pd.Series(dict(
        n_R=int((g.y_true == 1).sum()), n_S=int((g.y_true == 0).sum()), n_vme=int(((g.y_true == 1) & (g.y_or == 0)).sum()),
        n_me=int(((g.y_true == 0) & (g.y_or == 1)).sum()),
        VME=1 - g.y_or[g.y_true == 1].mean(), ME=g.y_or[g.y_true == 0].mean()))).reset_index()
    comb = flags(comb)
    comb.to_csv(TAB / "E_resfinder_or_ml.tsv", sep="\t", index=False)
    print("\nResFinder OR LightGBM-unitigs (covered):")
    print(comb.groupby("cv_strategy").agg(VME=("VME", "median"), ME=("ME", "median"), fda=("pass_fda", "sum"), strict=("pass_strict", "sum"),
                                          relaxed=("pass_relaxed", "sum"), n=("VME", "size")).round(3))


if __name__ == "__main__":
    main()
