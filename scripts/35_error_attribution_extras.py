"""Companion to scripts/34 (deferred "dive into errors"), for the review figure.
(1) Catalogue-assisted calling as a diagnostic of the methods-limited class: per cohort, VME, ME and F1-macro for LightGBM
    with unitigs, ResFinder, "either" (resistant if LightGBM or ResFinder says so) and "both", under BOTH CV schemes, in the
    cohorts in which ResFinder calls resistance. Supplementary Note 4 reports this for random CV only.
(2) Overlap of the non-label factors among missed resistance (VME) with an MIC that is not label-limited.
(3) Order sensitivity: the pooled VME split under the original order (lineage-atypical before determinant) and the revised one.
Outputs: tables/EA_catalogue_assisted_by_cohort.tsv, EA_catalogue_assisted_summary.tsv, EA_overlap_vme.tsv, EA_order_sensitivity.tsv
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from sklearn.metrics import f1_score

ROOT = Path(__file__).resolve().parents[1]
src = (ROOT / "scripts/34_error_attribution_feasibility.py").read_text().split("def classify")[0]
exec(src.replace("Path(__file__).resolve().parents[1]", f'Path("{ROOT}")'))   # builds `d` (isolate table) exactly as script 34

# ---- (1) catalogue-assisted calling --------------------------------------------------------------
p = pd.read_parquet(ROOT / "data/derived/predictions_long.parquet", columns=K + ["y_true", "y_pred", "cv_strategy", "model", "representation"],
                    filters=[("model", "in", ["lightgbm", "resfinder"]), ("representation", "==", "unitigs")])
w2 = p.pivot_table(index=K + ["y_true", "cv_strategy"], columns="model", values="y_pred", aggfunc="first").reset_index()
w2 = w2.merge(cov, on=["species", "antibiotic"])
rows = []
for (sp, ab, cv), g in w2.groupby(["species", "antibiotic", "cv_strategy"]):
    y = g.y_true.to_numpy()
    for rule, pred in [("lightgbm", g.lightgbm), ("resfinder", g.resfinder), ("either", (g.lightgbm == 1) | (g.resfinder == 1)),
                       ("both", (g.lightgbm == 1) & (g.resfinder == 1))]:
        pr = np.asarray(pred).astype(int)
        rows.append(dict(species=sp, antibiotic=ab, cv=cv, rule=rule, f1=f1_score(y, pr, average="macro"),
                         vme=((y == 1) & (pr == 0)).sum() / max((y == 1).sum(), 1), me=((y == 0) & (pr == 1)).sum() / max((y == 0).sum(), 1)))
c = pd.DataFrame(rows); c["relaxed"] = (c.vme <= 0.05) & (c.me <= 0.05)
c.to_csv(ROOT / "tables/EA_catalogue_assisted_by_cohort.tsv", sep="\t", index=False)
summ = []
for cv, g in c.groupby("cv"):
    base = g[g.rule == "lightgbm"].set_index(["species", "antibiotic"])
    for rule, h in g.groupby("rule"):
        h = h.set_index(["species", "antibiotic"])
        row = dict(cv=cv, rule=rule, cohorts=len(h), median_vme=h.vme.median(), median_me=h.me.median(), median_f1=h.f1.median(),
                   relaxed=int(h.relaxed.sum()))
        if rule != "lightgbm":
            dv, dm, df = h.vme - base.vme, h.me - base.me, h.f1 - base.f1
            row.update(d_vme=dv.median(), p_vme=wilcoxon(dv).pvalue if (dv != 0).any() else np.nan,
                       d_me=dm.median(), p_me=wilcoxon(dm).pvalue if (dm != 0).any() else np.nan,
                       d_f1=df.median(), p_f1=wilcoxon(df).pvalue if (df != 0).any() else np.nan)
        summ.append(row)
summ = pd.DataFrame(summ)
summ.to_csv(ROOT / "tables/EA_catalogue_assisted_summary.tsv", sep="\t", index=False)

# ---- (2) overlap of non-label factors among VME with an MIC ----------------------------------------
ov = []
for cv in ["random", "lineage"]:
    e = d[(d.y_true == 1) & (d[f"pred_{cv}"] == 0) & d.has_mic & ~d.conflict & ~d.border].copy()
    e["gap"] = (e.pred_random == e.y_true) if cv == "lineage" else False
    for (gap, atyp, det), n in e.groupby(["gap", "atyp", "det_R"]).size().items():
        ov.append(dict(cv=cv, lineage_gap=gap, atypical=atyp, determinant=det, n=n, share=n / len(e), n_errors=len(e)))
pd.DataFrame(ov).to_csv(ROOT / "tables/EA_overlap_vme.tsv", sep="\t", index=False)

# ---- (3) order sensitivity (pooled VME with an MIC) -------------------------------------------------
orders = {"revised (determinant before atypical)": ["label conflict", "borderline", "determinant missed", "lineage gap", "lineage-atypical"],
          "original (atypical before determinant)": ["label conflict", "borderline", "lineage gap", "lineage-atypical", "determinant missed"]}
osr = []
for cv in ["random", "lineage"]:
    e = d[(d.y_true == 1) & (d[f"pred_{cv}"] == 0) & d.has_mic].copy()
    flags = {"label conflict": e.conflict, "borderline": e.border, "determinant missed": e.det_R,
             "lineage gap": (e.pred_random == e.y_true) if cv == "lineage" else pd.Series(False, index=e.index), "lineage-atypical": e.atyp}
    for oname, order in orders.items():
        cls = pd.Series("unexplained", index=e.index)
        for name in reversed(order):
            cls[flags[name].fillna(False).astype(bool)] = name
        for k, v in cls.value_counts(normalize=True).items():
            osr.append(dict(cv=cv, order=oname, cls=k, share=v, n_errors=len(e)))
pd.DataFrame(osr).to_csv(ROOT / "tables/EA_order_sensitivity.tsv", sep="\t", index=False)

pd.set_option("display.width", 220)
print(summ.round(4).to_string(index=False))
print(pd.DataFrame(ov).round(3).to_string(index=False))
