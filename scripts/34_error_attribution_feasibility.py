"""FEASIBILITY (deferred "dive into errors"): assign every misclassified isolate of LightGBM with unitigs to one limiting class,
in a fixed order, so that the classes add to 100%.

Very major errors (VME: resistant called susceptible), in this order:
  1 label conflict     MIC on the opposite side of the cohort breakpoint from the label            -> labels
  2 borderline         MIC within one dilution of the breakpoint (positions 0, +1)                   -> labels (test tolerance)
  3 determinant missed ResFinder/PointFinder calls resistance to the drug (all seven species)       -> methods
  4 lineage gap        [lineage-aware CV only] correct under random CV, wrong under lineage-aware   -> data diversity
  5 lineage-atypical   no determinant, and resistance status differs from most of its lineage       -> data or biology
  6 unexplained        none of the above
Major errors (ME: susceptible called resistant) use the same order, except that class 5 is "determinant present but
susceptible" (a silent or low-expression determinant: biology, not methods). For ME the determinant is the ResFinder call
(cohorts in which ResFinder calls resistance), because drug-level AMRFinderPlus counts exist only for resistant isolates
and isolates with an MIC.
Isolates without an MIC cannot enter classes 1-2; results are reported for all errors and for errors with an MIC.
Output: tables/EA_feasibility_vme.tsv, tables/EA_feasibility_me.tsv
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
K = ["species", "antibiotic", "sample_id"]

p = pd.read_parquet(ROOT / "data/derived/predictions_long.parquet", columns=K + ["y_true", "y_pred", "cv_strategy", "model", "representation"],
                    filters=[("model", "==", "lightgbm"), ("representation", "==", "unitigs")])
w = p.pivot_table(index=K + ["y_true"], columns="cv_strategy", values="y_pred", aggfunc="first").reset_index()
w = w.rename(columns={"random": "pred_random", "lineage_aware": "pred_lineage"})
ef = pd.read_parquet(ROOT / "data/derived/isolate_error_floor.parquet", columns=K + ["k", "near_bp", "mic_label_discordant", "resfinder_error"])
at = pd.read_parquet(ROOT / "data/derived/isolate_lineage_atypical.parquet")
mr = pd.read_parquet(ROOT / "data/derived/missed_resistance_isolates_resfinder.parquet",
                     columns=K + ["cv_strategy", "det", "resfinder_R"])
mr = mr[mr.cv_strategy == "random"].drop(columns="cv_strategy").drop_duplicates(K)
cov = pd.read_csv(ROOT / "tables/B_ml_vs_resfinder_by_cohort.tsv", sep="\t")
cov = cov[cov.coverage_class == "covered"][["species", "antibiotic"]].drop_duplicates().assign(covered=True)
mech = pd.read_csv(ROOT / "data/derived/cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "mechanism"]]

d = (w.merge(ef, on=K, how="left").merge(at, on=K, how="left").merge(mr, on=K, how="left")
      .merge(cov, on=["species", "antibiotic"], how="left").merge(mech, on=["species", "antibiotic"], how="left"))
d["covered"] = d.covered.fillna(False).astype(bool)
d["has_mic"] = d.k.notna()
d["conflict"] = d.mic_label_discordant == 1
d["border"] = d.near_bp.fillna(False).astype(bool)
d["atyp"] = d.atyp.fillna(False).astype(bool)
d["rf_R"] = np.where(d.resfinder_error == 1, 1 - d.y_true, d.y_true)
# determinant for resistant isolates: AMRFinderPlus drug-level (six species), ResFinder call (M. tuberculosis)
d["det_R"] = d.det.fillna(False).astype(bool)
# determinant for susceptible isolates: ResFinder call in covered cohorts
d["det_S"] = d.covered & (d.rf_R == 1)


def classify(x, cv, kind):
    err = (x.y_true == (1 if kind == "VME" else 0)) & (x[f"pred_{cv}"] != x.y_true)
    e = x[err].copy()
    # REVISED order (2026-10-19): lineage-atypical describes how a model fails (it predicts the lineage's usual label) and
    # overlaps 72-95% of missed resistance, so it is ranked after the determinant class and kept only for errors without one
    conds = [("label conflict", e.conflict), ("borderline", e.border),
             ("determinant missed" if kind == "VME" else "determinant present, susceptible", e.det_R if kind == "VME" else e.det_S)]
    if cv == "lineage":
        conds.append(("lineage gap", e.pred_random == e.y_true))
    conds.append(("lineage-atypical", e.atyp))
    cls = pd.Series("unexplained", index=e.index)
    for name, c in reversed(conds):
        cls[c.fillna(False).astype(bool)] = name
    e["cls"] = cls
    return e


rows = []
for kind in ["VME", "ME"]:
    for cv in ["random", "lineage"]:
        e = classify(d, cv, kind)
        for scope, sub in [("all errors", e), ("errors with an MIC", e[e.has_mic])]:
            for strat, g in [("All species", sub)] + [(s, gg) for s, gg in sub.groupby("species")] + \
                            [(f"mech: {m}", gg) for m, gg in sub.groupby("mechanism")]:
                vc = g.cls.value_counts()
                for c, n in vc.items():
                    rows.append(dict(error=kind, cv=cv, scope=scope, stratum=strat, cls=c, n=int(n), share=n / len(g), n_errors=len(g)))
res = pd.DataFrame(rows)
for kind in ["VME", "ME"]:
    res[res.error == kind].to_csv(ROOT / f"tables/EA_feasibility_{kind.lower()}.tsv", sep="\t", index=False)

pd.set_option("display.width", 250)
order_v = ["label conflict", "borderline", "determinant missed", "lineage gap", "lineage-atypical", "unexplained"]
order_m = ["label conflict", "borderline", "determinant present, susceptible", "lineage gap", "lineage-atypical", "unexplained"]
for kind, order in [("VME", order_v), ("ME", order_m)]:
    for scope in ["all errors", "errors with an MIC"]:
        t = res[(res.error == kind) & (res.scope == scope)].pivot_table(index=["cv", "stratum"], columns="cls", values="share").reindex(columns=order)
        n = res[(res.error == kind) & (res.scope == scope)].groupby(["cv", "stratum"]).n_errors.first()
        t["n_errors"] = n
        print(f"\n===== {kind} ({scope}) =====")
        print((t.drop(columns="n_errors") * 100).round(0).join(n).to_string())
print("\nshare of errors with an MIC:")
for kind in ["VME", "ME"]:
    for cv in ["random", "lineage"]:
        e = classify(d, cv, kind); print(f"  {kind} {cv}: {len(e)} errors, {e.has_mic.mean():.0%} with an MIC")
