"""Combine the learning-curve pilot (local; gene copy number; 4 acquired cohorts) and the server runs (short variants;
8 mutational / rare-resistance cohorts; handover/returns/2026-10-19_learning_curve/learning_curve_out.tar.gz -> data/external/learning_curve_out).
Test folds containing only one class (no resistant or no susceptible isolates; e.g. lineage-aware fold 0 of M. tuberculosis
bedaquiline and linezolid) are excluded from fold-mean F1-macro and VME/ME, for full and subsampled models alike, because
F1-macro on a one-class fold is not comparable (scikit-learn scores it ~1.0, our runner ~0.5).
Outputs: tables/LC_all_results.tsv (fit level, with set/representation), tables/LC_summary.tsv (per cohort).
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
pilot = pd.read_csv(ROOT / "data/precomputed/LC_pilot_results.tsv", sep="\t").assign(set="pilot", representation="gene_cn")
server = pd.read_csv(ROOT / "data/precomputed/LC_server_results.tsv", sep="\t").assign(set="server", representation="variants")
r = pd.concat([pilot, server], ignore_index=True)
p = pd.read_parquet(ROOT / "data/derived/predictions_long.parquet", columns=["species", "antibiotic", "fold", "y_true", "model", "representation", "cv_strategy"],
                    filters=[("model", "==", "lightgbm"), ("cv_strategy", "==", "lineage_aware"), ("representation", "in", ["gene_cn", "variants"])])
two = p.groupby(["species", "antibiotic", "representation", "fold"]).y_true.nunique().rename("n_classes").reset_index()
r = r.merge(two, on=["species", "antibiotic", "representation", "fold"], how="left")
r["two_class"] = r.n_classes == 2
r.to_csv(ROOT / "tables/LC_all_results.tsv", sep="\t", index=False)
u = r[r.two_class]
mech = pd.read_csv(ROOT / "data/derived/cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "mechanism"]]
rows = []
for (sp, ab, rep), g in u.groupby(["species", "antibiotic", "representation"]):
    full = g[g.scheme == "full"].groupby("fold")[["f1_macro", "vme", "me"]].mean()
    def at(s, f): return g[(g.scheme == s) & (g.frac == f)].groupby("fold")[["f1_macro", "vme", "me", "n_lineages_train"]].mean()
    h_iso, q_iso, q_lin = at("isolates", 0.5), at("isolates", 0.25), at("lineages", 0.25)
    rows.append(dict(species=sp, antibiotic=ab, representation=rep, folds_used=len(full),
                     n_R_train_full=int(g[g.scheme == "full"].n_R_train.mean()),
                     f1_full=full.f1_macro.mean(), vme_full=full.vme.mean(),
                     f1_gain_last_doubling=(full.f1_macro - h_iso.f1_macro).mean(),
                     vme_change_last_doubling=(full.vme - h_iso.vme).mean(),
                     f1_25_isolates=q_iso.f1_macro.mean(), f1_25_lineages=q_lin.f1_macro.mean(),
                     vme_25_isolates=q_iso.vme.mean(), vme_25_lineages=q_lin.vme.mean(),
                     lineages_25_isolates=q_iso.n_lineages_train.mean(), lineages_25_lineages=q_lin.n_lineages_train.mean()))
s = pd.DataFrame(rows).merge(mech, on=["species", "antibiotic"], how="left")
s["diversity_effect_f1_25"] = s.f1_25_isolates - s.f1_25_lineages
s.to_csv(ROOT / "tables/LC_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(s[["species", "antibiotic", "representation", "mechanism", "folds_used", "n_R_train_full", "f1_full", "f1_gain_last_doubling", "vme_full",
         "vme_change_last_doubling", "f1_25_isolates", "f1_25_lineages", "diversity_effect_f1_25"]].round(3).to_string(index=False))
