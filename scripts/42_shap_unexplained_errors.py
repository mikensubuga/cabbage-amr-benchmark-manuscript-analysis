"""Q6: what do SHAP values say about missed resistance that no catalogue explains? (LightGBM with unitigs; SHAP runs.)
Isolates with stored SHAP values (200 test isolates per fold, top 1,000 features) in the 15 unitig SHAP cohorts
(E. coli sulfisoxazole unitigs missing). Groups (from the error attribution, scripts/34, same CV scheme):
  R correct; R missed with a known determinant (ResFinder call); R missed, label-limited (borderline MIC or MIC conflict);
  R missed, unexplained (no known determinant, not label-limited); S correct.
(1) SHAP decomposition: for each isolate, the summed SHAP of its features by identity category (known determinant, AMR gene
    of another drug class, other gene/locus, unplaced, outside the identified top 200), relative to the base value.
(2) Candidate markers: for each identified top-200 feature that is not a known determinant, presence among unexplained missed
    resistant isolates vs correctly called susceptible isolates of the same cohort (Fisher exact test, BH across features);
    reported if enriched (OR > 1, q < 0.05) and present in >= 5 unexplained isolates.
Outputs: tables/Q6_shap_by_isolate.tsv, tables/Q6_shap_group_summary.tsv, tables/Q6_candidate_markers.tsv
"""
from pathlib import Path
import glob
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from scipy.stats import false_discovery_control

ROOT = Path(__file__).resolve().parents[1]
src = (ROOT / "scripts/34_error_attribution_feasibility.py").read_text().split("def classify")[0]
exec(src.replace("Path(__file__).resolve().parents[1]", f'Path("{ROOT}")'))   # builds `d` (isolate table) as in scripts/34
cls = pd.read_csv(ROOT / "tables/SHAP_top_features_classified.tsv", sep="\t")
cls = cls[cls.representation == "unitigs"]
CATS = ["known determinant", "AMR gene, other drug class", "other gene / locus", "unplaced"]

rows, pres = [], []
for f in sorted(glob.glob(str(ROOT / "data/external/shap_out/*/*/unitigs/lightgbm/*/*/explanations/shap_values_fold*.npz"))):
    p = Path(f).parts; sp, ab, cv = p[-8], p[-7], p[-4]
    z = np.load(f, allow_pickle=True)
    S, X, ids, names = z["shap_values"], z["X_subset"], z["sample_ids"].astype(str), z["feature_names"].astype(str)
    cat_map = cls[(cls.species == sp) & (cls.antibiotic == ab) & (cls.cv_strategy == cv)].set_index("feature").category
    cat = np.array([cat_map.get(n, "outside top 200") for n in names])
    for i, sid in enumerate(ids):
        r = dict(species=sp, antibiotic=ab, cv=cv, fold=p[-1], sample_id=sid, base=float(z["expected_value"]), total=float(S[i].sum()))
        for c in CATS + ["outside top 200"]:
            m = cat == c
            r[f"shap_{c}"] = float(S[i, m].sum()); r[f"pos_{c}"] = float(S[i, m][S[i, m] > 0].sum()); r[f"neg_{c}"] = float(S[i, m][S[i, m] < 0].sum())
        rows.append(r)
    keep = np.isin(cat, CATS[1:])          # non-determinant identified features: candidate markers
    for j in np.flatnonzero(keep):
        pres.append(pd.DataFrame(dict(species=sp, antibiotic=ab, cv=cv, feature=names[j], category=cat[j], sample_id=ids, present=X[:, j] > 0)))
I = pd.DataFrame(rows).drop_duplicates(["species", "antibiotic", "cv", "sample_id"])
cvmap = {"lineage_aware": "pred_lineage", "random": "pred_random"}
dd = d[["species", "antibiotic", "sample_id", "y_true", "pred_lineage", "pred_random", "conflict", "border", "det_R", "atyp"]]
I = I.merge(dd, on=["species", "antibiotic", "sample_id"], how="left")
I["pred"] = [r[cvmap[r.cv]] for _, r in I[["cv", "pred_lineage", "pred_random"]].iterrows()]
lab = I.conflict.fillna(False).astype(bool) | I.border.fillna(False).astype(bool)
I["group"] = np.select([(I.y_true == 0) & (I.pred == 0), (I.y_true == 0) & (I.pred == 1), (I.y_true == 1) & (I.pred == 1),
                        (I.y_true == 1) & (I.pred == 0) & lab, (I.y_true == 1) & (I.pred == 0) & I.det_R.fillna(False).astype(bool)],
                       ["S correct", "S called R", "R correct", "R missed, label-limited", "R missed, known determinant"],
                       "R missed, unexplained")
I.to_csv(ROOT / "tables/Q6_shap_by_isolate.tsv", sep="\t", index=False)
cols = [f"{k}_{c}" for c in CATS + ["outside top 200"] for k in ("pos", "neg")]
G = I.groupby(["cv", "group"])[cols + ["total"]].median().round(3)
G["n"] = I.groupby(["cv", "group"]).size()
G.to_csv(ROOT / "tables/Q6_shap_group_summary.tsv", sep="\t")

# candidate markers among unexplained missed resistant isolates
P = pd.concat(pres).drop_duplicates(["species", "antibiotic", "cv", "feature", "sample_id"])
P = P.merge(I[["species", "antibiotic", "cv", "sample_id", "group"]], on=["species", "antibiotic", "cv", "sample_id"])
P = P[P.group.isin(["R missed, unexplained", "S correct"])]
out = []
for (sp, ab, cv, ft, ca), g in P.groupby(["species", "antibiotic", "cv", "feature", "category"]):
    u, s_ = g[g.group == "R missed, unexplained"], g[g.group == "S correct"]
    if len(u) < 5 or len(s_) < 5:
        continue
    a, b, c, e = int(u.present.sum()), int((~u.present).sum()), int(s_.present.sum()), int((~s_.present).sum())
    orr, pv = fisher_exact([[a, b], [c, e]], alternative="greater")
    out.append(dict(species=sp, antibiotic=ab, cv=cv, feature=ft, category=ca, n_unexplained=len(u), present_unexplained=a,
                    share_unexplained=a / len(u), share_S=c / len(s_), OR=orr, p=pv))
C = pd.DataFrame(out)
if len(C):
    C["q"] = false_discovery_control(C.p.to_numpy(), method="bh")
    ident = pd.read_csv(ROOT / "tables/SHAP_feature_identity.tsv", sep="\t").query("rep == 'unitigs'")[["species", "feature", "names", "amr", "placement"]]
    C = C.merge(ident, on=["species", "feature"], how="left").sort_values("p")
C.to_csv(ROOT / "tables/Q6_candidate_markers.tsv", sep="\t", index=False)

pd.set_option("display.width", 250, "display.max_columns", 30)
print(I.groupby(["cv", "group"]).size().unstack(0))
print("\nmedian SHAP (log-odds) pushed by each feature category, lineage-aware CV:")
print(G.loc["lineage_aware"][["pos_known determinant", "neg_known determinant", "pos_other gene / locus", "neg_other gene / locus",
                              "neg_unplaced", "neg_outside top 200", "total", "n"]].to_string())
if len(C):
    sig = C[(C.q < 0.05) & (C.share_unexplained > C.share_S) & (C.present_unexplained >= 5)]
    print(f"\ncandidate markers (q < 0.05, enriched, present in >= 5 unexplained isolates): {len(sig)} feature x cohort x CV;"
          f" cohorts {sig[['species','antibiotic']].drop_duplicates().shape[0]}")
    print(sig[["species", "antibiotic", "cv", "feature", "category", "present_unexplained", "n_unexplained", "share_unexplained", "share_S", "q", "names", "amr", "placement"]]
          .head(25).round(3).to_string(index=False))
