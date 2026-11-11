"""Identify the top SHAP features of every LightGBM run and classify them with the Fig 4e categories.
Uses scripts/feature_identity.py (logic of scripts/26, validated to reproduce its Kover table exactly) with the SHAP
extraction (data/external/shap_annotation_out, scripts/39) and a separate cache (data/derived/shap_identity_work).
Inputs: data/precomputed/SHAP_top_features_all.tsv (top 200 features per run by mean |SHAP|, 126 runs)
Outputs: tables/SHAP_feature_identity.tsv (one row per species x representation x feature)
         tables/SHAP_top_features_classified.tsv (one row per run x feature: rank, mean |SHAP|, category, names, AMR hits)
"""
from pathlib import Path
import sys
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import feature_identity as fi  # noqa: E402

top = pd.read_csv(ROOT / "data/precomputed/SHAP_top_features_all.tsv", sep="\t")
sel = top[["species", "representation", "feature_name"]].drop_duplicates().rename(columns={"feature_name": "feature"})
idf = fi.identify(sel, ROOT / "data/external/shap_annotation_out", ROOT / "data/derived/shap_identity_work")
idf.to_csv(ROOT / "tables/SHAP_feature_identity.tsv", sep="\t", index=False)
I = idf.set_index(["species", "rep", "feature"])
C = fi.cov.set_index(["species", "antibiotic"])
rows = []
for r in top.itertuples():
    key = (r.species, r.representation, r.feature_name)
    row = I.loc[key] if key in I.index else None
    kc, kg = C.loc[(r.species, r.antibiotic), ["known_cls", "known_genes"]]
    rows.append(dict(species=r.species, antibiotic=r.antibiotic, representation=r.representation, cv_strategy=r.cv_strategy,
                     rank=r.rank, feature=r.feature_name, mean_abs_shap=r.mean_abs_shap, sign_consistency=r.sign_consistency,
                     prevalence_R=r.prevalence_R, prevalence_S=r.prevalence_S, n_folds_in_topk=r.n_folds_in_topk,
                     category=fi.classify_feature(row, kc, kg),
                     names="" if row is None or pd.isna(row.get("names")) else str(row["names"])[:200],
                     amr="" if row is None or pd.isna(row.get("amr")) else str(row["amr"]),
                     placement="" if row is None else row.get("placement", "")))
out = pd.DataFrame(rows).merge(fi.cov[["species", "antibiotic", "mechanism", "drug_class_broad"]], on=["species", "antibiotic"], how="left")
out["match"] = [rep in fi.MATCH.get(m, set()) for rep, m in zip(out.representation, out.mechanism)]
out.to_csv(ROOT / "tables/SHAP_top_features_classified.tsv", sep="\t", index=False)
print("proteins AMRFinderPlus could not process:", fi.FAILED_PROTEINS)
t1 = out[out["rank"] == 1]
print("top-ranked feature is a known determinant, by CV and match:")
print(t1.groupby(["cv_strategy", "match"]).category.apply(lambda c: (c == "known determinant").mean()).round(3))
