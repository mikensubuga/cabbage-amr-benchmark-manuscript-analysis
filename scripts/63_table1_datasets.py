"""Table 1: benchmark cohorts by species.

Inputs:  data/derived/isolate_clusters.parquet   (one row per isolate x drug label, with its strain; script 01)
         data/derived/predictions_long.parquet   (true labels)
         tables/R1_label_sources_by_species.tsv  (labels in PATRIC / only in CABBAGE; script 31)
         data/antibiotic_class_mapping_clean.csv + release metadata (cohort tier)
         data/feature_counts_by_species.tsv      (matrix dimensions per species; from the server, see Methods)
Output:  manuscript_tables/Table1_datasets.tsv
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DER, TAB = ROOT / "data/derived", ROOT / "tables"
ORDER = ["Escherichia_coli", "Klebsiella_pneumoniae", "Salmonella_enterica", "Staphylococcus_aureus",
         "Streptococcus_pneumoniae", "Neisseria_gonorrhoeae", "Mycobacterium_tuberculosis"]

iso = pd.read_parquet(DER / "isolate_clusters.parquet")
y = pd.read_parquet(DER / "predictions_long.parquet", columns=["sample_id", "species", "antibiotic", "y_true"],
                    filters=[("model", "==", "lightgbm"), ("representation", "==", "variants"), ("cv_strategy", "==", "random")])
iso = iso.merge(y.drop_duplicates(["species", "antibiotic", "sample_id"]), on=["species", "antibiotic", "sample_id"],
                how="left", validate="one_to_one")
assert iso.y_true.notna().all()
tier = pd.read_csv(ROOT / "amr_benchmark_results_v2/metadata/cohorts_index_full.tsv", sep="\t")[["species", "antibiotic", "tier"]]
tier["species"] = tier.species.str.replace(" ", "_")
src = pd.read_csv(TAB / "R1_label_sources_by_species.tsv", sep="\t").set_index("sp")
feat = pd.read_csv(ROOT / "data/feature_counts_by_species.tsv", sep="\t").set_index("species")

rows = []
for sp in ORDER:
    d = iso[iso.species == sp]
    t = tier[tier.species == sp].tier.value_counts()
    per = d.groupby("antibiotic").size()
    rows.append({"Species": sp.replace("_", " "),
                 "Cohorts (PATRIC / CABBAGE-enriched)": f"{per.size} ({t.get('patric_baseline', 0)} / {t.get('cabbage_enriched', 0)})",
                 "Isolates": d.sample_id.nunique(), "Lineages": d.cluster.nunique(), "Isolate–drug labels": len(d),
                 "Labels in PATRIC / only in CABBAGE": f"{src.at[sp, 'patric']:,} / {src.at[sp, 'cabbage_only']:,}",
                 "% resistant": round(100 * d.y_true.mean(), 1),
                 **{c: feat.at[sp, c] for c in ["Short variants", "Unitigs", "Gene P/A", "Gene copy number"]},
                 "Largest cohort": per.max()})
out = pd.DataFrame(rows)
total = {"Species": "Total", "Cohorts (PATRIC / CABBAGE-enriched)":
         f"{iso.groupby(['species', 'antibiotic']).ngroups} ({(tier.tier == 'patric_baseline').sum()} / {(tier.tier == 'cabbage_enriched').sum()})",
         "Isolates": iso.sample_id.nunique(), "Isolate–drug labels": len(iso),
         "Labels in PATRIC / only in CABBAGE": f"{src.patric.sum():,} / {src.cabbage_only.sum():,}",
         "% resistant": round(100 * iso.y_true.mean(), 1)}
out = pd.concat([out, pd.DataFrame([total])], ignore_index=True)
for c in ["Isolates", "Isolate–drug labels", "Short variants", "Unitigs", "Gene P/A", "Gene copy number", "Largest cohort"]:
    out[c] = out[c].map(lambda v: f"{int(v):,}" if pd.notna(v) else "")
out["Lineages"] = out["Lineages"].map(lambda v: f"{int(v):,}" if pd.notna(v) else "")
(ROOT / "manuscript_tables").mkdir(parents=True, exist_ok=True)
out.to_csv(ROOT / "manuscript_tables/Table1_datasets.tsv", sep="\t", index=False)
print(out.to_string(index=False))
