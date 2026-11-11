"""Supplementary Data 2: features enriched among missed resistant isolates that no catalogue explains (Q6, scripts/42).
Sheets: README; Significant (q < 0.05, enriched, present in >= 5 such isolates); All tested (every feature x cohort x CV tested).
Needs openpyxl. Output: manuscript_tables/Supplementary_Data_2_candidate_markers.xlsx
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
C = pd.read_csv(ROOT / "tables/Q6_candidate_markers.tsv", sep="\t")
C["species"] = C.species.str.replace("_", " ")
C["antibiotic"] = C.antibiotic.str.replace("_", " ")
C["cv"] = C.cv.map({"lineage_aware": "lineage-aware", "random": "random"})
cols = {"species": "Species", "antibiotic": "Drug", "cv": "CV scheme", "feature": "Unitig sequence", "category": "Feature category",
        "names": "Gene(s) at mapped location", "placement": "Placement", "amr": "AMR annotation",
        "present_unexplained": "Present in unexplained misses (n)", "n_unexplained": "Unexplained misses with SHAP values (n)",
        "share_unexplained": "Share of unexplained misses", "share_S": "Share of correctly called susceptible isolates",
        "OR": "Odds ratio", "p": "P (one-sided Fisher)", "q": "q (Benjamini-Hochberg)"}
C = C[list(cols)].rename(columns=cols).sort_values(["CV scheme", "Species", "Drug", "P (one-sided Fisher)"])
sig = C[(C["q (Benjamini-Hochberg)"] < 0.05) & (C["Share of unexplained misses"] > C["Share of correctly called susceptible isolates"])
        & (C["Present in unexplained misses (n)"] >= 5)]
readme = pd.DataFrame({"Supplementary Data 2": [
    "Features enriched among missed resistant isolates that no catalogue explains.",
    "Model: LightGBM with unitigs; isolates with stored SHAP values (200 test isolates per fold) in the 15 unitig SHAP cohorts.",
    "Unexplained misses: resistant isolates called susceptible, without a ResFinder call for the drug, and without a borderline or contradicting MIC.",
    "Tested features: the top 200 SHAP features of each cohort and CV scheme that are not known determinants of the drug (feature categories as in Fig. 4e).",
    "Test: presence among unexplained misses vs correctly called susceptible isolates of the same cohort; one-sided Fisher exact test; Benjamini-Hochberg across all tests.",
    "Sheet 'Significant': q < 0.05, enriched, present in at least 5 unexplained misses. Sheet 'All tested': every test.",
    "Placement: 'reference', mapped to the species reference genome; 'unplaced', not mapped. Gene names are locus tags or gene symbols at the mapped location.",
    "Scripts: scripts/42_shap_unexplained_errors.py, scripts/47_supp_data_candidate_markers.py."]})
out = ROOT / "manuscript_tables/Supplementary_Data_2_candidate_markers.xlsx"
with pd.ExcelWriter(out) as w:
    readme.to_excel(w, sheet_name="README", index=False)
    sig.to_excel(w, sheet_name="Significant", index=False)
    C.to_excel(w, sheet_name="All tested", index=False)
print(out, len(sig), len(C))
print(sig.groupby(["CV scheme", "Species", "Drug"]).size())
