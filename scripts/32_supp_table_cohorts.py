"""Supplementary Data 1 (Excel): the 150 species-antibiotic cohorts, their genetic basis of resistance and LightGBM
F1-macro per representation (co-supervisor comment DR5 on the representation section).

Sheets: README (definitions), Cohorts (one row per cohort), Summary (cohorts per species and genetic basis).
Needs openpyxl (requirements.txt).
Output: manuscript_tables/Supplementary_Data_1_cohorts.xlsx
"""
from pathlib import Path
import pandas as pd
from class_map import load_class_mapping

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "manuscript_tables/Supplementary_Data_1_cohorts.xlsx"

cm = load_class_mapping()
cm["species_key"] = cm.species.str.replace(" ", "_")
cm["antibiotic_key"] = cm.antibiotic.str.replace("/", "_").str.replace(" ", "_")
coh = pd.read_csv(ROOT / "data/precomputed/R1_cohorts.tsv", sep="\t")[["species", "antibiotic", "n", "n_R", "n_clusters"]]
src = pd.read_csv(ROOT / "tables/R1_label_sources_by_cohort.tsv", sep="\t").rename(columns={"sp": "species"})
cells = pd.read_parquet(ROOT / "data/derived/analysis_cells.parquet")
f1 = (cells[cells.model == "lightgbm"]
      .assign(col=lambda d: "F1 " + d.cv_strategy.map({"random": "random CV", "lineage_aware": "strain-grouped CV"}) + ", "
              + d.representation.map({"gene_pa": "gene P/A", "gene_cn": "gene copy number", "unitigs": "unitigs", "variants": "short variants"}))
      .pivot_table(index=["species", "antibiotic"], columns="col", values="f1_macro").round(3).reset_index())
f1_cols = [f"F1 {cv}, {r}" for cv in ["strain-grouped CV", "random CV"] for r in ["gene P/A", "gene copy number", "unitigs", "short variants"]]

basis = {"acquired": "Acquired", "mutational": "Mutational", "mixed": "Mixed"}
d = (cm.merge(coh, left_on=["species_key", "antibiotic_key"], right_on=["species", "antibiotic"], suffixes=("", "_k"))
       .merge(src[["species", "antibiotic", "patric", "cabbage_only"]], left_on=["species_key", "antibiotic_key"], right_on=["species", "antibiotic"], suffixes=("", "_s"))
       .merge(f1, left_on=["species_key", "antibiotic_key"], right_on=["species", "antibiotic"], suffixes=("", "_f")))
assert len(d) == 150, len(d)
tab = pd.DataFrame({
    "Species": d.species,
    "Antibiotic": d.antibiotic,
    "Drug class": d.drug_class_specific,
    "Drug class (broad)": d.drug_class_broad,
    "Genetic basis of resistance": d.mechanism.map(basis),
    "Main resistance determinants": d.key_resistance_mechanisms,
    "Data tier": d.tier.map({"patric_baseline": "PATRIC baseline", "cabbage_enriched": "CABBAGE-enriched"}),
    "Labels": d.n, "Resistant labels": d.n_R, "% resistant": (100 * d.n_R / d.n).round(1),
    "Labels in PATRIC": d.patric, "Labels only in CABBAGE": d.cabbage_only,
    "Strains": d.n_clusters,
    **{c: d[c] for c in f1_cols},
}).sort_values(["Species", "Drug class (broad)", "Antibiotic"])

summary = (tab.pivot_table(index="Species", columns="Genetic basis of resistance", values="Antibiotic", aggfunc="count", fill_value=0)
           .reindex(columns=["Acquired", "Mutational", "Mixed"], fill_value=0))
summary.loc["Total"] = summary.sum()
summary["Cohorts"] = summary.sum(axis=1)

readme = pd.DataFrame({"Item": [
    "Contents", "Genetic basis of resistance", "  Acquired", "  Mutational", "  Mixed",
    "Labels", "Labels in PATRIC / only in CABBAGE", "Strains", "F1 columns"], "Definition": [
    "One row per species-antibiotic cohort in the benchmark (150 cohorts).",
    "Dominant genetic basis of resistance for the species-drug pair, assigned from the literature and resistance-gene catalogues.",
    "Resistance mainly conferred by genes gained through horizontal gene transfer (for example β-lactamases, aminoglycoside-modifying enzymes, mecA).",
    "Resistance mainly conferred by chromosomal mutation of existing genes or regulatory regions, including mosaic alleles formed by recombination (for example gyrA, rpoB, penA mosaics).",
    "Both acquired genes and chromosomal mutations contribute substantially.",
    "Resistant/susceptible labels in the benchmark, after deduplication and subsampling.",
    "Labels traced to source records, split by whether any source record came from PATRIC (BV-BRC).",
    "Strains used for strain-grouped cross-validation (PopPUNK clusters; fastlin lineages for M. tuberculosis).",
    "Mean F1-macro across five folds for LightGBM, per representation and cross-validation scheme."]})

OUT.parent.mkdir(parents=True, exist_ok=True)
with pd.ExcelWriter(OUT, engine="openpyxl") as xw:
    readme.to_excel(xw, sheet_name="README", index=False)
    tab.to_excel(xw, sheet_name="Cohorts", index=False)
    summary.to_excel(xw, sheet_name="Summary")
    for ws in xw.book.worksheets:
        ws.freeze_panes = "A2" if ws.title != "Summary" else "B2"
        for col in ws.columns:
            w = max(len(str(c.value)) if c.value is not None else 0 for c in col)
            ws.column_dimensions[col[0].column_letter].width = min(max(10, w + 2), 70)
print(summary.to_string())
print("written", OUT)
