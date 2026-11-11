"""Single source of the antibiotic class mapping for every analysis script.

Mechanism labels and drug classes: data/antibiotic_class_mapping_clean.csv (Supplementary Data 1).
Cohort tier (PATRIC baseline / CABBAGE-enriched): amr_benchmark_results_v2/metadata/cohorts_index_full.tsv.

Returns one row per cohort (species and antibiotic spelled as in the CSV, with spaces) with:
species, antibiotic, drug_class_specific, drug_class_broad, mechanism, key_resistance_mechanisms, tier.
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MAPPING = ROOT / "data/antibiotic_class_mapping_clean.csv"
COHORTS = ROOT / "amr_benchmark_results_v2/metadata/cohorts_index_full.tsv"


def load_class_mapping():
    out = pd.read_csv(MAPPING).rename(columns={"resistance_mechanism": "mechanism"})
    tier = pd.read_csv(COHORTS, sep="\t")[["species", "antibiotic", "tier"]]
    out = out.merge(tier, on=["species", "antibiotic"], how="left", validate="one_to_one")
    assert len(out) == 150, len(out)
    assert out.mechanism.isin(["acquired", "mutational", "mixed"]).all()
    assert out.tier.notna().all()
    return out
