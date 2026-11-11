"""Label provenance: how many benchmark labels were available in PATRIC (now BV-BRC) and how many came only from the
further sources assembled in CABBAGE (reviewer comments DR6/DR7).

Definition. A benchmark label is one resistant/susceptible phenotype for one isolate and one drug, after
deduplication and subsampling (718,767 labels in 150 cohorts). Each label is traced back to its source records in
data/derived/cabbage_amr_records_7sp.parquet and counted as "available in PATRIC" if any of its records lists PATRIC
in `database` (the same rule used by CABBAGE_analyses/scripts/cohorts.py), and as "CABBAGE-only" otherwise.

Why not the cohort index. cohorts_index_*.tsv carries n_patric_S / n_patric_R, but those count source *records* before
subsampling, so they overstate the PATRIC share for the three subsampled species (E. coli, S. enterica,
M. tuberculosis). For the four species that were not subsampled, the two agree to within 1.5 percentage points, which
is the check that validates the approach used here.

Outputs: tables/R1_label_sources_by_species.tsv, tables/R1_label_sources_by_cohort.tsv
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
norm = lambda s: s.str.lower().str.replace(r"[^a-z0-9]", "", regex=True)

rec = pd.read_parquet(ROOT / "data/derived/cabbage_amr_records_7sp.parquet",
                      columns=["species", "antibiotic_name", "BioSample_ID", "database"])
rec["sp"] = rec.species.str.replace(" ", "_")
rec["k"] = norm(rec.antibiotic_name)
src = (rec.groupby(["sp", "k", "BioSample_ID"]).database
       .apply(lambda s: ";".join(s.dropna().unique())).rename("db").reset_index()
       .rename(columns={"BioSample_ID": "sample_id"}))

lab = pd.read_parquet(ROOT / "data/derived/isolate_error_floor.parquet", columns=["species", "antibiotic", "sample_id"])
lab["sp"] = lab.species
lab["k"] = norm(lab.antibiotic)
m = lab.merge(src, on=["sp", "k", "sample_id"], how="left")
m["traced"] = m.db.notna()
m["patric"] = m.db.fillna("").str.contains("PATRIC")

by_coh = m.groupby(["sp", "antibiotic"]).agg(n=("traced", "size"), traced=("traced", "sum"), patric=("patric", "sum")).reset_index()
by_coh["cabbage_only"] = by_coh.traced - by_coh.patric
by_coh.to_csv(ROOT / "tables/R1_label_sources_by_cohort.tsv", sep="\t", index=False)

t = m[m.traced]
g = t.groupby("sp").agg(traced=("patric", "size"), patric=("patric", "sum"))
g["cabbage_only"] = g.traced - g.patric
g["share_patric"] = (g.patric / g.traced).round(3)
g = g.join(m.groupby("sp").size().rename("labels"))
g.reset_index().to_csv(ROOT / "tables/R1_label_sources_by_species.tsv", sep="\t", index=False)
print(g.to_string())
print(f"\nbenchmark labels {len(m):,}; traced to source records {len(t):,} ({m.traced.mean():.1%})")
print(f"  available in PATRIC: {t.patric.sum():,} ({t.patric.mean():.1%})")
print(f"  only from further CABBAGE sources: {(~t.patric).sum():,} ({(~t.patric).mean():.1%})")
print(f"  cohorts where CABBAGE-only labels are the majority: {int((by_coh.cabbage_only > by_coh.patric).sum())} of {len(by_coh)}")

# validation against the release index for the species that were not subsampled
idx = pd.read_csv(ROOT / "amr_benchmark_results_v2/metadata/cohorts_index_full.tsv", sep="\t")
idx["sp"] = idx.species.str.replace(" ", "_")
iv = idx.groupby("sp").apply(lambda d: (d.n_patric_S + d.n_patric_R).sum() / d.n_total.sum(), include_groups=False).rename("index_share")
chk = g[["share_patric"]].join(iv)
chk["not_subsampled"] = ~chk.index.isin(["Escherichia_coli", "Salmonella_enterica", "Mycobacterium_tuberculosis"])
print("\nvalidation (index counts records before subsampling):")
print(chk.round(3).to_string())
