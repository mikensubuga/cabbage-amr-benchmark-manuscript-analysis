"""RR1_09: labels and genomes in the 150 cohorts before the cap (handoff task 3).
Pipeline outputs (read-only): amr_benchmark_results_v2/metadata/cohorts_index_full.tsv (per-cohort n before capping, written
by the server cohort builder) and sample_ast_methods.tsv.gz (per biosample x species x antibiotic phenotype for the 1,343,274
entries with an AllTheBacteria assembly). Genomes = distinct biosamples with an R/S label in any of the 150 cohorts.
Writes only review_r1/tables/RR1_09_precap_counts.tsv.
sample_ast_methods.tsv.gz is not in the Zenodo data archive; without it only the label total (from the cohort index) is written.
"""
from pathlib import Path
import pandas as pd

W = Path(__file__).resolve().parents[2]
M, OUT = W / "amr_benchmark_results_v2" / "metadata", W / "review_r1" / "tables"
norm = lambda s: s.astype(str).str.strip().str.lower().str.replace(r"[\s/_-]+", "_", regex=True)

full = pd.read_csv(M / "cohorts_index_full.tsv", sep="\t")
if not (M / "sample_ast_methods.tsv.gz").exists():
    res = pd.DataFrame([("cohorts in pipeline index", len(full)),
                        ("labels before cap (pipeline index, sum n_total)", int(full.n_total.sum())),
                        ("genomes before cap", "needs amr_benchmark_results_v2/metadata/sample_ast_methods.tsv.gz")],
                       columns=["quantity", "value"])
    res.to_csv(OUT / "RR1_09_precap_counts.tsv", sep="\t", index=False)
    print(res.to_string(index=False))
    raise SystemExit(0)
a = pd.read_csv(M / "sample_ast_methods.tsv.gz", sep="\t", usecols=["biosample", "species", "antibiotic", "phenotype"], dtype=str)
for d in (full, a):
    d["sp"], d["ab"] = norm(d.species), norm(d.antibiotic)
a = a[a.phenotype.str.lower().isin(["resistant", "susceptible"])].drop_duplicates(["sp", "ab", "biosample", "phenotype"])
conf = a.groupby(["sp", "ab", "biosample"]).phenotype.transform("nunique") > 1
a = a[~conf]
a = a.merge(full[["sp", "ab", "n_total"]], on=["sp", "ab"])
per = a.groupby(["sp", "ab"]).agg(n_rebuilt=("biosample", "nunique"), n_total=("n_total", "first")).reset_index()

fin = pd.read_parquet(W / "data" / "derived" / "isolate_clusters.parquet", columns=["species", "antibiotic", "sample_id"])
rows = [("cohorts in pipeline index", len(full)),
        ("cohorts matched in AST table", per.shape[0]),
        ("labels before cap (pipeline index, sum n_total)", int(full.n_total.sum())),
        ("labels before cap (rebuilt from AST table)", int(per.n_rebuilt.sum())),
        ("cohorts where rebuilt n = index n", int((per.n_rebuilt == per.n_total).sum())),
        ("genomes before cap (distinct biosamples, rebuilt)", int(a.biosample.nunique())),
        ("labels after cap (isolate_clusters)", len(fin)),
        ("genomes after cap (isolate_clusters)", int(fin.sample_id.nunique())),
        ("final labels whose biosample is in the pre-cap set", int(fin.sample_id.isin(set(a.biosample)).sum())),
        ("final genomes in the pre-cap set", int(fin.drop_duplicates("sample_id").sample_id.isin(set(a.biosample)).sum()))]
res = pd.DataFrame(rows, columns=["quantity", "value"])
res.to_csv(OUT / "RR1_09_precap_counts.tsv", sep="\t", index=False)
print(res.to_string(index=False))
print(per[per.n_rebuilt != per.n_total].head(10).to_string(index=False))
