"""Drug-class determinant diagnostic: number of AMRFinderPlus determinants of the drug's class per isolate,
by MIC position relative to the breakpoint (includes intrinsic genes and M. tuberculosis; Fig. 6f instead
uses drug-level determinants with intrinsic elements removed from scripts/30_breakpoint_genotypes.py).
Class mapping: drug_class_broad -> AMRFinderPlus 'Class' tokens. Output: tables/F_determinants_by_k.tsv"""
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]
CLS = {"Quinolones": {"QUINOLONE"}, "Beta-lactams": {"BETA-LACTAM"}, "Aminoglycosides": {"AMINOGLYCOSIDE"},
       "Tetracyclines": {"TETRACYCLINE"}, "Folate pathway inhibitors": {"SULFONAMIDE", "TRIMETHOPRIM"},
       "Macrolides": {"MACROLIDE"}, "Phenicols": {"PHENICOL"}, "Polymyxins": {"COLISTIN"}, "Rifamycins": {"RIFAMYCIN"},
       "Lincosamides": {"LINCOSAMIDE"}, "Fosfomycin": {"FOSFOMYCIN"}}
f = pd.read_parquet(ROOT / "data/derived/isolate_error_floor_robust.parquet",
                    columns=["species", "antibiotic", "sample_id", "y_true", "k", "consensus_error", "lgbm_error"])
f = f[f.k.notna()]
cov = pd.read_csv(ROOT / "data/derived/cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "drug_class_broad"]]
f = f.merge(cov)
out = []
for sp, g in f.groupby("species"):
    a = pd.read_csv(ROOT / f"data/external/AMRFinder/{sp}/amrfinder_results.tsv", sep="\t", dtype=str,
                    usecols=["Name", "Element type", "Class", "Element subtype"])
    a = a[a["Element type"] == "AMR"]
    a["toks"] = a.Class.str.split("/")
    a = a.explode("toks")
    for cls, h in g.groupby("drug_class_broad"):
        if cls not in CLS:
            continue
        cnt = a[a.toks.isin(CLS[cls])].groupby("Name").size()
        pts = a[a.toks.isin(CLS[cls]) & (a["Element subtype"] == "POINT")].groupby("Name").size()
        out.append(h.assign(n_det=h.sample_id.map(cnt).fillna(0), n_point=h.sample_id.map(pts).fillna(0)))
d = pd.concat(out)
d.to_parquet(ROOT / "data/derived/isolate_determinants.parquet", index=False)
t = d.assign(k=d.k.clip(-3, 5)).groupby(["k"]).agg(n=("n_det", "size"), mean_determinants=("n_det", "mean"),
                                                   share_with_any=("n_det", lambda x: (x > 0).mean()),
                                                   persistent_error=("consensus_error", "mean")).round(3)
print("pooled over cohorts (drug-class determinants from AMRFinderPlus):"); print(t)
# within-cohort: are persistent errors at +1 the isolates with fewer determinants than correctly classified +1 isolates?
p1 = d[d.k == 1]
w = p1.groupby(["species", "antibiotic", "consensus_error"]).n_det.mean().unstack()
w = w.dropna()
print(f"\nat the first resistant dilution (k=+1), within cohorts: mean determinants persistent-error {w[True].mean():.2f} vs "
      f"correctly classified {w[False].mean():.2f}; cohorts where errors carry fewer: {(w[True] < w[False]).mean():.2f} (n={len(w)})")
for sp, cls in [("Escherichia_coli", "Quinolones"), ("Mycobacterium_tuberculosis", "Rifamycins"), ("Neisseria_gonorrhoeae", "Quinolones")]:
    x = d[(d.species == sp) & (d.drug_class_broad == cls)]
    if len(x):
        print(f"\n{sp} {cls}: mean determinants by k\n", x.assign(k=x.k.clip(-2, 5)).groupby("k").n_det.mean().round(2).to_dict())
t.reset_index().to_csv(ROOT / "tables/F_determinants_by_k.tsv", sep="\t", index=False)
