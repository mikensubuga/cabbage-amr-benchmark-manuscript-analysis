"""Data for SHAP beeswarm (summary) plots of flagship cohorts, lineage-aware CV, matched representation.
Top 10 features of the run (mean |SHAP| over folds); SHAP values and feature values of the 200 explained test isolates per fold,
pooled over the folds in which the feature was among the stored top 1,000. Feature labels from the identification
(AMR element symbol, else gene name, else 'unplaced'), with a star if the feature was also Kover's top rule in any fold.
Output: tables/SHAP_beeswarm_data.tsv
"""
from pathlib import Path
import glob, re
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FLAG = [("Klebsiella_pneumoniae", "ceftazidime", "gene_cn"), ("Mycobacterium_tuberculosis", "rifampicin", "variants"),
        ("Neisseria_gonorrhoeae", "ciprofloxacin", "variants"), ("Streptococcus_pneumoniae", "penicillin", "unitigs")]
cls = pd.read_csv(ROOT / "tables/SHAP_top_features_classified.tsv", sep="\t")
kov = pd.read_csv(ROOT / "tables/C_kover_marker_known.tsv", sep="\t")


def label(r):
    amr = [x.split("|")[0] for x in str(r.amr).split(";") if x and x != "nan"]
    nm = [x for x in str(r.names).split(";") if x and x != "nan" and not re.match(r"^(ERS\d+_|[A-Z]{2,}\d*_?\d{3,}|Rv\d)", x)]
    nm_any = [x for x in str(r.names).split(";") if x and x != "nan"]
    base = amr[0] if amr else nm[0] if nm else nm_any[0] if nm_any else ("unplaced" if r.representation == "unitigs" else "unnamed gene")
    m = re.match(r".+:(\d+):([ACGTN]+)>([ACGTN]+)$", str(r.feature))
    return f"{base} {m.group(1)} {m.group(2)}>{m.group(3)}" if m else f"{base} ({r.feature})"


rows = []
for sp, ab, rep in FLAG:
    c = cls[(cls.species == sp) & (cls.antibiotic == ab) & (cls.representation == rep) & (cls.cv_strategy == "lineage_aware")].sort_values("rank").head(10)
    ktops = set(kov[(kov.species == sp) & (kov.antibiotic == ab) & (kov.rep == rep) & (kov.cv == "lineage_aware")].top.dropna())
    for f in glob.glob(str(ROOT / f"data/external/shap_out/{sp}/{ab}/{rep}/lightgbm/lineage_aware/*/explanations/shap_values_fold*.npz")):
        z = np.load(f, allow_pickle=True); names = list(z["feature_names"].astype(str))
        for r in c.itertuples():
            if r.feature in names:
                j = names.index(r.feature)
                rows.append(pd.DataFrame(dict(species=sp, antibiotic=ab, representation=rep, rank=r.rank, feature=r.feature,
                                              label=label(r), known=r.category == "known determinant", kover_top=r.feature in ktops,
                                              shap=z["shap_values"][:, j], value=z["X_subset"][:, j], y=z["y_subset"])))
D = pd.concat(rows)
D.to_csv(ROOT / "tables/SHAP_beeswarm_data.tsv", sep="\t", index=False)
print(D.groupby(["species", "antibiotic", "rank", "label", "known", "kover_top"]).size().rename("n").reset_index().to_string(index=False))
