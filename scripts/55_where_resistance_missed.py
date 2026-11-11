"""Where is resistance missed? Very major errors (resistant isolate called susceptible) of LightGBM-unitigs
under random CV, by (i) lineage-atypical status (resistant isolate in a lineage that is mostly susceptible in
the training folds) and (ii) borderline MIC (lowest resistant dilution, k = +1).
Outputs: tables/W_vme_by_cohort.tsv, tables/W_vme_by_species.tsv, tables/W_vme_decomposition.tsv"""
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
DER, TAB = ROOT / "data/derived", ROOT / "tables"
pr = pd.read_parquet(DER / "predictions_long.parquet", filters=[("model", "==", "lightgbm"), ("representation", "==", "unitigs"),
                                                              ("cv_strategy", "==", "random")],
                     columns=["species", "antibiotic", "sample_id", "y_true", "y_pred"])
for c in ["species", "antibiotic", "sample_id"]:
    pr[c] = pr[c].astype(str)
d = pr.merge(pd.read_parquet(DER / "isolate_lineage_atypical.parquet"))
R = d[d.y_true == 1].assign(vme=lambda x: x.y_pred == 0)
coh = R.groupby(["species", "antibiotic"]).apply(lambda g: pd.Series({
    "n_R": len(g), "n_R_atypical": int(g.atyp.sum()), "vme_typical": g[~g.atyp].vme.mean(), "vme_atypical": g[g.atyp].vme.mean(),
    "vme_overall": g.vme.mean(), "share_vme_from_atypical": g[g.vme].atyp.mean() if g.vme.any() else float("nan")})).reset_index()
coh.to_csv(TAB / "W_vme_by_cohort.tsv", sep="\t", index=False)
sp = R.groupby(["species", "atyp"]).agg(n=("vme", "size"), vme=("vme", "mean"), vmes=("vme", "sum")).reset_index()
sp["share_of_R"] = sp.n / sp.groupby("species").n.transform("sum"); sp["share_of_vme"] = sp.vmes / sp.groupby("species").vmes.transform("sum")
sp.to_csv(TAB / "W_vme_by_species.tsv", sep="\t", index=False)
k = pd.read_parquet(DER / "isolate_error_floor_robust.parquet", columns=["species", "antibiotic", "sample_id", "k"])
Rk = R.merge(k).dropna(subset=["k"]).assign(border=lambda x: x.k == 1)
dec = Rk.groupby(["atyp", "border"]).agg(n=("vme", "size"), vme_rate=("vme", "mean"), vmes=("vme", "sum")).reset_index()
dec["share_of_R"] = dec.n / dec.n.sum(); dec["share_of_vme"] = dec.vmes / dec.vmes.sum()
dec.to_csv(TAB / "W_vme_decomposition.tsv", sep="\t", index=False)
c = coh[coh.n_R_atypical >= 10]
print(f"cohorts with >=10 atypical R: {len(c)}; atypical VME higher in {(c.vme_atypical > c.vme_typical).sum()}")
print(sp.round(3).to_string(index=False)); print(dec.round(3).to_string(index=False))
