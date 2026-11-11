"""Label provenance for R6: benchmark label vs the source-reported phenotype ('resistance_phenotype')
vs CABBAGE's 2025 re-interpretations (Updated_phenotype_CLSI / _EUCAST), and whether the
breakpoint effect holds when the reported phenotype is used as the label.
All fields come from the one MIC record selected per isolate-drug pair in scripts/50 (isolate_error_floor_robust.parquet).
Outputs: tables/F_label_provenance*.tsv"""
from pathlib import Path
import re
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]
norm = lambda s: re.sub(r"[^a-z0-9]", "", str(s).lower())
ALIAS = {"rifampicin": "rifampin", "paminosalicylicacid": "paraaminosalicylicacid"}
lab = lambda s: s.astype(str).str.lower().str.strip().map({"resistant": 1, "susceptible": 0, "intermediate": 2})

f = pd.read_parquet(ROOT / "data/derived/isolate_error_floor_robust.parquet")
rec = pd.read_parquet(ROOT / "data/derived/cabbage_amr_records_7sp.parquet",
                      columns=["species", "antibiotic_name", "BioSample_ID", "gen_measurement", "resistance_phenotype",
                               "Updated_phenotype_CLSI", "Updated_phenotype_EUCAST", "ast_standard", "database", "collection_year"])
rec["key"] = rec.antibiotic_name.map(norm)
f["key"] = f.antibiotic.map(norm).replace(ALIAS)
# reported phenotype and 2025 re-interpretations of the SAME record that supplied the MIC (selected in scripts/50);
# std_rec / collection year from that record too
m = f.rename(columns={"resistance_phenotype": "resistance_phenotype", "Updated_phenotype_CLSI": "clsi_rec",
                      "Updated_phenotype_EUCAST": "eucast_rec", "ast_standard": "std_rec"}).copy()
m["rep"], m["clsi"], m["eucast"] = lab(m.resistance_phenotype), lab(m.clsi_rec), lab(m.eucast_rec)
m["y"] = m.y_true

pd.set_option("display.width", 220)
print("=== 1. agreement between the four phenotype sources (pairs with an informative MIC) ===")
rows = []
for a, b in [("y", "rep"), ("y", "clsi"), ("y", "eucast"), ("rep", "clsi"), ("rep", "eucast"), ("clsi", "eucast")]:
    ok = m[a].isin([0, 1]) & m[b].isin([0, 1])
    rows.append(dict(pair=f"{a} vs {b}", n=int(ok.sum()), agreement=(m.loc[ok, a] == m.loc[ok, b]).mean()))
print(pd.DataFrame(rows).round(4).to_string(index=False))

print("\n=== 2. when the reported phenotype and CLSI-2025 disagree, which does the benchmark label follow? ===")
dis = m[m.rep.isin([0, 1]) & m.clsi.isin([0, 1]) & (m.rep != m.clsi)]
print(f"n = {len(dis):,}; label = reported {(dis.y == dis.rep).mean():.3f}; label = CLSI-2025 {(dis.y == dis.clsi).mean():.3f}")
print("by source standard of the record:", dis.groupby(dis.std_rec.fillna("none")).apply(lambda g: f"{len(g)} pairs, follows CLSI {np.mean(g.y == g.clsi):.2f}").to_dict())
noup = m[m.rep.isin([0, 1]) & ~m.clsi.isin([0, 1])]
print(f"pairs without a CLSI re-interpretation: {len(noup):,}; label = reported {(noup.y == noup.rep).mean():.4f}")

print("\n=== 3. reported vs CLSI-2025 disagreement by era (outdated breakpoints) ===")
yr = pd.to_numeric(m.collection_year, errors="coerce")
m["era"] = pd.cut(yr, [-np.inf, 2009, 2014, 2019, np.inf], labels=["<2010", "2010-14", "2015-19", "2020+"])
both = m[m.rep.isin([0, 1]) & m.clsi.isin([0, 1])]
print(both.groupby("era", observed=True).apply(lambda g: pd.Series({"n": len(g), "reported_vs_CLSI2025_disagree": np.mean(g.rep != g.clsi)})).round(4))

print("\n=== 4. breakpoint effect with the REPORTED phenotype as the label ===")
r = m[m.rep.isin([0, 1])].copy()
r["err_rep"] = (r.y_pred_rnd != r.rep)
r["near"] = r.k.isin([0, 1])
def mh(df, out, exp):
    num = den = 0.0
    for _, g in df.groupby(["species", "antibiotic"]):
        a = (g[exp] & g[out]).sum(); b = (g[exp] & ~g[out]).sum(); c = (~g[exp] & g[out]).sum(); d = (~g[exp] & ~g[out]).sum(); n = a + b + c + d
        if n: num += a * d / n; den += b * c / n
    return num / den
prof = r.assign(k=r.k.clip(-3, 5)).groupby("k").agg(n=("rep", "size"), lgbm_error_vs_reported=("err_rep", "mean"),
                                                   lgbm_error_vs_benchmark=("lgbm_error", "mean")).round(3)
print(prof)
print(f"MH OR near breakpoint -> LGBM error, reported label: {mh(r, 'err_rep', 'near'):.2f}  | benchmark label: {mh(r.assign(e=r.lgbm_error.astype(bool)), 'e', 'near'):.2f}")
prof.reset_index().to_csv(ROOT / "tables/F_label_provenance_profile.tsv", sep="\t", index=False)
pd.DataFrame(rows).to_csv(ROOT / "tables/F_label_provenance_agreement.tsv", sep="\t", index=False)
# per-isolate label sources, for the common-set comparison in scripts/54
m[["species", "antibiotic", "sample_id", "y", "rep", "clsi", "eucast", "k", "y_pred_rnd"]].to_parquet(ROOT / "data/derived/isolate_label_sources.parquet")
