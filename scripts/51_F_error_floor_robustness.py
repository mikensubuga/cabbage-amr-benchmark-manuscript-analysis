"""Robustness of the 'errors concentrate at the breakpoint' finding (R6).

A  Published-breakpoint anchoring. CABBAGE re-interpreted MICs with 2025 CLSI and
   EUCAST breakpoints (R package AMR v3.0.0). Per cohort, the CLSI/EUCAST breakpoint
   is recovered as the MIC cut that reproduces those re-interpreted S/R calls, and
   distance k is recomputed relative to it (instead of our data-derived breakpoint).
B  Strata: broth dilution only; uncensored MICs only; isolate-drug pairs with a
   single CABBAGE record; each source database; each species; lineage-aware CV errors.
C  Model confidence: LightGBM (unitigs, random CV) predicted probability by k, and
   within-cohort rank correlation between predicted probability and log2 MIC.
D  Relabelling: LightGBM calls scored against CLSI-2025 / EUCAST-2025 labels.
E  Replicates: pairs with >=2 MIC records; within-pair MIC spread (dilutions);
   whether the replicates straddle the breakpoint; association with persistent error.
Outputs: tables/F_robust_*.tsv, data/derived/isolate_error_floor_robust.parquet
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
DER, TAB = ROOT / "data" / "derived", ROOT / "tables"
KEY = ["species", "antibiotic"]
RX = re.compile(r"^\s*([<>=]{1,2})?\s*([0-9]*\.?[0-9]+)(?:/[0-9.]+)?\s*(mg/L|mm)\s*$", re.I)
norm = lambda s: re.sub(r"[^a-z0-9]", "", str(s).lower())
ALIAS = {"rifampicin": "rifampin", "paminosalicylicacid": "paraaminosalicylicacid"}


def best_cut(v, op, y):
    vv = np.where(np.isin(op, [">", ">="]), v * 2, v)
    best, b = -1, np.nan
    for c in np.unique(vv):
        a = ((vv > c).astype(int) == y).mean()
        if a > best:
            best, b = a, c
    return b, best


def dist(v, op, b):
    upper = np.isin(op, [">", ">="]); lower = np.isin(op, ["<=", "<"])
    vv = np.where(upper, v * 2, v)
    k = np.round(np.log2(vv / b)).astype(float)
    k[(lower & (v > b)) | (upper & (v < b))] = np.nan
    return k


def mh_or(df, outcome, expo):
    num = den = 0.0
    for _, g in df.groupby(KEY):
        a = (g[expo] & g[outcome]).sum(); b = (g[expo] & ~g[outcome]).sum()
        c = (~g[expo] & g[outcome]).sum(); d = (~g[expo] & ~g[outcome]).sum()
        n = a + b + c + d
        if n:
            num += a * d / n; den += b * c / n
    return num / den if den else np.nan


def profile(df, label):
    t = df.assign(k=df.k.clip(-4, 5)).groupby("k").agg(n=("y_true", "size"), consensus=("consensus_error", "mean"),
                                                         lgbm=("lgbm_error", "mean"))
    t.insert(0, "stratum", label)
    return t.reset_index()


def main():
    pd.set_option("display.width", 220, "display.max_rows", 200)
    f = pd.read_parquet(DER / "isolate_error_floor.parquet")
    f = f[f.k.notna()].copy()
    f["near"] = f.k.isin([0, 1]); f["cons"] = f.consensus_error.astype(bool); f["lgb"] = f.lgbm_error.astype(bool)

    # ---- A: CLSI / EUCAST 2025 anchoring --------------------------------
    rows = []
    for std in ["CLSI", "EUCAST"]:
        col = f"Updated_phenotype_{std}"
        lab = f[col].str.lower().str.strip().map({"resistant": 1, "susceptible": 0})
        kk = pd.Series(np.nan, index=f.index)
        for (sp, ab), g in f[lab.notna()].groupby(KEY):
            y = lab[g.index].astype(int).values
            if y.sum() < 20 or (1 - y).sum() < 20:
                continue
            b, acc = best_cut(g.value.values, g.op.values, y)
            emp = g.value.values  # compare with our empirical breakpoint
            kk[g.index] = dist(g.value.values, g.op.values, b)
            rows.append(dict(standard=std, species=sp, antibiotic=ab, breakpoint=b, agreement=acc))
        f[f"k_{std}"] = kk
    bps = pd.DataFrame(rows)
    ours = pd.read_csv(TAB / "F_empirical_breakpoints.tsv", sep="\t")
    cmp = bps.pivot_table(index=KEY, columns="standard", values="breakpoint").reset_index().merge(ours, on=KEY)
    cmp.to_csv(TAB / "F_robust_breakpoints_vs_published.tsv", sep="\t", index=False)
    print("=== A. breakpoints recovered from CABBAGE 2025 re-interpretation ===")
    print(bps.groupby("standard").agg(cohorts=("agreement", "size"), median_agreement=("agreement", "median")).round(4))
    print("our empirical breakpoint equals CLSI-2025:", round((cmp.empirical_bp == cmp.CLSI).mean(), 3),
          "| EUCAST-2025:", round((cmp.empirical_bp == cmp.EUCAST).mean(), 3),
          "| within one dilution of CLSI:", round((np.abs(np.log2(cmp.empirical_bp / cmp.CLSI)) <= 1).mean(), 3))
    prof = []
    for std in ["CLSI", "EUCAST"]:
        g = f[f[f"k_{std}"].notna()].copy(); g["k"] = g[f"k_{std}"]
        prof.append(profile(g, f"anchored_{std}2025"))
        g["near2"] = g.k.isin([0, 1])
        print(f"  {std}-2025 anchoring: MH OR near->persistent error {mh_or(g, 'cons', 'near2'):.2f}; near->LGBM error {mh_or(g, 'lgb', 'near2'):.2f} (n={len(g):,})")

    # ---- B: strata ----------------------------------------------------------
    rec = pd.read_parquet(DER / "cabbage_amr_records_7sp.parquet", columns=["species", "antibiotic_name", "BioSample_ID", "gen_measurement"])
    rec["key"] = rec.antibiotic_name.map(norm)
    nrec = rec.groupby(["species", "BioSample_ID", "key"]).size().rename("n_records").reset_index()
    f["key"] = f.antibiotic.map(norm).replace(ALIAS)
    f = f.merge(nrec, left_on=["species", "sample_id", "key"], right_on=["species", "BioSample_ID", "key"], how="left")
    strata = {
        "all": f,
        "broth dilution only": f[f.laboratory_typing_method == "broth dilution"],
        "uncensored MIC only": f[f.op == "="],
        "single record only": f[f.n_records == 1],
        "broth + uncensored + single": f[(f.laboratory_typing_method == "broth dilution") & (f.op == "=") & (f.n_records == 1)],
    }
    db = f.database.fillna("").str.split("|").str[0].str.split(";").str[0]
    for dname in db.value_counts().index[:6]:
        strata[f"database: {dname}"] = f[db == dname]
    for sp in sorted(f.species.unique()):
        strata[f"species: {sp}"] = f[f.species == sp]
    out = []
    for name, g in strata.items():
        if len(g) < 2000:
            continue
        prof.append(profile(g, name))
        out.append(dict(stratum=name, n=len(g), cohorts=g[KEY].drop_duplicates().shape[0],
                        cons_at_plus1=g[g.k == 1].consensus_error.mean(), cons_far=g[g.k.abs() >= 3].consensus_error.mean(),
                        mh_or_cons=mh_or(g, "cons", "near"), mh_or_lgbm=mh_or(g, "lgb", "near")))
    st = pd.DataFrame(out)
    print("\n=== B. the breakpoint effect within strata (MH OR within cohorts) ===")
    print(st.round(3).to_string(index=False))
    st.to_csv(TAB / "F_robust_strata.tsv", sep="\t", index=False)

    # lineage-aware CV errors (LightGBM unitigs)
    pr = pd.read_parquet(DER / "predictions_long.parquet", filters=[("model", "==", "lightgbm"), ("representation", "==", "unitigs")],
                         columns=["species", "antibiotic", "cv_strategy", "sample_id", "y_true", "y_pred", "y_prob"])
    for c in ["species", "antibiotic", "cv_strategy", "sample_id"]:
        pr[c] = pr[c].astype(str)
    lin = pr[pr.cv_strategy == "lineage_aware"][KEY + ["sample_id", "y_pred"]].rename(columns={"y_pred": "y_pred_lin"})
    f = f.merge(lin, on=KEY + ["sample_id"], how="left")
    f["lgb_lin"] = (f.y_pred_lin != f.y_true)
    print(f"\nlineage-aware CV: LGBM error at k=+1 {f[f.k==1].lgb_lin.mean():.3f} vs |k|>=3 {f[f.k.abs()>=3].lgb_lin.mean():.3f}; MH OR {mh_or(f, 'lgb_lin', 'near'):.2f}")

    # ---- C: model confidence tracks MIC ------------------------------------
    rnd = pr[pr.cv_strategy == "random"][KEY + ["sample_id", "y_prob"]]
    f = f.merge(rnd, on=KEY + ["sample_id"], how="left")
    c = f.assign(k=f.k.clip(-4, 5)).groupby("k").y_prob.agg(["mean", "median", lambda x: np.mean((x > 0.2) & (x < 0.8))])
    c.columns = ["mean_p_resistant", "median_p", "share_uncertain_0.2_0.8"]
    print("\n=== C. LightGBM predicted P(resistant) by MIC position (random CV) ===")
    print(c.round(3))
    rhos = []
    for (sp, ab), g in f[f.op == "="].groupby(KEY):
        for side, h in [("susceptible side", g[g.y_true == 0]), ("resistant side", g[g.y_true == 1])]:
            if len(h) >= 50 and h.value.nunique() >= 3:
                rhos.append(dict(species=sp, antibiotic=ab, side=side, rho=stats.spearmanr(np.log2(h.value), h.y_prob).statistic))
    rh = pd.DataFrame(rhos)
    print("within-cohort, within-label Spearman rho(log2 MIC, P(resistant)), uncensored MICs:")
    print(rh.groupby("side").rho.describe()[["count", "50%", "25%", "75%"]].round(3))
    print("share of cohorts with rho > 0:", rh.groupby("side").rho.apply(lambda x: round((x > 0).mean(), 3)).to_dict())
    rh.to_csv(TAB / "F_robust_prob_vs_mic.tsv", sep="\t", index=False)

    # ---- D: relabel with a single standard ---------------------------------
    print("\n=== D. LightGBM (random CV) error against a single-standard label ===")
    rnd2 = pr[pr.cv_strategy == "random"][KEY + ["sample_id", "y_pred"]]
    f = f.merge(rnd2.rename(columns={"y_pred": "y_pred_rnd"}), on=KEY + ["sample_id"], how="left")
    for std in ["CLSI", "EUCAST"]:
        lab = f[f"Updated_phenotype_{std}"].str.lower().str.strip().map({"resistant": 1, "susceptible": 0})
        ok = lab.notna()
        flip = (lab[ok] != f.y_true[ok])
        print(f"  {std}-2025 label available {ok.mean():.2f}; differs from benchmark label {flip.mean():.4f}; "
              f"LGBM error vs benchmark label {(f.y_pred_rnd[ok] != f.y_true[ok]).mean():.4f} -> vs {std} label {(f.y_pred_rnd[ok] != lab[ok]).mean():.4f}; "
              f"persistent-error isolates whose {std} label agrees with the models: {(lab[ok & f.cons] != f.y_true[ok & f.cons]).mean():.3f}")

    # ---- E: replicate measurements -----------------------------------------
    print("\n=== E. replicate MIC records for the same isolate and drug ===")
    r = rec.copy()
    m = r.gen_measurement.fillna("").str.extract(RX)
    r["op"], r["value"], r["unit"] = m[0].fillna("=").replace({"==": "="}), pd.to_numeric(m[1]), m[2].str.lower()
    r = r[(r.unit == "mg/l") & (r.op == "=")]
    rep = r.groupby(["species", "BioSample_ID", "key"]).value.agg(["size", "min", "max"]).reset_index()
    rep = rep[rep["size"] >= 2]
    rep["spread_dilutions"] = np.log2(rep["max"] / rep["min"]).round()
    bpk = ours.assign(key=ours.antibiotic.map(norm).replace(ALIAS))[["species", "key", "antibiotic", "empirical_bp"]]
    rep = rep.merge(bpk, on=["species", "key"])
    rep["straddles_bp"] = (rep["min"] <= rep.empirical_bp) & (rep["max"] > rep.empirical_bp)
    print("pairs with >=2 uncensored MIC records:", len(rep), "| spread in dilutions:", rep.spread_dilutions.value_counts().sort_index().to_dict())
    print(f"replicates straddling the breakpoint (labels would disagree): {rep.straddles_bp.mean():.4f}")
    rr = rep.merge(f[KEY + ["sample_id", "consensus_error", "k"]].rename(columns={"sample_id": "BioSample_ID"}), on=["species", "antibiotic", "BioSample_ID"])
    if len(rr):
        print(f"among benchmark isolates with replicates (n={len(rr)}): persistent error | straddling {rr[rr.straddles_bp].consensus_error.mean():.3f} "
              f"(n={rr.straddles_bp.sum()}) vs not straddling {rr[~rr.straddles_bp].consensus_error.mean():.3f}")
    rep.to_csv(TAB / "F_robust_replicates.tsv", sep="\t", index=False)

    pd.concat(prof).to_csv(TAB / "F_robust_profiles.tsv", sep="\t", index=False)
    f.drop(columns=["BioSample_ID"], errors="ignore").to_parquet(DER / "isolate_error_floor_robust.parquet", index=False)


if __name__ == "__main__":
    main()
