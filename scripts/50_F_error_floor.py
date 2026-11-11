"""Storyline F — a method-invariant error floor and its relation to phenotype
label reliability.

F1  Consensus-error isolates (random CV): misclassified by all 16 machine
    learning configurations (4 models x 4 representations). Share of the best
    configuration's errors; also wrong by ResFinder?
F2  MIC proximity to the breakpoint. MICs (mg/L) from the CABBAGE export
    (data/external/cabbage_db/amr_records.csv). Breakpoint tables are not in
    the export and labels come from several standards and years, so for each
    cohort we estimate an EMPIRICAL breakpoint: the MIC cut-off b (resistant if
    MIC > b) that best agrees with the recorded labels. Each isolate's distance
    k = log2(MIC / b) in doubling dilutions (k <= 0 susceptible side; k = 0 is
    the highest susceptible dilution, k = 1 the lowest resistant dilution).
    'Near breakpoint' = k in {0, 1}. Censored values that straddle b are
    treated as uninformative. Also flag MIC-label discordance: the isolate's
    MIC lies on the other side of b from its label.
F3  CLSI vs EUCAST: where both re-interpreted phenotypes exist in the export,
    are they discordant?
F4  AST method, source database, collection year (for within-cohort models).
One MIC record per isolate x drug: mg/L records only; prefer records whose
phenotype matches the benchmark label; then broth > agar > E-test.
Outputs: data/derived/isolate_error_floor.parquet, tables/F_*.tsv
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DER, TAB = ROOT / "data" / "derived", ROOT / "tables"
ML = ["lightgbm", "random_forest", "sgd_log_loss", "kover"]
KEY = ["species", "antibiotic"]
ALIAS = {"rifampicin": "rifampin", "paminosalicylicacid": "paraaminosalicylicacid"}
METHOD_RANK = {"broth dilution": 0, "agar dilution": 1, "E-test": 2, "disk diffusion": 3}
norm = lambda s: re.sub(r"[^a-z0-9]", "", str(s).lower())
RX = re.compile(r"^\s*([<>=]{1,2})?\s*([0-9]*\.?[0-9]+)(?:/[0-9.]+)?\s*(mg/L|mm)\s*$", re.I)


def consensus_errors():
    pr = pd.read_parquet(DER / "predictions_long.parquet", filters=[("cv_strategy", "==", "random")],
                         columns=["species", "antibiotic", "representation", "model", "sample_id", "y_true", "y_pred"])
    for c in ["species", "antibiotic", "representation", "model", "sample_id"]:
        pr[c] = pr[c].astype(str)
    pr["err"] = (pr.y_true != pr.y_pred).astype(np.int8)
    ml = pr[pr.model.isin(ML)]
    g = ml.groupby(KEY + ["sample_id"]).agg(y_true=("y_true", "first"), n_wrong=("err", "sum"), n_cfg=("err", "size")).reset_index()
    g["consensus_error"] = g.n_wrong == g.n_cfg
    lg = ml[(ml.model == "lightgbm") & (ml.representation == "unitigs")][KEY + ["sample_id", "err"]].rename(columns={"err": "lgbm_error"})
    rf = pr[(pr.model == "resfinder") & (pr.representation == "unitigs")][KEY + ["sample_id", "err"]].rename(columns={"err": "resfinder_error"})
    return g.merge(lg, on=KEY + ["sample_id"]).merge(rf, on=KEY + ["sample_id"])


def parse_records(iso):
    d = pd.read_parquet(DER / "cabbage_amr_records_7sp.parquet")
    d["key"] = d.antibiotic_name.map(norm)
    iso = iso.assign(key=iso.antibiotic.map(norm).replace(ALIAS))
    d = d.merge(iso[KEY + ["sample_id", "key", "y_true"]].drop_duplicates(),
                left_on=["species", "BioSample_ID", "key"], right_on=["species", "sample_id", "key"])
    m = d.gen_measurement.fillna("").str.extract(RX)
    d["op"], d["value"], d["unit"] = m[0].fillna("=").replace({"==": "="}), pd.to_numeric(m[1]), m[2].str.lower()
    d["label_R"] = d.resistance_phenotype.str.lower().eq("resistant").astype(int)
    d["label_match"] = d.label_R == d.y_true
    d["mrank"] = d.laboratory_typing_method.map(METHOD_RANK).fillna(4)
    return d


def empirical_breakpoint(mic, op, y):
    """Cut-off b maximising agreement of (MIC > b) with labels; censored values
    enter at their bound ('<=x' as x; '>x' as 2x)."""
    v = np.where(np.isin(op, [">", ">="]), mic * 2, mic)
    cands = np.unique(v)
    best, b_best = -1, np.nan
    for b in cands:
        acc = ((v > b).astype(int) == y).mean()
        if acc > best:
            best, b_best = acc, b
    return b_best, best


def main():
    pd.set_option("display.width", 250, "display.max_rows", 200)
    iso = consensus_errors()
    print("=== F1 consensus errors (random CV) ===")
    coh = iso.groupby(KEY).agg(n=("y_true", "size"), cons=("consensus_error", "mean"), lg=("lgbm_error", "mean")).reset_index()
    coh["share_of_lgbm_error"] = coh.cons / coh.lg.replace(0, np.nan)
    print(f"median share of isolates in consensus error: {coh.cons.median():.4f}; median share of LGBM-unitigs errors that are consensus: {coh.share_of_lgbm_error.median():.3f}")
    print(f"consensus-error isolates also wrong by ResFinder: {iso[iso.consensus_error].resfinder_error.mean():.3f}")
    print("consensus errors by label: resistant", round(iso[iso.y_true == 1].consensus_error.mean(), 4),
          "| susceptible", round(iso[iso.y_true == 0].consensus_error.mean(), 4))

    rec = parse_records(iso)
    mic = rec[rec.unit == "mg/l"].sort_values(["label_match", "mrank"], ascending=[False, True])
    mic = mic.drop_duplicates(KEY + ["sample_id"])
    bps, rows = [], []
    for (sp, ab), g in mic.groupby(KEY):
        if (g.y_true == 1).sum() < 20 or (g.y_true == 0).sum() < 20:
            continue
        b, acc = empirical_breakpoint(g.value.to_numpy(), g.op.to_numpy(), g.y_true.to_numpy())
        bps.append(dict(species=sp, antibiotic=ab, empirical_bp=b, label_agreement=acc, n_mic=len(g)))
        x = g.copy()
        v = x.value.to_numpy()
        # informativeness of censored values relative to b
        lower = np.isin(x.op, ["<=", "<"])
        upper = np.isin(x.op, [">", ">="])
        ambiguous = (lower & (v > b)) | (upper & (v < b))
        kk = np.round(np.log2(np.where(upper, v * 2, v) / b)).astype(float)
        kk[ambiguous] = np.nan
        x["k"] = kk
        x["mic_side_R"] = np.where(ambiguous, np.nan, (np.where(upper, v * 2, v) > b).astype(float))
        rows.append(x[KEY + ["sample_id", "value", "op", "k", "mic_side_R", "laboratory_typing_method", "database",
                             "ast_standard", "collection_year", "Updated_phenotype_CLSI", "Updated_phenotype_EUCAST", "resistance_phenotype"]])
    bp = pd.DataFrame(bps)
    bp.to_csv(TAB / "F_empirical_breakpoints.tsv", sep="\t", index=False)
    m = pd.concat(rows)
    full = iso.merge(m, on=KEY + ["sample_id"], how="left")
    full["near_bp"] = full.k.isin([0, 1])
    full["mic_label_discordant"] = np.where(full.mic_side_R.isna(), np.nan, (full.mic_side_R != full.y_true).astype(float))
    full.to_parquet(DER / "isolate_error_floor.parquet", index=False)
    print(f"\ncohorts with empirical breakpoint: {len(bp)}; median label agreement at breakpoint {bp.label_agreement.median():.3f}")
    has = full[full.k.notna()]
    print(f"isolates with informative MIC: {len(has):,} of {len(full):,} ({len(has)/len(full):.2f})")

    print("\n=== F2 error rate by distance from the empirical breakpoint (doubling dilutions) ===")
    t = has.assign(k=has.k.clip(-5, 6)).groupby("k").agg(n=("y_true", "size"), consensus=("consensus_error", "mean"),
                                                         lgbm=("lgbm_error", "mean"),
                                                         label_R=("y_true", "mean"), mic_label_disc=("mic_label_discordant", "mean"))
    # ResFinder is scored only in the cohorts in which it calls resistance ("covered"), as in every other ResFinder
    # comparison; in silent/absent cohorts every resistant isolate would otherwise count as a ResFinder error (fixed 2026-10-19)
    covd = pd.read_csv(TAB / "B_ml_vs_resfinder_by_cohort.tsv", sep="\t")
    covd = covd[covd.coverage_class == "covered"][["species", "antibiotic"]].drop_duplicates()
    hc = has.merge(covd, on=["species", "antibiotic"])
    rf = hc.assign(k=hc.k.clip(-5, 6)).groupby("k").agg(n_resfinder=("y_true", "size"), resfinder=("resfinder_error", "mean"))
    t = t.join(rf)
    print(t.round(4))
    t.reset_index().to_csv(TAB / "F_error_by_bp_distance.tsv", sep="\t", index=False)

    # Mantel-Haenszel OR: near breakpoint vs not, consensus error, stratified by cohort
    def mh(df, outcome, expo):
        num = den = 0.0
        for _, g in df.groupby(KEY):
            a = ((g[expo]) & (g[outcome])).sum(); b = ((g[expo]) & (~g[outcome])).sum()
            c = ((~g[expo]) & (g[outcome])).sum(); d_ = ((~g[expo]) & (~g[outcome])).sum()
            n = a + b + c + d_
            if n:
                num += a * d_ / n; den += b * c / n
        return num / den if den else np.nan
    h = has.copy()
    h["consensus_error"] = h.consensus_error.astype(bool)
    h["lgbm_err"] = h.lgbm_error.astype(bool)
    h["disc"] = h.mic_label_discordant == 1
    print(f"\nMH OR (cohort-stratified), near breakpoint -> consensus error: {mh(h, 'consensus_error', 'near_bp'):.2f}; -> LGBM error: {mh(h, 'lgbm_err', 'near_bp'):.2f}")
    print(f"share near breakpoint: consensus-error isolates {h[h.consensus_error].near_bp.mean():.3f} vs others {h[~h.consensus_error].near_bp.mean():.3f}")
    print(f"MIC-label discordant: consensus-error isolates {h[h.consensus_error].disc.mean():.3f} vs others {h[~h.consensus_error].disc.mean():.3f}; MH OR {mh(h, 'consensus_error', 'disc'):.2f}")
    expl = h[h.consensus_error]
    print(f"consensus-error isolates explained by near-breakpoint OR MIC-label discordance: {(expl.near_bp | expl.disc).mean():.3f}")

    print("\n=== F3 CLSI vs EUCAST re-interpretation ===")
    ce = full.dropna(subset=["Updated_phenotype_CLSI", "Updated_phenotype_EUCAST"]).copy()
    for c in ["Updated_phenotype_CLSI", "Updated_phenotype_EUCAST"]:
        ce[c] = ce[c].str.lower().str.strip()
    ce = ce[ce.Updated_phenotype_CLSI.isin(["resistant", "susceptible", "intermediate"]) & ce.Updated_phenotype_EUCAST.isin(["resistant", "susceptible", "intermediate"])]
    ce["std_discordant"] = ce.Updated_phenotype_CLSI != ce.Updated_phenotype_EUCAST
    print(f"isolates with both: {len(ce):,}; discordant: {ce.std_discordant.mean():.3f}")
    print(ce.groupby("species").std_discordant.mean().round(3))
    print(f"consensus error | discordant {ce[ce.std_discordant].consensus_error.mean():.4f} vs concordant {ce[~ce.std_discordant].consensus_error.mean():.4f}; "
          f"MH OR {mh(ce.assign(consensus_error=ce.consensus_error.astype(bool)), 'consensus_error', 'std_discordant'):.2f}")
    ce.groupby(KEY).std_discordant.mean().reset_index().to_csv(TAB / "F_clsi_eucast_discordance.tsv", sep="\t", index=False)

    print("\n=== F4 AST method (isolates with a MIC/zone record) ===")
    print(full.groupby("laboratory_typing_method").agg(n=("y_true", "size"), consensus=("consensus_error", "mean"),
                                                       lgbm=("lgbm_error", "mean")).round(4))


if __name__ == "__main__":
    main()
