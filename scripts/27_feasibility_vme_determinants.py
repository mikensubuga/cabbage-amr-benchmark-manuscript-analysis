"""FEASIBILITY CHECK 1 (2026-10-14): do missed resistant isolates (very major errors) carry a known determinant?

For LightGBM with unitigs, every resistant isolate is either called resistant (true positive) or missed (VME).
For each isolate we ask whether AMRFinderPlus (per-genome results, database used on the server) found a known
determinant of the cohort's drug: an AMR element of the drug's class, or a point mutation in a gene catalogued for
that class / named in the cohort's mechanism annotation. M. tuberculosis is excluded: AMRFinderPlus reports no TB
resistance mutations.
  - missed WITH a determinant  -> the information was in the genome; the model did not use it (model failure)
  - missed WITHOUT a determinant -> no catalogued explanation (unknown mechanism, label problem, or AMRFinder gap)
Output: tables/feasibility_vme_determinants.tsv (per cohort x CV) and a printed summary.
"""
from pathlib import Path
import re
import pandas as pd
from class_map import load_class_mapping

ROOT = Path(__file__).resolve().parents[1]
CLS = {"Quinolones": {"QUINOLONE"}, "Beta-lactams": {"BETA-LACTAM"}, "Aminoglycosides": {"AMINOGLYCOSIDE"},
       "Tetracyclines": {"TETRACYCLINE"}, "Folate pathway inhibitors": {"SULFONAMIDE", "TRIMETHOPRIM"},
       "Macrolides": {"MACROLIDE"}, "Lincosamides": {"LINCOSAMIDE"}, "Phenicols": {"PHENICOL"}, "Polymyxins": {"COLISTIN"},
       "Rifamycins": {"RIFAMYCIN"}, "Fosfomycin": {"FOSFOMYCIN"}, "Nitrofurans": {"NITROFURAN"}}

PEN = {"ampicillin", "amoxicillin", "piperacillin", "penicillin", "ticarcillin"}
CARB = {"meropenem", "imipenem", "ertapenem", "doripenem"}
INHIB = {"amoxicillin_clavulanic_acid", "ampicillin_sulbactam", "piperacillin_tazobactam", "ticarcillin_clavulanic_acid"}
MRSA = {"methicillin", "oxacillin"}


def drug_rule(ab, cls_broad, sp):
    """Return a predicate on (Class, Subclass) for elements that confer resistance to this drug (drug-level, not class)."""
    a = ab.lower()
    if cls_broad == "Beta-lactams":
        if a in MRSA or (sp == "Staphylococcus_aureus" and a == "cefoxitin"):
            return lambda c, sc: "METHICILLIN" in sc
        if a in CARB:
            return lambda c, sc: "CARBAPENEM" in sc
        if a in PEN:
            return lambda c, sc: "BETA-LACTAM" in c
        return lambda c, sc: ("CEPHALOSPORIN" in sc) or ("CARBAPENEM" in sc)          # cephalosporins, aztreonam, inhibitor combos
    if cls_broad == "Aminoglycosides":
        return lambda c, sc: a.upper() in sc.split("/")
    if cls_broad in ("Macrolides", "Lincosamides"):
        return lambda c, sc: a.upper() in sc.split("/")
    if cls_broad == "Phenicols":
        return lambda c, sc: "CHLORAMPHENICOL" in sc
    if cls_broad == "Tetracyclines":
        return lambda c, sc: ("TIGECYCLINE" in sc) if a == "tigecycline" else ("TETRACYCLINE" in sc)
    if cls_broad == "Folate pathway inhibitors":
        if "trimethoprim" in a and "sulfa" in a:
            return None                                                                    # needs sul AND dfr: handled below
        return (lambda c, sc: "TRIMETHOPRIM" in c) if "trimethoprim" in a else (lambda c, sc: "SULFONAMIDE" in c)
    toks = CLS[cls_broad]
    return lambda c, sc: bool(toks & set(c.split("/")))


cov = pd.read_csv(ROOT / "data/derived/cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "drug_class_broad", "mechanism"]]
cm = load_class_mapping().assign(species=lambda d: d.species.str.replace(" ", "_"))
norm = lambda s: s.str.lower().str.replace(r"[^a-z0-9]", "", regex=True)
cov = cov.assign(k=norm(cov.antibiotic)).merge(cm.assign(k=norm(cm.antibiotic))[["species", "k", "key_resistance_mechanisms"]],
                                               on=["species", "k"], how="left").drop(columns="k")
cov = cov[(cov.species != "Mycobacterium_tuberculosis") & cov.drug_class_broad.isin(CLS)]

pred_all = pd.read_parquet(ROOT / "data/derived/predictions_long.parquet",
                           filters=[("model", "==", "lightgbm"), ("representation", "==", "unitigs")],
                           columns=["sample_id", "y_true", "y_pred", "species", "antibiotic", "cv_strategy"])
pred = pred_all[pred_all.y_true == 1]
# susceptible isolates per cohort (one CV scheme is enough: same isolates), used to drop intrinsic / non-discriminating elements
sus = pred_all[(pred_all.y_true == 0) & (pred_all.cv_strategy == "random")][["species", "antibiotic", "sample_id"]]
INTRINSIC_MAX = 0.5   # an element present in >= 50% of the cohort's susceptible isolates is not counted as a determinant
rows = []
for sp, cs in cov.groupby("species"):
    a = pd.read_csv(ROOT / f"data/external/AMRFinder/{sp}/amrfinder_results.tsv", sep="\t", dtype=str,
                    usecols=["Name", "Gene symbol", "Element type", "Element subtype", "Class", "Subclass"])
    a = a[(a["Element type"] == "AMR") & (a.Class != "EFFLUX")].fillna({"Subclass": ""}).assign(tok=lambda x: x.Class.str.split("/"), gene=lambda x: x["Gene symbol"].str.split("_").str[0].str.lower())
    for r in cs.itertuples():
        cls = CLS[r.drug_class_broad]
        genes = {t.lower() for t in re.split(r"[^A-Za-z0-9]+", str(r.key_resistance_mechanisms)) if re.fullmatch(r"[a-z]{3,4}[A-Z][A-Za-z0-9]*", t)}
        rule = drug_rule(r.antibiotic, r.drug_class_broad, sp)
        if rule is None:   # trimethoprim-sulfamethoxazole: carriers must have both a sul and a dfr determinant
            su = set(a[a.Class.str.contains("SULFONAMIDE")].Name); tm = set(a[a.Class.str.contains("TRIMETHOPRIM")].Name)
            hit = a[a.Name.isin(su & tm) & (a.Class.str.contains("SULFONAMIDE") | a.Class.str.contains("TRIMETHOPRIM"))]
        else:
            hit = a[pd.Series([rule(c, sc) for c, sc in zip(a.Class, a.Subclass)], index=a.index) | ((a["Element subtype"] == "POINT") & a.gene.isin(genes))]
        s_ids = set(sus[(sus.species == sp) & (sus.antibiotic == r.antibiotic)].sample_id)
        if s_ids:
            prev_s = hit[hit.Name.isin(s_ids)].groupby("Gene symbol").Name.nunique() / len(s_ids)
            hit = hit[~hit["Gene symbol"].isin(prev_s[prev_s >= INTRINSIC_MAX].index)]
        carriers = set(hit.Name)
        s_carry = len(s_ids & carriers) / len(s_ids) if s_ids else float("nan")
        p = pred[(pred.species == sp) & (pred.antibiotic == r.antibiotic)]
        for cv, g in p.groupby("cv_strategy"):
            g = g.assign(det=g.sample_id.isin(carriers), missed=g.y_pred == 0)
            rows.append(dict(species=sp, antibiotic=r.antibiotic, mechanism=r.mechanism, cv=cv, n_R=len(g), n_vme=int(g.missed.sum()), s_carry=s_carry,
                             vme_with_det=int((g.missed & g.det).sum()), vme_without_det=int((g.missed & ~g.det).sum()),
                             tp_with_det=int((~g.missed & g.det).sum()), tp_without_det=int((~g.missed & ~g.det).sum())))
res = pd.DataFrame(rows)
res.to_csv(ROOT / "tables/feasibility_vme_determinants.tsv", sep="\t", index=False)
for cv in ["lineage_aware", "random"]:
    x = res[res.cv == cv]; s = x.sum(numeric_only=True)
    print(f"\n== {cv}: {len(x)} cohorts, {int(s.n_R):,} resistant isolates, {int(s.n_vme):,} missed")
    print(f"  missed resistant isolates carrying a known determinant: {s.vme_with_det / s.n_vme:.1%}")
    print(f"  detected resistant isolates carrying a known determinant: {s.tp_with_det / (s.n_R - s.n_vme):.1%}")
    print(f"  susceptible isolates carrying a counted determinant (median per cohort): {x.s_carry.median():.1%}")
    print(f"  VME rate among R isolates WITH a determinant: {s.vme_with_det / (s.vme_with_det + s.tp_with_det):.1%}; WITHOUT: {s.vme_without_det / (s.vme_without_det + s.tp_without_det):.1%}")
    g = x.groupby("mechanism")[["n_vme", "vme_with_det", "tp_with_det", "n_R"]].sum()
    g["missed_with_det"] = (g.vme_with_det / g.n_vme).round(3); g["detected_with_det"] = (g.tp_with_det / (g.n_R - g.n_vme)).round(3)
    print(g[["n_vme", "missed_with_det", "detected_with_det"]])
    per = x[x.n_vme >= 10].assign(f=lambda d: d.vme_with_det / d.n_vme)
    print(f"  per cohort (>=10 VMEs, n={len(per)}): median share of missed isolates with a determinant {per.f.median():.1%} (IQR {per.f.quantile(.25):.1%}-{per.f.quantile(.75):.1%})")
