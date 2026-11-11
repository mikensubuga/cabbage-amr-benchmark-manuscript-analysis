"""Shared drug-level determinant rules (AMRFinderPlus class/subclass -> drug), used by scripts 29 and 30."""
import numpy as np

CLS = {"Quinolones": {"QUINOLONE"}, "Beta-lactams": {"BETA-LACTAM"}, "Aminoglycosides": {"AMINOGLYCOSIDE"},
       "Tetracyclines": {"TETRACYCLINE"}, "Folate pathway inhibitors": {"SULFONAMIDE", "TRIMETHOPRIM"},
       "Macrolides": {"MACROLIDE"}, "Lincosamides": {"LINCOSAMIDE"}, "Phenicols": {"PHENICOL"}, "Polymyxins": {"COLISTIN"},
       "Rifamycins": {"RIFAMYCIN"}, "Fosfomycin": {"FOSFOMYCIN"}, "Nitrofurans": {"NITROFURAN"}}
PEN = {"ampicillin", "amoxicillin", "piperacillin", "penicillin", "ticarcillin"}
CARB = {"meropenem", "imipenem", "ertapenem", "doripenem"}
MRSA = {"methicillin", "oxacillin"}


def drug_rule(ab, cls_broad, sp):
    a = ab.lower()
    if cls_broad == "Beta-lactams":
        if a in MRSA or (sp == "Staphylococcus_aureus" and a == "cefoxitin"):
            return lambda c, sc: "METHICILLIN" in sc
        if a in CARB:
            return lambda c, sc: "CARBAPENEM" in sc
        if a in PEN:
            return lambda c, sc: "BETA-LACTAM" in c
        return lambda c, sc: ("CEPHALOSPORIN" in sc) or ("CARBAPENEM" in sc)
    if cls_broad in ("Aminoglycosides", "Macrolides", "Lincosamides"):
        return lambda c, sc: a.upper() in sc.split("/")
    if cls_broad == "Phenicols":
        return lambda c, sc: "CHLORAMPHENICOL" in sc
    if cls_broad == "Tetracyclines":
        return lambda c, sc: ("TIGECYCLINE" in sc) if a == "tigecycline" else ("TETRACYCLINE" in sc)
    if cls_broad == "Folate pathway inhibitors":
        if "trimethoprim" in a and "sulfa" in a:
            return None
        return (lambda c, sc: "TRIMETHOPRIM" in c) if "trimethoprim" in a else (lambda c, sc: "SULFONAMIDE" in c)
    toks = CLS[cls_broad]
    return lambda c, sc: bool(toks & set(c.split("/")))


