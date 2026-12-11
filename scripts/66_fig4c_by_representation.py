"""Fig. 4c known-determinant shares by representation x mechanism (reporting gene presence/absence and copy
number separately). Descriptive only. Reads tables/C_kover_marker_known.tsv; writes tables/S_fig4c_by_representation.tsv.
Same filter as R/C_match_models_sensitivity.R / R/C_mixed_model.R model (5): strain-grouped folds with a top rule; mechanism-labelled rows.
"""
from pathlib import Path

import pandas as pd

W = Path(__file__).resolve().parents[1]
OUT = W / "tables"
d = pd.read_csv(W / "tables" / "C_kover_marker_known.tsv", sep="\t")
d = d[(d.cv == "lineage_aware") & d.top.notna() & (d.top != "") & d.mechanism.notna()]
d["known"] = d.category.eq("known determinant")
t = (d.groupby(["mechanism", "rep"]).known.agg(folds="size", known="sum", share="mean").reset_index())
t.to_csv(OUT / "S_fig4c_by_representation.tsv", sep="\t", index=False)
print(t.round(3).to_string(index=False))
