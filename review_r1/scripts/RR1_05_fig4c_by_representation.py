"""RR1_05: Fig. 4c shares by representation x mechanism (review round 1, point M4: report gene presence/absence and copy
number separately). Descriptive only. Reads tables/C_kover_marker_known.tsv (read-only); writes review_r1/tables/.
Same filter as RR1_03 / R/C_mixed_model.R model (5): strain-grouped folds with a top rule; mechanism-labelled rows.
"""
from pathlib import Path

import pandas as pd

W = Path(__file__).resolve().parents[2]
OUT = W / "review_r1" / "tables"
d = pd.read_csv(W / "tables" / "C_kover_marker_known.tsv", sep="\t")
d = d[(d.cv == "lineage_aware") & d.top.notna() & (d.top != "") & d.mechanism.notna()]
d["known"] = d.category.eq("known determinant")
t = (d.groupby(["mechanism", "rep"]).known.agg(folds="size", known="sum", share="mean").reset_index())
t.to_csv(OUT / "RR1_05_fig4c_by_representation.tsv", sep="\t", index=False)
print(t.round(3).to_string(index=False))
