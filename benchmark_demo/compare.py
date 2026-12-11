"""Compare a rerun of the benchmark with the published predictions, isolate by isolate.

    python compare.py [results_dir]          (default: results/)

For every run found (cohort x representation x model x CV scheme) reports whether each isolate was in the same test
fold, the share of identical resistant/susceptible calls, the largest difference in predicted probability and the
fold-mean F1-macro of both. Folds must be identical and LightGBM must match exactly. SGD logistic regression matches
exactly on gene features; on short variants the published runs (May 2026) used SGD code from before the pipeline's
first commit of it, so it matches closely but not exactly. The random forest is not seeded in the pipeline, so it
matches only up to run-to-run variation (see README). Exit status 1 if folds or LightGBM differ.
"""
import sys
from pathlib import Path

import pandas as pd
from sklearn.metrics import f1_score

HERE = Path(__file__).resolve().parent
RESULTS = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "results"
ref = pd.read_parquet(HERE / "data/reference/reference_predictions.parquet")
KEY = ["species", "antibiotic", "representation", "model", "cv_strategy"]
ref = ref.set_index(KEY).sort_index()


def fold_f1(d, true, pred):
    return d.groupby("fold").apply(lambda g: f1_score(g[true], g[pred], average="macro"), include_groups=False).mean()


rows = []
for pred in sorted(RESULTS.glob("*/*/*/*/*/*/predictions.csv")):
    sp, drug, rep, model, cv = pred.parts[-7:-2]
    r = ref.loc[(sp, drug, rep, model, cv)].reset_index(drop=True)
    new = pd.read_csv(pred)
    m = r.merge(new, on="sample_id", suffixes=("_pub", "_new"))
    rows.append(dict(cohort=f"{sp.replace('_', ' ')} {drug}", representation=rep, model=model,
                     cv="strain-grouped" if cv == "lineage_aware" else cv,
                     isolates=f"{len(m)}/{len(r)}", same_folds=bool((m.fold_pub == m.fold_new).all()) and len(m) == len(r),
                     identical_calls=round(100 * (m.y_pred_pub == m.y_pred_new).mean(), 2),
                     max_prob_diff=round(float((m.y_prob_pub - m.y_prob_new).abs().max()), 4),
                     f1_published=round(fold_f1(m.rename(columns={"fold_pub": "fold"}), "y_true_pub", "y_pred_pub"), 4),
                     f1_rerun=round(fold_f1(m.rename(columns={"fold_new": "fold"}), "y_true_new", "y_pred_new"), 4)))
if not rows:
    sys.exit(f"no runs found under {RESULTS}")
t = pd.DataFrame(rows)
t["f1_diff"] = (t.f1_rerun - t.f1_published).round(4)
t["result"] = "exact"
t.loc[~(t.same_folds & (t.identical_calls == 100) & (t.max_prob_diff <= 1e-4)), "result"] = "differs"
within_tol = t.same_folds & (t.f1_diff.abs() <= 0.05) & (t.identical_calls >= 95.0)
t.loc[(t.model == "random_forest") & (t.result == "differs") & within_tol, "result"] = "close: RF not seeded"
t.loc[(t.model == "sgd_log_loss") & (t.representation == "variants") & (t.result == "differs") & within_tol,
      "result"] = "close: earlier SGD code"
pd.set_option("display.width", 250)
print(t.to_string(index=False))
lgb = t.model == "lightgbm"
bad = t[(t.result == "differs") | (lgb & (t.result != "exact"))]
print(f"\n{len(t)} runs: folds identical in {t.same_folds.sum()}; exact in {(t.result == 'exact').sum()} "
      f"(LightGBM {(lgb & (t.result == 'exact')).sum()} of {lgb.sum()}); "
      f"close but not exact in {t.result.str.startswith('close').sum()} (largest F1 difference {t.f1_diff.abs().max():.4f}).")
print("PASS" if bad.empty else "FAIL: runs above marked 'differs'")
sys.exit(1 if len(bad) else 0)
