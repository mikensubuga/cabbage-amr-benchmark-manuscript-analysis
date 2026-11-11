# Retraining the benchmark models on a laptop

The main analysis in this repository starts from the benchmark's predictions. This folder goes one step back: it
retrains the models with the benchmark pipeline ([CABBAGE_analyses](https://github.com/rderelle/CABBAGE_analyses),
commit `d6ec964`, the version used for the paper) on the cohorts small enough for a laptop, and compares every
prediction with the published one.

**Included:** the 19 cohorts of *Staphylococcus aureus* (14) and *Neisseria gonorrhoeae* (5), with gene
presence/absence, gene copy number and short variants, and the models LightGBM, SGD logistic regression and random
forest, under random and strain-grouped cross-validation. **Not included:** unitigs (730,000–1,530,000 features
per species; about 1.5 hours per fold on a laptop against minutes on the cluster) and Kover (needs the Kover software).

## Run it

```sh
conda env create -f environment.yml && conda activate cabbage-benchmark-demo   # training versions (Methods)
# unpack the demo data (Zenodo, doi:10.5281/zenodo.24140886, cabbage-amr-benchmark-demo-inputs.zip) into this folder
./run_demo.sh          # 3 cohorts, about 35 minutes: S. aureus tetracycline and ciprofloxacin, N. gonorrhoeae penicillin
./run_demo.sh --all    # all 19 cohorts, an estimated 4-5 hours
```

`run_demo.sh` checks the data (`data_check.py`), clones the pipeline at the paper's commit (or uses `PIPELINE_DIR`
if set), runs it on each cohort's config and then `compare.py`, which reports per run whether every isolate was in
the same test fold, the share of identical calls, the largest difference in predicted probability and the
fold-mean F1-macro of the published and the new run.

## What to expect

- **Folds** are identical to the published ones for every model and representation. The benchmark draws them once
  per cohort and CV scheme from the cohort's seed (in each config), so every model is trained and tested on the
  same isolates; all comparisons in the paper are paired on these folds.
- **LightGBM** reproduces the published predictions exactly on every representation: every call and every
  predicted probability (stored to four decimals). It has no random component with the benchmark's settings.
- **SGD logistic regression** reproduces exactly on gene features. On short variants it matches closely but not
  exactly (99.6–99.97% of calls identical, fold-mean F1-macro within 0.004): the published short-variant runs
  (May 2026) used the SGD wrapper as it stood before it was first committed to the pipeline (commit `67d3e36`, 26
  May 2026), whereas the gene-feature runs (September 2026) reproduce exactly with the pinned commit.
- **Random forest** matches closely but not exactly. The pipeline seeds the folds but does not pass the seed to the
  random forest itself, so the trees differ between runs: in our tests 99.3–100% of calls were identical and
  fold-mean F1-macro differed by up to 0.025 for a cohort, as much as between two reruns on one machine.

`compare.py` passes when every fold is identical and LightGBM is exact, and reports the F1 difference of every run
that is close but not exact. On the three quick cohorts: 54 runs, folds identical in all, 30 exact (LightGBM 18 of
18), 24 close.

## Contents

```text
configs/            one pipeline config per cohort: the published config (seed, CV, model settings) with local paths
data/               (from the Zenodo archive) cohort phenotypes, PopPUNK strains, feature matrices and the
                    published predictions for these cohorts (data/reference/); data_manifest.tsv lists every file
environment.yml     conda environment with the training versions: Python 3.10, scikit-learn 1.7.2, LightGBM 4.6.0
run_demo.sh         run the pipeline on the cohorts and compare
compare.py          compare a results folder with the published predictions
```
