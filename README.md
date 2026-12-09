# CABBAGE AMR benchmark: analysis code and data

Code and data to reproduce every table, Supplementary Data file and figure of

> [Manuscript citation to be added.]

The benchmark covers 150 species–antibiotic cohorts from seven bacterial pathogens in CABBAGE, four genomic
representations (short variants, unitigs, gene presence/absence, gene copy number), four model families (LightGBM,
random forest, regularised logistic regression, Kover set covering machine) and two evaluation schemes (random and
strain-grouped cross-validation), with ResFinder and AMRrules evaluated on the same held-out isolates.

This repository starts from the benchmark's predictions and the annotation outputs produced on the HPC cluster; it
does not retrain the models (that takes thousands of CPU hours; see *Upstream steps* below).

## Quick start

```sh
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt   # Python 3.12
Rscript install_R_packages.R                                          # R 4.4
scripts/fetch_data.sh                                                 # get the data archive, check every file
PYTHON=.venv/bin/python ./run_all.sh                                  # about 15 minutes
```

`rsvg-convert` (librsvg) on the `PATH` is needed for the PDF versions of the figures; PNG and SVG are written
without it.

## What it produces

| Output | Script |
|---|---|
| Table 1 | `scripts/63_table1_datasets.py` → `manuscript_tables/Table1_datasets.tsv` |
| Supplementary Data 1 (cohorts, genetic basis of resistance) | `scripts/32_supp_table_cohorts.py` → `manuscript_tables/Supplementary_Data_1_cohorts.xlsx` |
| Supplementary Data 2 (candidate markers) | `scripts/47_supp_data_candidate_markers.py` → `manuscript_tables/Supplementary_Data_2_candidate_markers.xlsx` |
| Source Data (data plotted in every figure panel) | `scripts/64_source_data.py` → `manuscript_tables/Source_Data.xlsx`, one sheet per panel, exported by `save_figure()` as each figure is drawn |
| Fig. 1 | study-design drawing, `data/Fig1_study_design.png` (not generated) |
| Fig. 2 | `R/fig2_overview.R` |
| Fig. 3 | `R/main_fig_representation.R` |
| Fig. 4 | `R/main_fig_markers.R` |
| Fig. 5 | `R/fig5_catalogue.R` |
| Fig. 6 | `R/main_fig_clinical_breakpoint.R` |
| Fig. 7 | `R/main_fig_limits.R` |
| Supplementary Figs 1–11 | `R/figS_*.R` (numbers in `R/figure_numbering.tsv`) |
| Statistics quoted in the text | `tables/*.tsv` (Python scripts 01–62 and the models in `R/*_glmm.R`, `R/*_mixed_model.R`) |
| Review round 1 analyses (Fig. 2d variance grouping, results without *M. tuberculosis*, Fig. 4c by mechanism, strain-grouped lineage-only baseline, capped cohorts, counts before capping) | `review_r1/scripts/RR1_*` → `review_r1/tables/RR1_*.tsv` |

The figure scripts write to a working folder, `build/`; `scripts/export_numbered_figures.py` then copies each
figure to `figures/` under its manuscript number (PNG, SVG, PDF) and `run_all.sh` removes `build/`. Scripts named
`R/panels_*.R` draw panels that the figure scripts assemble; they save nothing themselves. Each script's docstring or
header names its inputs and outputs; `run_all.sh` runs them in dependency order and writes one log per step to `logs/`.

## Layout

```text
run_all.sh                 the whole analysis, in order
scripts/                   Python: analysis tables (numbered by analysis), helpers (class_map, stats_utils, ...)
R/                         R: mixed models, panels (panels_*.R) and figures; theme_cabbage.R holds the palettes and
                           figure export; figure_numbering.tsv maps each figure to its manuscript number
CABBAGE_analyses/          evaluate.py from the benchmark pipeline (github.com/rderelle/CABBAGE_analyses), for metrics
data/
  antibiotic_class_mapping_clean.csv   drug classes and genetic basis of resistance per cohort (Supplementary Data 1)
  feature_counts_by_species.tsv        matrix dimensions per species (Table 1), from the HPC feature matrices
  fastlin_cluster_map.tsv              M. tuberculosis fastlin sublineage per cluster
  Fig1_study_design.png                Fig. 1 (drawing)
  precomputed/                         tables from HPC runs: learning curves (LC_*), SHAP top features, cohorts sent
                                       for SHAP (R1_cohorts), predicted probability by MIC position (F_robust_prob_by_k)
  derived/                             predictions_long.parquet (isolate-level predictions of every configuration),
                                       CABBAGE AST/MIC records, cached AMRFinderPlus/BLAST results for selected features
  external/                            HPC outputs: PopPUNK/fastlin clusters, AMRFinderPlus per isolate, reference
                                       genomes, feature annotation (PanTA), SHAP values, borderline-unitig analysis
amr_benchmark_results_v2/  the parts of the frozen benchmark release that are read: fold metrics, cohort metadata,
                           Kover rules per fold
handover/, pilot/          inputs to and results of two HPC side analyses (feature annotation; training without
                           borderline isolates)
review_r1/scripts/         analyses added in review round 1 (RR1_01–RR1_09; see Notes)

outputs (written by run_all.sh)
figures/                   every figure, named as in the manuscript
manuscript_tables/         Table 1, Supplementary Data 1 and 2
tables/                    every statistic reported in the text, one TSV per analysis
review_r1/tables/          the review-round-1 statistics (RR1_*.tsv); Fig. 2d reads RR1_Fig2d_source_data.tsv
```

## Notes

- **Naming.** Strain-grouped cross-validation is called `lineage_aware` in the release's file and column names.
- **Mechanism labels.** The genetic basis of resistance (acquired / mutational / mixed) per cohort is in
  `data/antibiotic_class_mapping_clean.csv`, with the key determinants and literature evidence for each.
- **External tools.** Scripts 26 and 40 identify selected features with AMRFinderPlus 4.2.7 (database 2026-08-07.1)
  and BLAST+. Their results are cached in `data/derived/*_identity_work/`, so the tools are needed only if the cache
  is removed; then set `AMRFINDER_BIN` (folder with `amrfinder`, `blastn`, `makeblastdb`) and `AMRFINDER_DB`.
- **Data.** The input data (5.2 GB; a 985 MB zip) are archived on Zenodo as *CABBAGE AMR Benchmark*
  ([doi:10.5281/zenodo.24140886](https://doi.org/10.5281/zenodo.24140886));
  `scripts/fetch_data.sh` downloads the archive (or takes the path of a downloaded copy), unpacks it over this folder
  and checks every file against `DATA_MANIFEST.tsv` (MD5) with `scripts/check_data.py`.

- **Review round 1.** `run_all.sh` step 2b runs `review_r1/scripts/` after the models and before the figures:
  RR1_01–02 representation gaps and the mechanism × representation mixed model, also without *M. tuberculosis*;
  RR1_03 matched-representation models and the Fig. 4c known-determinant model (with and without *M. tuberculosis*;
  the acquired/mutational-only fit is a post-hoc sensitivity analysis); RR1_04 variance components with each factor's
  interaction with the cohort grouped with that factor (Fig. 2d); RR1_05 Fig. 4c shares by mechanism and
  representation; RR1_06 the lineage-only baseline under both schemes; RR1_07 capped (46) versus other cohorts
  (Wilcoxon rank-sum and linear mixed models with species as random intercept) and the learning-curve cohorts' training
  size relative to the cohort before capping; RR1_09 labels (and, when
  `amr_benchmark_results_v2/metadata/sample_ast_methods.tsv.gz` is present, genomes) before capping. The genome count
  needs that file, which is not in the Zenodo archive.

## Retraining the models

`benchmark_demo/` retrains LightGBM, SGD logistic regression and random forest with the benchmark pipeline on the
19 *S. aureus* and *N. gonorrhoeae* cohorts (gene features and short variants) and compares every prediction with
the published one; see `benchmark_demo/README.md`.

## Upstream steps (not run here)

Assembly selection, phenotype curation, feature generation (Snippy short variants, unitigs, PanTA pangenomes), model training and
evaluation, ResFinder/AMRrules calls, clustering and SHAP were run on the Imperial College HPC with the CABBAGE
benchmark pipeline (github.com/rderelle/CABBAGE_analyses); see the Methods. The frozen results release they produced
is the starting point of this repository.

## Licence and citation

[To be added.]
