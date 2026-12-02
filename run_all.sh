#!/usr/bin/env bash
# Reproduce every table, Supplementary Data file and figure of the manuscript from the data in this folder.
#
#   ./run_all.sh                 everything (about 15 minutes on a laptop)
#   START_AT=40_E_clinical_errors ./run_all.sh    resume from a step (script name without extension)
#
# Interpreters (override if needed):  PYTHON=python3  RSCRIPT=Rscript
# Logs: logs/<step>.log. Outputs: figures/ (as numbered in the manuscript), manuscript_tables/ (Table 1, Supplementary
# Data 1-2), tables/ (every statistic), data/derived/ (intermediate files). Working figure files go to build/, removed at the end.
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=en_GB.UTF-8 LANG=en_GB.UTF-8   # else R reads UTF-8 literals as bytes and −, ≥, ≤, β render as "..."
PY="${PYTHON:-python3}"
RS="${RSCRIPT:-Rscript}"
LOG=logs; mkdir -p "$LOG"

START_AT="${START_AT:-}"; started=$([[ -z "$START_AT" ]] && echo 1 || echo 0)
step() {  # step <interpreter> <script>
  local t0=$SECONDS name; name=$(basename "$2")
  if [[ $started == 0 ]]; then [[ "${name%.*}" == "$START_AT" ]] && started=1 || { printf "%-44sskip\n" "$name"; return; }; fi
  printf "%-44s" "$name"
  if "$1" "$2" > "$LOG/${name%.*}.log" 2>&1; then
    printf "ok   %4ss\n" $((SECONDS - t0))
  else
    printf "FAIL %4ss  (see %s)\n" $((SECONDS - t0)) "$LOG/${name%.*}.log"; tail -15 "$LOG/${name%.*}.log"; exit 1
  fi
}

echo "== 1. analysis tables (Python) =="
for s in 01_build_analysis_table 10_A1_representation_equivalence 20_C_lineage_gap 21_C_discordant_isolates \
         22_C_kover_marker_stability 26_C_kover_marker_identity 30_B_ml_vs_catalogue 50_F_error_floor \
         51_F_error_floor_robustness 31_label_sources 53_F_label_provenance 54_F_anchor_profiles \
         27_feasibility_vme_determinants 28_feasibility_breakpoint_genotypes 29_missed_resistance \
         30_breakpoint_genotypes 32_supp_table_cohorts 34_error_attribution_feasibility 35_error_attribution_extras \
         36_learning_curve_summary 37_fold_metric_sensitivity 38_borderline_unitigs 40_E_clinical_errors \
         40_shap_feature_identity 41_shap_vs_kover 42_shap_unexplained_errors 43_shap_beeswarm_data \
         44_unexplained_clustering 46_determinant_training_support 47_supp_data_candidate_markers \
         52_F_determinant_gradient 55_where_resistance_missed 56_F_stats_tests 58_mh_bootstrap 57_W_stats_tests 60_metric_robustness; do
  step "$PY" "scripts/$s.py"
done

echo "== 2. statistical models (R) =="
for r in A1_mixed_model C_mixed_model E_vme_drivers R1_variance_decomposition metric_robustness_models shap_glmm \
         W_vme_glmm F_error_floor_glmm panels_representation panels_lineage; do  # the last two write tables read by 61
  step "$RS" "R/$r.R"
done
step "$PY" scripts/61_random_vs_lineage_companion.py
step "$PY" scripts/62_tb_sublineage_relatedness.py
step "$PY" scripts/63_table1_datasets.py

echo "== 2b. review round 1 (review_r1/; Fig. 2d reads RR1_04) =="
mkdir -p review_r1/tables
for s in RR1_01_representation_gaps.py RR1_02_A1_mixed_model.R RR1_03_match_models.R RR1_04_variance.R \
         RR1_05_fig4c_by_representation.py RR1_06_lineage_only_baseline.py RR1_07_capped_cohorts.py RR1_07_capped_lmm.R \
         RR1_09_precap_counts.py; do
  [[ $s == *.R ]] && step "$RS" "review_r1/scripts/$s" || step "$PY" "review_r1/scripts/$s"
done

echo "== 3. figures (R) =="
for r in fig2_overview main_fig_representation main_fig_markers fig5_catalogue main_fig_clinical_breakpoint \
         main_fig_limits figS_label_sources figS_paired_differences figS_representation_by_species \
         figS_marker_stability figS_marker_identity figS_shap_agreement figS_breakpoint_robustness \
         figS_breakpoint_extra figS_borderline_training figS_learning_curves figS_data_selection; do
  step "$RS" "R/$r.R"
done
step "$PY" scripts/export_numbered_figures.py
step "$PY" scripts/64_source_data.py
rm -rf build
echo "done: figures/, manuscript_tables/, tables/"
