#!/usr/bin/env bash
# Retrain the benchmark models on the laptop-sized cohorts and compare with the published predictions.
#
#   ./run_demo.sh            three cohorts, one per genetic basis of resistance (about 20-30 minutes)
#   ./run_demo.sh --all      all 19 S. aureus and N. gonorrhoeae cohorts (several hours)
#
# Needs: the conda environment in environment.yml (activated), the demo data unpacked into data/ (see README),
# and the benchmark pipeline: set PIPELINE_DIR to a clone of github.com/rderelle/CABBAGE_analyses, or let this
# script clone it at the commit used for the paper.
set -euo pipefail
cd "$(dirname "$0")"
PIPELINE_COMMIT=d6ec964
QUICK="Staphylococcus_aureus_tetracycline Staphylococcus_aureus_ciprofloxacin Neisseria_gonorrhoeae_penicillin"

python data_check.py
if [[ -z "${PIPELINE_DIR:-}" ]]; then
  PIPELINE_DIR=CABBAGE_analyses
  if [[ ! -d $PIPELINE_DIR ]]; then
    git clone -q https://github.com/rderelle/CABBAGE_analyses.git "$PIPELINE_DIR"
  fi
  git -C "$PIPELINE_DIR" checkout -q "$PIPELINE_COMMIT"
fi
[[ "$(git -C "$PIPELINE_DIR" rev-parse --short=7 HEAD)" == "$PIPELINE_COMMIT" ]] ||
  echo "warning: pipeline at $(git -C "$PIPELINE_DIR" rev-parse --short=7 HEAD), the paper used $PIPELINE_COMMIT"
RUN="$PIPELINE_DIR/scripts/benchmark/run_experiment.py"

if [[ "${1:-}" == "--all" ]]; then COHORTS=$(ls configs | sed 's/\.yaml$//'); else COHORTS=$QUICK; fi
mkdir -p results logs
for c in $COHORTS; do
  t0=$SECONDS; printf "%-48s" "$c"
  if python "$RUN" --config "configs/$c.yaml" --results-dir results > "logs/$c.log" 2>&1; then
    printf "ok   %5ss\n" $((SECONDS - t0))
  else
    printf "FAIL (see logs/%s.log)\n" "$c"; exit 1
  fi
done
python compare.py results
