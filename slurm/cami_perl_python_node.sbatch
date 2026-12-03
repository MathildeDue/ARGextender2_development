#!/usr/bin/env bash
# One controller per named node: runs assigned Perl/Python PAIRS sequentially.
# Invokes cami_timing_perl_vs_ascaffold.sbatch with bash and a task index.
#SBATCH --job-name=perl_py_node
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=runs/slurm/%x_%j.out
#SBATCH --error=runs/slurm/%x_%j.err
set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"
NODE=${1:?Usage: sbatch --nodelist=NODE slurm/cami_perl_python_node.sbatch NODE}
[[ $(hostname) == "$NODE" ]] || { echo "Expected node $NODE, running on $(hostname)" >&2; exit 2; }
export UPSTREAM_RESULTS=results
BENCH=perl_vs_ascaffold_timing_20261125
ROOT="$RUNS/cami/$BENCH"
# Task indices follow cami_timing_perl_vs_ascaffold.sbatch:
# 0=sample_0 rep1 (already completed); 1=sample_0 rep2;
# 2,3=sample_2; 4,5=sample_3; 6,7=sample_4; 8,9=sample_6;
# 10,11=sample_12; 12,13=sample_15; 14,15=sample_18.
case "$NODE" in
  poritrin) TASKS=(1 2 3) ;;
  quadra)   TASKS=(4 5 6 7) ;;
  salusa)   TASKS=(8 9 10 11) ;;
  rossak)   TASKS=(12 13 14 15) ;;
  *) echo "Unsupported node $NODE" >&2; exit 2 ;;
esac
SAMPLES=(sample_0 sample_2 sample_3 sample_4 sample_6 sample_12 sample_15 sample_18)
mkdir -p "$ROOT/controllers"
STATUS="$ROOT/controllers/${NODE}_status.tsv"
[[ ! -e "$STATUS" ]] || { echo "Controller status exists: $STATUS" >&2; exit 2; }
printf 'task\tsample\treplicate\tstart\tend\texit_code\n' > "$STATUS"
for TASK in "${TASKS[@]}"; do
  SAMPLE=${SAMPLES[$(( TASK / 2 ))]}
  REP=$(( TASK % 2 + 1 ))
  META="$ROOT/metadata/${SAMPLE}_rep${REP}_status.tsv"
  # Never overwrite or silently skip an interrupted run.
  if [[ -e "$META" || -e "$ROOT/rep$REP/Perl-fixed15/$SAMPLE" || -e "$ROOT/rep$REP/A-scaffold/$SAMPLE" ]]; then
    echo "Existing results/metadata for $SAMPLE rep$REP: investigate before proceeding" >&2
    exit 2
  fi
  START=$(date --iso-8601=seconds)
  echo "Starting task $TASK: $SAMPLE rep$REP on $NODE"
  RC=0
  SLURM_ARRAY_TASK_ID="$TASK" bash "$REPO/slurm/cami_timing_perl_vs_ascaffold.sbatch" || RC=$?
  END=$(date --iso-8601=seconds)
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$TASK" "$SAMPLE" "$REP" "$START" "$END" "$RC" >> "$STATUS"
  (( RC == 0 )) || { echo "Task $TASK failed with code $RC" >&2; exit "$RC"; }
done
echo "All assigned benchmark pairs completed on $NODE"
