#!/usr/bin/env bash
# Per-round survival of the previous round's contigs (slurm/cami_trusted_survival.py; D57 risk check):
# schedule T against the A-scaffold control, one array task per sample. Reads the run directories;
# writes runs/cami/survival_<bench>/<sample>.tsv only (refuses to overwrite).
#   sbatch --array=0-4 slurm/cami_trusted_survival.sbatch bench_182133 sample_0 sample_2 sample_3 sample_4 sample_6
#
#SBATCH --job-name=argx_cami_survival
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%A_%a.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

USAGE="usage: sbatch --array=0-<n-1> slurm/cami_trusted_survival.sbatch BENCH SAMPLE..."
BENCH=${1:?$USAGE}
shift
SAMPLES=("$@")
TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
(( TASK < ${#SAMPLES[@]} )) || { echo "error: task $TASK out of range" >&2; exit 2; }
SAMPLE=${SAMPLES[$TASK]}
job_header
echo "sample: $SAMPLE; arms: ${ARMS:-T-scaffold,A-scaffold}"
"$DEV_ENV/bin/python" slurm/cami_trusted_survival.py --bench "$RUNS/cami/$BENCH" --sample "$SAMPLE" \
    ${ARMS:+--arms "$ARMS"} --out "$RUNS/cami/survival_$BENCH/$SAMPLE.tsv"
echo "finished:  $(date --iso-8601=seconds)"
