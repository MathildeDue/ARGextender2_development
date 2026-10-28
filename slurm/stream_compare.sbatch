#!/usr/bin/env bash
# Compare a streamed run with an in-memory run of identical inputs (slurm/stream_compare.py); reads only.
# Both runs from slurm/cami_pilot.sbatch (runs/cami/<job>/<arm>/<sample>/).
#   sbatch --dependency=afterany:$m:$s slurm/stream_compare.sbatch MEMORY_JOB STREAM_JOB [SAMPLE] [ARMS]
#
#SBATCH --job-name=argx_stream_compare
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

MEM=${1:?usage: sbatch slurm/stream_compare.sbatch MEMORY_JOB STREAM_JOB [SAMPLE] [ARMS]}
STREAM=${2:?stream job}
SAMPLE=${3:-sample_4}
ARMS=${4:-A-scaffold}
OUT=$RUNS/cami/stream_compare_${MEM}_${STREAM}
mkdir -p "$OUT"
job_header | tee "$OUT/job_header.txt"
python slurm/stream_compare.py --memory "$RUNS/cami/$MEM" --stream "$RUNS/cami/$STREAM" --sample "$SAMPLE" \
    --arms "$ARMS" --final-arms "$ARMS" --out "$OUT"
echo "finished:  $(date --iso-8601=seconds)"
