#!/usr/bin/env bash
# Compare the streamed validation runs with the in-memory pilot (slurm/stream_compare.py); reads only.
#   sbatch --dependency=afterany:$j slurm/stream_compare.sbatch STREAM_JOB PILOT_JOB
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

STREAM=${1:?usage: sbatch slurm/stream_compare.sbatch STREAM_JOB PILOT_JOB}
PILOT=${2:?pilot job}
OUT=$RUNS/cami/stream_compare_$STREAM
mkdir -p "$OUT"
job_header | tee "$OUT/job_header.txt"
python slurm/stream_compare.py --stream "$RUNS/cami/stream_$STREAM" --memory "$RUNS/cami/$PILOT" --sample sample_4 --out "$OUT"
echo "finished:  $(date --iso-8601=seconds)"
