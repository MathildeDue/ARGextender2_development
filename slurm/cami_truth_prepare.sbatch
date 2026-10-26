#!/usr/bin/env bash
# CAMI ground-truth working directory for one sample (docs/planning/10_CAMI_GSA_assessment.md §6;
# approved 2026-10-26). Reads the CAMI raw archives read-only and writes only to
# runs/cami/truth/sample_<n>/ (refuses to overwrite). Microbial genomes only (no hASV).
#   sbatch slurm/cami_truth_prepare.sbatch 4
#
#SBATCH --job-name=argx_cami_truth_prepare
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

N=${1:?usage: sbatch slurm/cami_truth_prepare.sbatch SAMPLE_NUMBER}
CAMI=/hpc/projects/2026/unseenbio/CAMI_benchmark/toy_human_gut/raw
OUT=$RUNS/cami/truth/sample_$N
mkdir -p "$RUNS/cami/truth" "$RUNS/cami/tmp_$JOB_ID"
use_job_tmp "$RUNS/cami/tmp_$JOB_ID"
job_header
python slurm/cami_truth_prepare.py --cami "$CAMI" --sample "$N" --out "$OUT"
job_header > "$OUT/job_header.txt"
rmdir "$RUNS/cami/tmp_$JOB_ID/tmp" "$RUNS/cami/tmp_$JOB_ID" 2>/dev/null || true
echo "finished:  $(date --iso-8601=seconds)"
