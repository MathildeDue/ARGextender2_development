#!/usr/bin/env bash
# KMA recruitment with and without read alignment (-sasm) and with k = 25 / 31 (slurm/kma_sasm_test.py) on
# saved rounds of CAMI sample_4 runs (read only): A-graph-bandage rounds 1 and 14, B3-graph-bandage rounds
# 4 and 13 (cycle targets + pool read templates), and the 104-seed strategy C pilot (job 182030) rounds
# 3, 5 and 6 (growing read-template databases). Writes runs/cami/kma_sasm_test_<job>/ only.
#   sbatch slurm/kma_sasm_test.sbatch
#
#SBATCH --job-name=argx_kma_sasm_test
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

UP=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
B=$RUNS/cami/bench_182133
A=$B/A-graph-bandage/sample_4/sample_4.argx_work
B3=$B/B3-graph-bandage/sample_4/sample_4.argx_work
C=$RUNS/cami/182030/C/sample_4/sample_4.argx_work
OUT=$RUNS/cami/kma_sasm_test_$JOB_ID
use_job_tmp "$RUNS/cami/tmp_$JOB_ID"
job_header
"$DEV_ENV/bin/python" slurm/kma_sasm_test.py \
    --case "$A:1" --case "$A:14" --case "$B3:4" --case "$B3:13" --case "$C:3" --case "$C:5" --case "$C:6" \
    --k 25,31 --kma "$DEV_ENV/bin/kma" --minimap2 "$ENV_ROOT/argextender-eval/bin/minimap2" \
    --truth-root "$RUNS/cami/truth" --panres-meta "$UP/prerequisites/manual_panres/v2.1.0/PanGenes.tsv" \
    --threads "$SLURM_CPUS_PER_TASK" --out "$OUT"
rm -rf "$RUNS/cami/tmp_$JOB_ID"
echo "finished:  $(date --iso-8601=seconds)"
