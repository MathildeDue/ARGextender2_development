#!/usr/bin/env bash
# Evaluate the CAMI A/B/C pilot (slurm/cami_evaluate.py) against the frozen truth. Reads the runs, the
# truth and the upstream reads (read only); writes runs/cami/evaluation_<pilot job>/ only.
#   sbatch --dependency=afterany:$PILOT slurm/cami_evaluate.sbatch $PILOT 4
#
#SBATCH --job-name=argx_cami_evaluate
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

PILOT=${1:?usage: sbatch slurm/cami_evaluate.sbatch PILOT_JOB_ID SAMPLE_NUMBER [ARMS]}
N=${2:?sample number}
ARMS=${3:-A-graph,A-scaffold,B3-graph,C}
UP=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
OUT=$RUNS/cami/evaluation_$PILOT
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
python slurm/cami_evaluate.py --runs "$RUNS/cami/$PILOT" --sample "sample_$N" --truth "$RUNS/cami/truth/sample_$N" \
    --mapstat "$UP/results/kma_panres/paired_end/sample_$N/sample_$N.mapstat.filtered" \
    --minimap2 "$ENV_ROOT/argextender-eval/bin/minimap2" --threads "$SLURM_CPUS_PER_TASK" --arms "$ARMS" --out "$OUT"
echo "finished:  $(date --iso-8601=seconds)"
