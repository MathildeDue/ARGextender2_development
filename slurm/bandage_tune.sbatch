#!/usr/bin/env bash
# Tuning Bandage's BLAST hit filters for bandage-reduce graph anchors (slurm/bandage_tune.py) on the strain
# graphs of the A-graph runs of one CAMI benchmark, all five samples; reads the runs, the truths and PanRes
# metadata; writes runs/cami/bandage_tune_<run job>/ only.
#   sbatch slurm/bandage_tune.sbatch bench_182133
#
#SBATCH --job-name=argx_bandage_tune
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

RUNJOB=${1:?usage: sbatch slurm/bandage_tune.sbatch RUN_JOB [SAMPLES]}
SAMPLES=${2:-0,2,3,4,6}
UP=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
OUT=$RUNS/cami/bandage_tune_${RUNJOB}
use_job_tmp "$RUNS/cami/tmp_$JOB_ID"
job_header
echo "bandage:   $(QT_QPA_PLATFORM=offscreen "$ENV_ROOT/argextender-bandage/bin/Bandage" --version 2>/dev/null | tail -1); $("$ENV_ROOT/argextender-bandage/bin/blastn" -version | head -1)"
"$DEV_ENV/bin/python" slurm/bandage_tune.py \
    --runs "$RUNS/cami/$RUNJOB" --truth-root "$RUNS/cami/truth" --samples "$SAMPLES" \
    --panres-meta "$UP/prerequisites/manual_panres/v2.1.0/PanGenes.tsv" \
    --bandage-prefix "$ENV_ROOT/argextender-bandage" --minimap2 "$ENV_ROOT/argextender-eval/bin/minimap2" \
    --threads "$SLURM_CPUS_PER_TASK" --out "$OUT"
rm -rf "$RUNS/cami/tmp_$JOB_ID"
echo "finished:  $(date --iso-8601=seconds)"
