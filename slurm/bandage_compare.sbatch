#!/usr/bin/env bash
# Graph anchors: KMA legacy-match vs Bandage (reduce, querypaths) on the strain graphs of one CAMI
# A-graph run (slurm/bandage_compare.py); reads the run, the truth and PanRes metadata; writes
# runs/cami/bandage_compare_<job>_<sample>/ only.
#   sbatch slurm/bandage_compare.sbatch bench_182133 4
#
#SBATCH --job-name=argx_bandage_compare
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

RUNJOB=${1:?usage: sbatch slurm/bandage_compare.sbatch RUN_JOB SAMPLE_NUMBER}
N=${2:?sample number}
UP=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
OUT=$RUNS/cami/bandage_compare_${RUNJOB}_sample_$N
export XDG_RUNTIME_DIR=$RUNS/cami/tmp_$JOB_ID; mkdir -p "$XDG_RUNTIME_DIR"
use_job_tmp "$XDG_RUNTIME_DIR"
job_header
echo "bandage:   $(QT_QPA_PLATFORM=offscreen "$ENV_ROOT/argextender-bandage/bin/Bandage" --version 2>/dev/null | tail -1); $("$ENV_ROOT/argextender-bandage/bin/blastn" -version | head -1)"
# Bandage finds blastn/makeblastdb on PATH; python stays argextender-dev's (the bandage env has its own)
PATH=$ENV_ROOT/argextender-bandage/bin:$PATH "$DEV_ENV/bin/python" slurm/bandage_compare.py \
    --run "$RUNS/cami/$RUNJOB/A-graph/sample_$N/sample_$N" --truth "$RUNS/cami/truth/sample_$N" \
    --panres-meta "$UP/prerequisites/manual_panres/v2.1.0/PanGenes.tsv" \
    --bandage "$ENV_ROOT/argextender-bandage/bin/Bandage" --minimap2 "$ENV_ROOT/argextender-eval/bin/minimap2" \
    --threads "$SLURM_CPUS_PER_TASK" --out "$OUT"
rm -rf "$XDG_RUNTIME_DIR"
echo "finished:  $(date --iso-8601=seconds)"
