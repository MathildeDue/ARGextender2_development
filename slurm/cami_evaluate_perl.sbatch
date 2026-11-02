#!/usr/bin/env bash
# Score the Perl baseline arm's final contigs on one CAMI sample (slurm/cami_evaluate_perl.py) against the
# same targets as the benchmark's Python arms (seeds from that benchmark's A-scaffold run). Reads the run,
# the truth and PanRes metadata; writes runs/cami/evaluation_<bench>_sample_<n>_perl/ only (never
# overwrites an evaluation). Timing does not matter here, so any node class will do.
#   sbatch --dependency=afterok:<perl array task> slurm/cami_evaluate_perl.sbatch BENCH N [ARM]
#
#SBATCH --job-name=argx_cami_evaluate_perl
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

BENCH=${1:?usage: sbatch slurm/cami_evaluate_perl.sbatch BENCH SAMPLE_NUMBER [ARM]}
N=${2:?sample number}
ARM=${3:-Perl-fixed15}
UP=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
OUT=$RUNS/cami/evaluation_${BENCH}_sample_${N}_perl
[[ -e $OUT/summary.tsv ]] && { echo "error: $OUT already holds an evaluation" >&2; exit 2; }
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
python slurm/cami_evaluate_perl.py --run "$RUNS/cami/$BENCH/$ARM/sample_$N" \
    --seeds-from "$RUNS/cami/$BENCH/A-scaffold/sample_$N" --truth "$RUNS/cami/truth/sample_$N" \
    --panres-meta "$UP/prerequisites/manual_panres/v2.1.0/PanGenes.tsv" \
    --minimap2 "$ENV_ROOT/argextender-eval/bin/minimap2" --threads "$SLURM_CPUS_PER_TASK" --arm "$ARM" --out "$OUT"
echo "finished:  $(date --iso-8601=seconds)"
