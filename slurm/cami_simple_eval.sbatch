#!/usr/bin/env bash
# Simple strategy comparison (slurm/cami_simple_eval.py) on the final outputs of one CAMI benchmark: per
# sample and strategy the output contigs, N50, total flank, correct flank, % correct, run time and peak
# memory. Reads the runs, the truths and PanRes metadata; writes runs/cami/simple_<bench>/ only.
#   sbatch slurm/cami_simple_eval.sbatch bench_182133 sample_0 sample_2 sample_3 sample_4 sample_6
#   ARMS=A-scaffold,A-graph-bandage,B3-graph-bandage,C,Perl-fixed15 sbatch slurm/cami_simple_eval.sbatch ...
#   SEEDS_FROM=C-sasm-k25 sbatch slurm/cami_simple_eval.sbatch bench_sasm ...   (a benchmark without A-scaffold)
#
#SBATCH --job-name=argx_cami_simple_eval
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

BENCH=${1:?usage: sbatch slurm/cami_simple_eval.sbatch BENCH SAMPLE...}
shift
(( $# )) || { echo "error: give at least one sample" >&2; exit 2; }
UP=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
OUT=$RUNS/cami/simple_$BENCH
SAMPLE_ARGS=()
for s in "$@"; do SAMPLE_ARGS+=(--sample "$s"); done
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
"$DEV_ENV/bin/python" slurm/cami_simple_eval.py --bench "$RUNS/cami/$BENCH" "${SAMPLE_ARGS[@]}" \
    ${ARMS:+--arms "$ARMS"} ${SEEDS_FROM:+--seeds-from "$SEEDS_FROM"} --truth-root "$RUNS/cami/truth" \
    --panres-meta "$UP/prerequisites/manual_panres/v2.1.0/PanGenes.tsv" \
    --minimap2 "$ENV_ROOT/argextender-eval/bin/minimap2" --threads "$SLURM_CPUS_PER_TASK" --out "$OUT"
echo "finished:  $(date --iso-8601=seconds)"
