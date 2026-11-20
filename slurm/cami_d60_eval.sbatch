#!/usr/bin/env bash
# D60 window-threshold sensitivity test on the final outputs of the eight CAMI Toy Gut samples:
# slurm/cami_final_loci.py with --max-diff (differences allowed per 100 bp window; spec: 1), one row per sample,
# strategy, target locus and threshold, each threshold scored and assigned on its own from one minimap2 run.
# Reads the runs, the truths and PanRes metadata; writes only $RUNS/cami/${OUT_NAME}/ (refuses to overwrite).
#   sbatch slurm/cami_d60_eval.sbatch
#   MAX_DIFF=1,2 ARMS=A-scaffold,T-contigs OUT_NAME=d60_test sbatch slurm/cami_d60_eval.sbatch
#
#SBATCH --job-name=argx_cami_d60_thresholds
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

UP=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
OUT=$RUNS/cami/${OUT_NAME:-d60_thresholds_final_loci}
MAX_DIFF=${MAX_DIFF:-1,2,3,5}
ARMS=${ARMS:-A-scaffold,B3-graph-bandage,T-whole-contigs,T-contigs,A-scaffold-sasm-k25,B3-graph-bandage-sasm-k25,T-whole-contigs-sasm-k25,T-contigs-sasm-k25,B3-graph-bandage-trusted-sasm-k25}
BENCH_ARGS=()
for b in bench_182133 bench_toy_extra bench_sasm bench_sasm_rest bench_sasm_trusted cami_human_gut_trusted_contigs; do
    BENCH_ARGS+=(--bench "$RUNS/cami/$b")
done
SAMPLE_ARGS=()
for s in sample_0 sample_2 sample_3 sample_4 sample_6 sample_12 sample_15 sample_18; do SAMPLE_ARGS+=(--sample "$s"); done

[[ -e $OUT/final_loci.tsv ]] && { echo "error: $OUT already holds an evaluation" >&2; exit 2; }
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
{
    git diff HEAD
    git ls-files --others --exclude-standard -- slurm src tests | while read -r f; do git diff --no-index /dev/null "$f" || true; done
} > "$OUT/code_at_submission.patch"

"$DEV_ENV/bin/python" slurm/cami_final_loci.py "${BENCH_ARGS[@]}" --arms "$ARMS" "${SAMPLE_ARGS[@]}" \
    --truth-root "$RUNS/cami/truth" --panres-meta "$UP/prerequisites/manual_panres/v2.1.0/PanGenes.tsv" \
    --minimap2 "$ENV_ROOT/argextender-eval/bin/minimap2" --threads "$SLURM_CPUS_PER_TASK" --max-diff "$MAX_DIFF" \
    --out "$OUT"
echo "finished:  $(date --iso-8601=seconds)"
