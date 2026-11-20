#!/usr/bin/env bash
# Continuous correct flank length (<= MAX_DIFF differences per 100 bp, D61) of every paired_primary.tsv row,
# upstream and downstream separately (slurm/cami_correct_flanks.py). Reads the paired-flank result, the runs
# and the truths; writes only OUT (refuses to overwrite).
#   SAMPLES=sample_0 OUT=runs/cami/correct_flanks_sample_0 sbatch slurm/cami_correct_flanks.sbatch   # one sample
#   sbatch slurm/cami_correct_flanks.sbatch                                                          # all samples
# Default: the four strategies of runs/cami/paired_flanks_sasm4 on the eight CAMI Toy Gut samples.
#
#SBATCH --job-name=argx_cami_correct_flanks
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

PAIRED=${PAIRED:-$RUNS/cami/paired_flanks_sasm4}
OUT=${OUT:-$RUNS/cami/correct_flanks_sasm4}
MAX_DIFF=${MAX_DIFF:-5}
SAMPLE_ARGS=()
for s in ${SAMPLES:-}; do
    SAMPLE_ARGS+=(--sample "$s")
done

[[ -e $OUT/correct_flanks.tsv ]] && { echo "error: $OUT already holds a result" >&2; exit 2; }
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
{
    git diff HEAD
    git ls-files --others --exclude-standard -- slurm src tests | while read -r f; do git diff --no-index /dev/null "$f" || true; done
} > "$OUT/code_at_submission.patch"

"$DEV_ENV/bin/python" slurm/cami_correct_flanks.py --paired "$PAIRED" --cami-root "$RUNS/cami" \
    --truth-root "$RUNS/cami/truth" --minimap2 "$ENV_ROOT/argextender-eval/bin/minimap2" \
    --max-diff "$MAX_DIFF" "${SAMPLE_ARGS[@]}" --threads "$SLURM_CPUS_PER_TASK" --out "$OUT"
rm -rf "$OUT/tmp"
echo "finished:  $(date --iso-8601=seconds)"
