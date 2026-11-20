#!/usr/bin/env bash
# Raw flank lengths of every ARG in the final assemblies, matched to the CAMI reference loci for paired
# comparisons across strategies (slurm/cami_paired_flanks.py). Reads the runs, the truths, PanRes metadata
# and earlier flank_lengths.tsv tables (validation); writes only OUT (refuses to overwrite).
#   sbatch slurm/cami_paired_flanks.sbatch
#   STRATEGIES=A-scaffold,T-whole-contigs SEEDS_FROM=A-scaffold OUT=runs/cami/paired_flanks_x sbatch slurm/cami_paired_flanks.sbatch
# Default: the three mapping-only strategies A-scaffold-sasm-k25, T-whole-contigs-sasm-k25 and
# B3-graph-bandage-sasm-k25 on the eight CAMI Toy Gut samples.
#
#SBATCH --job-name=argx_cami_paired_flanks
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

UP=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
OUT=${OUT:-$RUNS/cami/paired_flanks_sasm}
BENCHES=${BENCHES:-bench_sasm,bench_sasm_rest,bench_sasm_trusted,cami_human_gut_trusted_contigs}
STRATEGIES=${STRATEGIES:-A-scaffold-sasm-k25,T-whole-contigs-sasm-k25,B3-graph-bandage-sasm-k25}
SEEDS_FROM=${SEEDS_FROM:-A-scaffold-sasm-k25}
REF_ARGS=()
for f in ${REFERENCE_FLANKS:-$RUNS/cami/flank_lengths_trusted_contigs/flank_lengths.tsv $RUNS/cami/flank_lengths/flank_lengths.tsv}; do
    REF_ARGS+=(--reference-flanks "$f")
done

[[ -e $OUT/paired_flanks.tsv ]] && { echo "error: $OUT already holds a result" >&2; exit 2; }
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
{
    git diff HEAD
    git ls-files --others --exclude-standard -- slurm src tests | while read -r f; do git diff --no-index /dev/null "$f" || true; done
} > "$OUT/code_at_submission.patch"

"$DEV_ENV/bin/python" slurm/cami_paired_flanks.py --cami-root "$RUNS/cami" --benches "$BENCHES" \
    --strategies "$STRATEGIES" --seeds-from "$SEEDS_FROM" --truth-root "$RUNS/cami/truth" \
    --panres-meta "$UP/prerequisites/manual_panres/v2.1.0/PanGenes.tsv" \
    --minimap2 "$ENV_ROOT/argextender-eval/bin/minimap2" "${REF_ARGS[@]}" \
    --threads "$SLURM_CPUS_PER_TASK" --out "$OUT"
rm -rf "$OUT/tmp"
echo "finished:  $(date --iso-8601=seconds)"
