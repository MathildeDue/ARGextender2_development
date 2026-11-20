#!/usr/bin/env bash
# Individual ARG flank lengths of every sample and strategy (slurm/cami_flank_lengths.py), one TSV for the
# flank-length histogram. Reads the runs and runs/cami/simple_toy_human_gut/simple.tsv only; writes
# OUT (default runs/cami/flank_lengths_<job>/) only.
#   sbatch slurm/cami_flank_lengths.sbatch
#   OUT=runs/cami/flank_lengths_x sbatch slurm/cami_flank_lengths.sbatch
# Optional: BENCHES, STRATEGIES (comma-separated), SEEDS_FROM, REFERENCE override the script defaults.
# Trusted-contig arms (schedule T), validated against the trusted-contig plotting table:
#   OUT=runs/cami/flank_lengths_trusted_contigs \
#   BENCHES=bench_182133,bench_toy_extra,bench_sasm_trusted,cami_human_gut_trusted_contigs \
#   STRATEGIES=A-scaffold,A-scaffold-sasm-k25,T-contigs,T-whole-contigs,T-contigs-sasm-k25,T-whole-contigs-sasm-k25 \
#   REFERENCE=runs/cami/trusted_contigs_plot/simple_metrics.tsv sbatch slurm/cami_flank_lengths.sbatch
# Only Perl-fixed15 needs CPU (8 runs without arg_hits.tsv: about 5 CPU-minutes each).
#
#SBATCH --job-name=argx_cami_flank_lengths
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

OUT=${OUT:-$RUNS/cami/flank_lengths_$JOB_ID}
mkdir -p "$OUT"
job_header | tee "$OUT/job_header.txt"
"$DEV_ENV/bin/python" slurm/cami_flank_lengths.py --cami-root "$RUNS/cami" \
    --reference "${REFERENCE:-$RUNS/cami/simple_toy_human_gut/simple.tsv}" \
    ${BENCHES:+--benches "$BENCHES"} ${STRATEGIES:+--strategies "$STRATEGIES"} \
    ${SEEDS_FROM:+--seeds-from "$SEEDS_FROM"} \
    --threads "${SLURM_CPUS_PER_TASK:-1}" --out "$OUT"
echo "finished:  $(date --iso-8601=seconds)"
