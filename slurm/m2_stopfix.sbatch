#!/usr/bin/env bash
# M2 validation of the stopping-corrected Perl comparator
# (legacy/corrected/targetAsm_stopfix.pl, one-line fix of the confirmed
# iteration-limit infinite loop) on F2-F5. Everything else as in the M2 pilot:
# SPAdes 3.15.5, iter = 25, threads = 1, instrumented, the same fixtures and
# databases. The unmodified vendored script's results are reused from the
# pilot (jobs 179902, 179903), not rerun.
#
# Array of 12 tasks = 4 scenarios (F2, F3, F4, F5) x 3 arms:
#   tasks 0-3   s1_stopfix_kma1.4.9_whole_db   corrected, KMA 1.4.9, 27-gene fixture DB  (pairs with pilot c1_whole_db)
#   tasks 4-7   s5_stopfix_kma1.6.18_whole_db  corrected, KMA 1.6.18, 27-gene fixture DB (pairs with pilot c5_kma_1.6.18)
#   tasks 8-11  s2_stopfix_kma1.4.9_seed_only  corrected, KMA 1.4.9, pan_27-only DB      (pairs with pilot c2_seed_only)
#
# Compare with the pilot afterwards: slurm/m2_stopfix_analysis.sbatch.
# Synthetic data only. Submit from the repository root (after approval):
#   mkdir -p runs/slurm && sbatch slurm/m2_stopfix.sbatch            # all 12 tasks
#   sbatch --array=0-7 slurm/m2_stopfix.sbatch                       # without the seed-only arm
#
#SBATCH --job-name=argx_m2_stopfix
#SBATCH --partition=standard
#SBATCH --array=0-11
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%A_%a.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

FIXTURES=$RUNS/m2/fixtures
[[ -f $FIXTURES/VERIFIED ]] || { echo "error: run slurm/m2_prepare_fixtures.sbatch first" >&2; exit 2; }

SCENARIOS=(F2_is_flanked_plasmid F3_two_contexts F4_near_identical_alleles F5_ambiguous_overlapping_hits)
TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
SCENARIO=${SCENARIOS[$((TASK % 4))]}
case $((TASK / 4)) in
    0) ARM=s1_stopfix_kma1.4.9_whole_db;  ENV_PREFIX=$BASELINE_ENV; KMA=1.4.9;  DB=$M2_DB ;;
    1) ARM=s5_stopfix_kma1.6.18_whole_db; ENV_PREFIX=$DEV_ENV;      KMA=1.6.18; DB=$M2_DB ;;
    2) ARM=s2_stopfix_kma1.4.9_seed_only; ENV_PREFIX=$BASELINE_ENV; KMA=1.4.9;  DB=$FIXTURES/seeds_$M2_SEED.fasta ;;
    *) echo "error: task $TASK out of range" >&2; exit 2 ;;
esac

OUT=$RUNS/m2/$JOB_ID/$ARM/$SCENARIO
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
echo "scenario:  $SCENARIO; arm: $ARM; script: human_microbiome_stopfix; db: $DB" | tee -a "$OUT/job_header.txt"

S=$FIXTURES/$SCENARIO
argextender legacy run --script human_microbiome_stopfix --env-prefix "$ENV_PREFIX" \
    --expect-kma "$KMA" --expect-spades 3.15.5 \
    --iter "$LEGACY_ITER" --threads 1 --db "$DB" \
    --reads-1 "$S/reads_1.fastq" --reads-2 "$S/reads_2.fastq" --singletons "$S/reads_singleton.fastq" \
    --out-prefix "$OUT/$SCENARIO" --instrumented

echo "finished:  $(date --iso-8601=seconds)"
