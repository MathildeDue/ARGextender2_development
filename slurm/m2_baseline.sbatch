#!/usr/bin/env bash
# M2 baseline characterisation (plan §12 M2, §10.5 controls 1 and 2): the
# vendored human-microbiome targetAsm.pl with the baseline pins (KMA 1.4.9,
# SPAdes 3.15.5) on every fixture scenario, instrumented (rounds.tsv gives the
# stopping round and pool sizes for the R and safety-limit proposals),
# iter = 25, threads = 1.
#
# Array of 26 tasks = 13 scenarios x 2 controls:
#   tasks  0-12  c1_whole_db   recruitment/selection/annotation database = the 27-gene fixture
#                database (panres2_filtered_subset_m2.fasta), NOT full PanRes
#   tasks 13-25  c2_seed_only  database = the seed ARG only (runs/m2/fixtures/seeds_pan_27.fasta):
#                an oracle seed approximation, since the fixtures have no upstream ARG detection
#                stage (plan §10.5). It changes recruitment, selection and annotation together.
#                Other ARGs in F4/F5 are not starting seeds; they remain available for
#                annotation and evaluation.
#
# Needs runs/m2/fixtures from slurm/m2_prepare_fixtures.sbatch. Synthetic data
# only. Submit from the repository root (after approval):
#   prep=$(sbatch --parsable slurm/m2_prepare_fixtures.sbatch)
#   sbatch --dependency=afterok:$prep slurm/m2_baseline.sbatch
# Initial resources (agreed 2026-10-23): 1 CPU, 4 GB, 1 h per task. M1 measured
# ~100 s and ~44 MB per iter = 25 run on fixture #1; lower the requests after
# measuring representative scenarios.
#
#SBATCH --job-name=argx_m2_baseline
#SBATCH --partition=standard
#SBATCH --array=0-25
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%A_%a.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

FIXTURES=$RUNS/m2/fixtures
[[ -f $FIXTURES/VERIFIED ]] || { echo "error: run slurm/m2_prepare_fixtures.sbatch first" >&2; exit 2; }

TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
N=${#M2_SCENARIOS[@]}
SCENARIO=${M2_SCENARIOS[$((TASK % N))]}
case $((TASK / N)) in
    0) CONTROL=c1_whole_db;  DB=$M2_DB ;;
    1) CONTROL=c2_seed_only; DB=$FIXTURES/seeds_$M2_SEED.fasta ;;
    *) echo "error: task $TASK out of range" >&2; exit 2 ;;
esac

OUT=$RUNS/m2/$JOB_ID/$CONTROL/$SCENARIO
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
echo "scenario:  $SCENARIO; control: $CONTROL; db: $DB" | tee -a "$OUT/job_header.txt"

S=$FIXTURES/$SCENARIO
argextender legacy run --script human_microbiome --env-prefix "$BASELINE_ENV" \
    --expect-kma 1.4.9 --expect-spades 3.15.5 \
    --iter "$LEGACY_ITER" --threads 1 --db "$DB" \
    --reads-1 "$S/reads_1.fastq" --reads-2 "$S/reads_2.fastq" --singletons "$S/reads_singleton.fastq" \
    --out-prefix "$OUT/$SCENARIO" --instrumented

echo "finished:  $(date --iso-8601=seconds)"
