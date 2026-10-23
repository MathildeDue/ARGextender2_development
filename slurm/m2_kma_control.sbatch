#!/usr/bin/env bash
# M2 KMA-version control (plan §10.5 control 5): the same vendored Perl script
# and inputs as control 1 of slurm/m2_baseline.sbatch, but with KMA 1.6.18
# (argextender-dev; SPAdes 3.15.5 unchanged). Differences against control 1
# measure the effect of changing KMA alone, including the ambiguous and
# overlapping-hit scenarios F4 and F5. Instrumented, iter = 25, threads = 1.
#
# Array of 13 tasks, one per scenario (same order as control 1).
#
# Needs runs/m2/fixtures from slurm/m2_prepare_fixtures.sbatch. Synthetic data
# only. Submit from the repository root (after approval):
#   sbatch --dependency=afterok:$prep slurm/m2_kma_control.sbatch
# Initial resources (agreed 2026-10-23): 1 CPU, 4 GB, 1 h per task. M1 measured
# ~100 s and ~44 MB per iter = 25 run on fixture #1; lower the requests after
# measuring representative scenarios.
#
#SBATCH --job-name=argx_m2_kma_control
#SBATCH --partition=standard
#SBATCH --array=0-12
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
SCENARIO=${M2_SCENARIOS[$TASK]:?task $TASK out of range}
CONTROL=c5_kma_1.6.18

OUT=$RUNS/m2/$JOB_ID/$CONTROL/$SCENARIO
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
echo "scenario:  $SCENARIO; control: $CONTROL; db: $M2_DB" | tee -a "$OUT/job_header.txt"

S=$FIXTURES/$SCENARIO
argextender legacy run --script human_microbiome --env-prefix "$DEV_ENV" \
    --expect-kma 1.6.18 --expect-spades 3.15.5 \
    --iter "$LEGACY_ITER" --threads 1 --db "$M2_DB" \
    --reads-1 "$S/reads_1.fastq" --reads-2 "$S/reads_2.fastq" --singletons "$S/reads_singleton.fastq" \
    --out-prefix "$OUT/$SCENARIO" --instrumented

echo "finished:  $(date --iso-8601=seconds)"
