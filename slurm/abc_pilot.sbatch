#!/usr/bin/env bash
# HISTORICAL: uses graph options retired with D56 (--graph-policy, --graph-anchor-rule, --graph-depth);
# it documents earlier jobs and runs only with commit 920a47c or earlier.
# A/B/C pilot (plan 08, docs/planning/08_ABC_plan.md): 15 recruitment rounds in total
# (rounds 1-15, fixed-rounds) for every arm; KMA 1.6.18 and SPAdes 3.15.5 from
# argextender-dev; the same reads, 27-gene fixture database (seeds) and flags.
#   arm 0  A-graph     assemble after every round; whole ARG-connected strain-graph components (D48), anchors by
#                      the original KMA selection + matchAsm (D50; job 181171 ran before D50 with the D49 rule)
#   arm 1  A-scaffold  assemble after every round; legacy scaffold targets (control)
#   arm 2  B3-graph    assemble after rounds 3, 6, 9, 12, 15; templates = cycle targets + active pool
#   arm 3  C           assemble only after round 15; templates = seeds + active pool
# Task = scenario index x 4 + arm; scenarios F1..F6 (indices 0..5).
#
# Synthetic data only. Submit from the repository root (after approval):
#   smoke test, F1 and F2 x 4 arms:  j=$(sbatch --parsable --array=0-7 slurm/abc_pilot.sbatch)
#   full pilot, F1-F6 x 4 arms:      j=$(sbatch --parsable --array=0-23 slurm/abc_pilot.sbatch)
#   then: sbatch --dependency=afterany:$j slurm/abc_analysis.sbatch $j [--scenarios ...]
#
#SBATCH --job-name=argx_abc_pilot
#SBATCH --partition=standard
#SBATCH --array=0-7
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%A_%a.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

TOTAL_ROUNDS=15
FIXTURES=$RUNS/m2/fixtures
[[ -f $FIXTURES/VERIFIED ]] || { echo "error: M2 fixtures missing" >&2; exit 2; }
SCENARIOS=(F1_single_context F2_is_flanked_plasmid F3_two_contexts F4_near_identical_alleles
           F5_ambiguous_overlapping_hits F6_homologs_and_paralogs)
TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
(( TASK < 24 )) || { echo "error: task $TASK out of range" >&2; exit 2; }
NAME=${SCENARIOS[$((TASK / 4))]}
# graph arms: whole ARG-connected components; anchors by the original KMA selection + matchAsm (D50)
GRAPH=(--profile msg --target-source strain-graph --graph-policy component --graph-anchor-rule legacy-match)
case $((TASK % 4)) in
    0) ARM=A-graph;    ARM_ARGS=("${GRAPH[@]}" --schedule A) ;;
    1) ARM=A-scaffold; ARM_ARGS=(--profile compat --schedule A) ;;
    2) ARM=B3-graph;   ARM_ARGS=("${GRAPH[@]}" --schedule B --assemble-every 3) ;;
    3) ARM=C;          ARM_ARGS=(--profile compat --schedule C) ;;
esac
READS=$FIXTURES/$NAME
OUT=$RUNS/abc/$JOB_ID/$ARM/$NAME
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
echo "scenario:  $NAME; arm: $ARM (${ARM_ARGS[*]}); recruitment rounds: $TOTAL_ROUNDS" | tee -a "$OUT/job_header.txt"

argextender run "${ARM_ARGS[@]}" --stop-rule fixed-rounds --total-rounds "$TOTAL_ROUNDS" --threads 1 \
    --targets "$M2_DB" \
    --reads-1 "$READS/reads_1.fastq" --reads-2 "$READS/reads_2.fastq" --singletons "$READS/reads_singleton.fastq" \
    --tool-prefix "$DEV_ENV" --expect-kma 1.6.18 --expect-spades 3.15.5 --out-prefix "$OUT/$NAME"
echo "finished:  $(date --iso-8601=seconds)"
