#!/usr/bin/env bash
# M-sg integration experiment: graph targets vs scaffold targets (plan §7.2,
# docs/planning/06_Msg_plan.md §7). Python `argextender run --profile msg`
# with next-round targets from the ARG neighbourhood (depth 1) of
#   tasks 0-5   strain_graph.gfa                   (--target-source strain-graph)
#   tasks 6-11  assembly_graph_with_scaffolds.gfa  (--target-source final-graph; control)
# on F1, F2, F3, F4, F5, F6 (task % 6). Everything else exactly as the M3
# scaffold-only control runs (KMA 1.6.18 and SPAdes 3.15.5 from argextender-dev,
# schedule A, legacy-corrected stop, max rounds 25, threads 1, 27-gene fixture
# database, the same reads); the control is not rerun: F1 job 180826, F2-F5 job
# 180829, F6 job 180838 (slurm/m3_parity.sbatch). Compared by
# slurm/msg_analysis.sbatch.
#
# Synthetic data only. Submit from the repository root (after approval):
#   mkdir -p runs/slurm && j=$(sbatch --parsable slurm/msg_targets.sbatch)
#   sbatch --dependency=afterany:$j slurm/msg_analysis.sbatch $j
#
#SBATCH --job-name=argx_msg_targets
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
[[ -f $FIXTURES/VERIFIED ]] || { echo "error: M2 fixtures missing" >&2; exit 2; }
SCENARIOS=(F1_single_context F2_is_flanked_plasmid F3_two_contexts F4_near_identical_alleles
           F5_ambiguous_overlapping_hits F6_homologs_and_paralogs)
TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
NAME=${SCENARIOS[$((TASK % 6))]}
case $((TASK / 6)) in
    0) SOURCE=strain-graph ;;
    1) SOURCE=final-graph ;;
    *) echo "error: task $TASK out of range" >&2; exit 2 ;;
esac
READS=$FIXTURES/$NAME
OUT=$RUNS/msg/$JOB_ID/$SOURCE/$NAME
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
echo "scenario:  $NAME; target source: $SOURCE" | tee -a "$OUT/job_header.txt"

argextender run --profile msg --target-source "$SOURCE" --graph-depth 1 --graph-min-length 0 \
    --schedule A --stop-rule legacy-corrected --max-rounds "$LEGACY_ITER" --threads 1 --targets "$M2_DB" \
    --reads-1 "$READS/reads_1.fastq" --reads-2 "$READS/reads_2.fastq" --singletons "$READS/reads_singleton.fastq" \
    --tool-prefix "$DEV_ENV" --expect-kma 1.6.18 --expect-spades 3.15.5 --out-prefix "$OUT/$NAME"
echo "finished:  $(date --iso-8601=seconds)"
