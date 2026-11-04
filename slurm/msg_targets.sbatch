#!/usr/bin/env bash
# HISTORICAL: uses graph options retired with D56 (--graph-policy, --graph-anchor-rule, --graph-depth);
# it documents earlier jobs and runs only with commit 920a47c or earlier.
# M-sg integration experiment: graph targets vs scaffold targets (plan §7.2, D48,
# docs/planning/06_Msg_plan.md). Python `argextender run --profile msg` with
# next-round targets from
#   tasks 0-5   strain_graph.gfa, whole ARG-connected components  (--graph-policy component; the default, D48)
#   tasks 6-11  strain_graph.gfa, ARG segments + one-link neighbours (--graph-policy one-link; control)
#   tasks 12-17 assembly_graph_with_scaffolds.gfa, whole components  (final-graph control)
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
# Focused anchor-fix validation (06_Msg_plan §11): F2, F3, F4, F6 x component, one-link:
#   j=$(sbatch --parsable --array=1-3,5,7-9,11 slurm/msg_targets.sbatch)
#
#SBATCH --job-name=argx_msg_targets
#SBATCH --partition=standard
#SBATCH --array=0-17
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
    0) SOURCE=strain-graph; POLICY=component ;;
    1) SOURCE=strain-graph; POLICY=one-link ;;
    2) SOURCE=final-graph; POLICY=component ;;
    *) echo "error: task $TASK out of range" >&2; exit 2 ;;
esac
ARM=$SOURCE-$POLICY
READS=$FIXTURES/$NAME
OUT=$RUNS/msg/$JOB_ID/$ARM/$NAME
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
echo "scenario:  $NAME; target source: $SOURCE; graph policy: $POLICY" | tee -a "$OUT/job_header.txt"

# the M-sg experiments (181041 and later) used the D49 rule; it is named explicitly since the default became
# legacy-match (D50). Job 181007 predates D49 (local >= 90% window rule, no longer available).
argextender run --profile msg --target-source "$SOURCE" --graph-policy "$POLICY" --graph-anchor-rule seed-consistent \
    --schedule A --stop-rule legacy-corrected --max-rounds "$LEGACY_ITER" --threads 1 --targets "$M2_DB" \
    --reads-1 "$READS/reads_1.fastq" --reads-2 "$READS/reads_2.fastq" --singletons "$READS/reads_singleton.fastq" \
    --tool-prefix "$DEV_ENV" --expect-kma 1.6.18 --expect-spades 3.15.5 --out-prefix "$OUT/$NAME"
echo "finished:  $(date --iso-8601=seconds)"
