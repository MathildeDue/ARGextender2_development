#!/usr/bin/env bash
# M2 analysis after slurm/m2_stopfix.sbatch (light; reads files only):
#  1. Iteration-by-iteration comparison of every corrected run with the
#     historical pilot run on the same inputs (slurm/m2_stopfix_compare.py);
#     exits non-zero if any pair fails its acceptance rule.
#  2. Scoring against the fixtures' truth (slurm/m2_score.py) of the
#     historical pilot runs (final scores only for completed runs; timed-out
#     runs are reported from their snapshots, labelled as intermediate) and of
#     the corrected runs.
#
# Arguments: CORRECTED_JOB [C1_JOB [C5_JOB]] (defaults: the pilot jobs 179902 and 179903).
# Results: runs/m2/stopfix_<CORRECTED_JOB>/{comparison,scores}/.
# Submit from the repository root (after approval), e.g. after the array:
#   sbatch --dependency=afterany:$fix slurm/m2_stopfix_analysis.sbatch $fix
#
#SBATCH --job-name=argx_m2_stopfix_analysis
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

FIX_JOB=${1:?usage: sbatch slurm/m2_stopfix_analysis.sbatch CORRECTED_JOB [C1_JOB [C5_JOB]]}
C1_JOB=${2:-179902}
C5_JOB=${3:-179903}
for job in "$FIX_JOB" "$C1_JOB" "$C5_JOB"; do
    [[ -d $RUNS/m2/$job ]] || { echo "error: $RUNS/m2/$job not found" >&2; exit 2; }
done
OUT=$RUNS/m2/stopfix_$FIX_JOB
mkdir -p "$OUT/comparison" "$OUT/scores"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
status=0

echo "== 1. corrected vs historical, iteration by iteration"
python slurm/m2_stopfix_compare.py --runs "$RUNS/m2" --corrected-job "$FIX_JOB" \
    --c1-job "$C1_JOB" --c5-job "$C5_JOB" --out "$OUT/comparison" || status=1

echo "== 2. scoring against the fixtures' truth"
sacct -X -n -P -o JobID,State,Elapsed -j "$C1_JOB,$C5_JOB,$FIX_JOB" > "$OUT/scores/slurm_states.txt"
python slurm/m2_score.py --fixtures "$RUNS/m2/fixtures" --annotation-db "$M2_DB" \
    --slurm-states "$OUT/scores/slurm_states.txt" \
    --clusters "$REPO/tests/fixtures/data/panres2_filtered_subset_m2_clusters.tsv" \
    --seed "$M2_SEED" --out "$OUT/scores" \
    "$RUNS/m2/$C1_JOB" "$RUNS/m2/$C5_JOB" "$RUNS/m2/$FIX_JOB" || status=1

echo "finished:  $(date --iso-8601=seconds); exit status $status; results in $OUT"
exit $status
