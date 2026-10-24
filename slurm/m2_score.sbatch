#!/usr/bin/env bash
# M2 scoring (evaluation spec v3): score the final selected scaffolds of the
# M2 legacy runs against each fixture's ground truth, with an independent
# post-assembly annotation against the same complete 27-gene fixture database
# for every control (the four legacy output files are only read).
#
# Arguments: an output label, then one or more M2 job IDs (directories under
# runs/m2/). Results: runs/m2/scores/<label>/ (see slurm/m2_score.py).
# Set ARGX_SCORE_FINISHED_ONLY=1 to score only runs that wrote a run manifest.
# Synthetic data only. Submit from the repository root (after approval):
#   mkdir -p runs/slurm && sbatch slurm/m2_score.sbatch pilot 179902 179903
#
#SBATCH --job-name=argx_m2_score
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

LABEL=${1:?usage: sbatch slurm/m2_score.sbatch LABEL JOB_ID [JOB_ID ...]}
shift
(($#)) || { echo "error: give at least one M2 job ID" >&2; exit 2; }
OUT=$RUNS/m2/scores/$LABEL
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"

dirs=()
for job in "$@"; do
    [[ -d $RUNS/m2/$job ]] || { echo "error: $RUNS/m2/$job not found" >&2; exit 2; }
    dirs+=("$RUNS/m2/$job")
done

# Slurm states of the scored jobs, so timed-out runs are labelled as such
sacct -X -n -P -o JobID,State,Elapsed -j "$(IFS=,; echo "$*")" > "$OUT/slurm_states.txt"

python slurm/m2_score.py --fixtures "$RUNS/m2/fixtures" --annotation-db "$M2_DB" \
    --slurm-states "$OUT/slurm_states.txt" \
    --clusters "$REPO/tests/fixtures/data/panres2_filtered_subset_m2_clusters.tsv" \
    --seed "$M2_SEED" --out "$OUT" ${ARGX_SCORE_FINISHED_ONLY:+--finished-only} "${dirs[@]}"
echo "finished:  $(date --iso-8601=seconds)"
