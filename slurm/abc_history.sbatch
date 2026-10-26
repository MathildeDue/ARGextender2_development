#!/usr/bin/env bash
# Analysis only, no new runs (plan 08 §5 step 7): did rounds 16-26 of the existing 26-round
# schedule-A runs (M3 controls; M-sg 181007/181041) improve correct ARG-flank recovery over
# round 15? Reads files only (slurm/abc_history.py).
# Results: runs/abc/history_<this job>/{beyond_15,rounds,assemblies,frontier}.tsv.
#   sbatch slurm/abc_history.sbatch
#
#SBATCH --job-name=argx_abc_history
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

OUT=$RUNS/abc/history_$JOB_ID
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
python slurm/abc_history.py --runs "$RUNS" --fixtures "$RUNS/m2/fixtures" \
    --clusters "$REPO/tests/fixtures/data/panres2_filtered_subset_m2_clusters.tsv" --at 15 --out "$OUT"
echo "finished:  $(date --iso-8601=seconds)"
