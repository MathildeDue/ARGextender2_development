#!/usr/bin/env bash
# M-sg analysis after slurm/msg_targets.sbatch (reads files only): scaffold
# control (M3 runs) vs strain-graph vs final-graph targets on F1-F6
# (slurm/msg_compare.py). Argument: the msg_targets array job ID.
# Results: runs/msg/analysis_<job>/{summary,rounds}.tsv.
#   sbatch --dependency=afterany:$j slurm/msg_analysis.sbatch $j
#
#SBATCH --job-name=argx_msg_analysis
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

JOB=${1:?usage: sbatch slurm/msg_analysis.sbatch MSG_TARGETS_JOB_ID}
OUT=$RUNS/msg/analysis_$JOB
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
python slurm/msg_compare.py --runs "$RUNS" --msg-job "$JOB" --fixtures "$RUNS/m2/fixtures" \
    --clusters "$REPO/tests/fixtures/data/panres2_filtered_subset_m2_clusters.tsv" --out "$OUT"
echo "finished:  $(date --iso-8601=seconds)"
