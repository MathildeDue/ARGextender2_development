#!/usr/bin/env bash
# A/B/C analysis after slurm/abc_pilot.sbatch (reads files only; slurm/abc_compare.py).
# Arguments: the abc_pilot array job ID, then any abc_compare.py options.
# Results: runs/abc/analysis_<job>/{summary,rounds,assemblies,frontier}.tsv.
#   smoke test:  sbatch --dependency=afterany:$j slurm/abc_analysis.sbatch $j \
#                    --scenarios F1_single_context,F2_is_flanked_plasmid
#   full pilot:  sbatch --dependency=afterany:$j slurm/abc_analysis.sbatch $j
#
#SBATCH --job-name=argx_abc_analysis
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

JOB=${1:?usage: sbatch slurm/abc_analysis.sbatch ABC_PILOT_JOB_ID [options]}
OUT=$RUNS/abc/analysis_$JOB
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
python slurm/abc_compare.py --runs "$RUNS/abc/$JOB" --fixtures "$RUNS/m2/fixtures" \
    --clusters "$REPO/tests/fixtures/data/panres2_filtered_subset_m2_clusters.tsv" --rounds 15 --out "$OUT" "${@:2}"
echo "finished:  $(date --iso-8601=seconds)"
