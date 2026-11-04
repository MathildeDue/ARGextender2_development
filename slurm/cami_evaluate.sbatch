#!/usr/bin/env bash
# Evaluate the CAMI A/B/C pilot (slurm/cami_evaluate.py) against the frozen truth. Reads the runs, the
# truth and the upstream reads (read only); writes runs/cami/evaluation_<pilot job>/ only. The seeds are
# taken from the runs, and the targets are recomputed from their PanRes clusters (D52), which reproduces
# the frozen labels exactly for the 104-seed pilot (job 182030).
#   sbatch --dependency=afterany:$PILOT slurm/cami_evaluate.sbatch $PILOT 4 [ARMS] [own|frozen] [LABEL] [ROUNDS]
# ROUNDS (default 15): recruitment rounds every run must have completed.
# LABEL (optional) is appended to the output directory, e.g. evaluation_<job>_sample_4_<LABEL>, so a
# second evaluation of the same benchmark (more arms) does not replace the first; an existing evaluation
# (summary.tsv present) is never overwritten.
# own (default): targets = loci in the runs' own seeds' clusters; frozen: the truth build's labels
# (the 104 seeds of mapstat.filtered), for a like-for-like comparison with the 104-seed baseline.
#
#SBATCH --job-name=argx_cami_evaluate
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

PILOT=${1:?usage: sbatch slurm/cami_evaluate.sbatch PILOT_JOB_ID SAMPLE_NUMBER [ARMS]}
N=${2:?sample number}
ARMS=${3:-A-graph,A-scaffold,B3-graph,C}
TARGETS=${4:-own}
LABEL=${5:-}
ROUNDS=${6:-15}
UP=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
case $TARGETS in
    own) TARGET_ARGS=(--panres-meta "$UP/prerequisites/manual_panres/v2.1.0/PanGenes.tsv") ;;
    frozen) TARGET_ARGS=() ;;
    *) echo "error: targets must be own or frozen" >&2; exit 2 ;;
esac
OUT=$RUNS/cami/evaluation_${PILOT}_sample_$N   # one directory per sample (benchmark jobs hold several)
[[ $TARGETS == frozen ]] && OUT=${OUT}_frozen_targets
[[ -n $LABEL ]] && OUT=${OUT}_$LABEL
[[ -e $OUT/summary.tsv ]] && { echo "error: $OUT already holds an evaluation" >&2; exit 2; }
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
python slurm/cami_evaluate.py --runs "$RUNS/cami/$PILOT" --sample "sample_$N" --truth "$RUNS/cami/truth/sample_$N" \
    "${TARGET_ARGS[@]}" \
    --minimap2 "$ENV_ROOT/argextender-eval/bin/minimap2" --threads "$SLURM_CPUS_PER_TASK" --arms "$ARMS" --rounds "$ROUNDS" --out "$OUT"
echo "finished:  $(date --iso-8601=seconds)"
