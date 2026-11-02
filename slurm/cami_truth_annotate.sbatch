#!/usr/bin/env bash
# ARG loci in a CAMI sample's source genomes (evaluation spec §3.6; approved 2026-10-26):
# complete PanRes v2.1.0 aligned with the pinned minimap2 (argextender-eval) to the genomes in
# runs/cami/truth/sample_<n>/genomes; writes runs/cami/truth/sample_<n>/annotation/ only.
# Upstream ARGprofiler files (PanRes, mapstat) are read, never written. (sample_4's annotation, job 181228,
# was made with mapstat.filtered before D52; its target labels are recomputed per run at evaluation.)
#   sbatch slurm/cami_truth_annotate.sbatch 4
# UPSTREAM_RESULTS (environment) = the ARGprofiler results directory holding the sample's mapstat
# (default results_cami_toy_human_gut; results/ now holds the Strain Madness samples).
#
#SBATCH --job-name=argx_cami_truth_annotate
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

N=${1:?usage: sbatch slurm/cami_truth_annotate.sbatch SAMPLE_NUMBER}
UP=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
UPRES=$UP/${UPSTREAM_RESULTS:-results_cami_toy_human_gut}
EVAL_ENV=$ENV_ROOT/argextender-eval
TRUTH=$RUNS/cami/truth/sample_$N
[[ -f $TRUTH/MANIFEST.sha256 ]] || { echo "error: $TRUTH not prepared" >&2; exit 2; }
mkdir -p "$RUNS/cami/tmp_$JOB_ID"
use_job_tmp "$RUNS/cami/tmp_$JOB_ID"
job_header
echo "minimap2:  $("$EVAL_ENV/bin/minimap2" --version) ($EVAL_ENV)"
/usr/bin/time -v -o "$RUNS/cami/tmp_$JOB_ID/time.txt" \
    python slurm/cami_truth_annotate.py --truth "$TRUTH" \
    --panres "$UP/prerequisites/manual_panres/v2.1.0/panres_genes.fa" \
    --panres-meta "$UP/prerequisites/manual_panres/v2.1.0/PanGenes.tsv" \
    --mapstat "$UPRES/kma_panres/paired_end/sample_$N/sample_$N.mapstat" \
    --minimap2 "$EVAL_ENV/bin/minimap2" --threads "$SLURM_CPUS_PER_TASK"
mv "$RUNS/cami/tmp_$JOB_ID/time.txt" "$TRUTH/annotation/time.txt"
rm -rf "$RUNS/cami/tmp_$JOB_ID"
echo "finished:  $(date --iso-8601=seconds)"
