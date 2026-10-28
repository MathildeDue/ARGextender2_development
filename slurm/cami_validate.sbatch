#!/usr/bin/env bash
# Validate the CAMI contig scorer and read placement on the real sample truth (slurm/cami_validate.py;
# docs/planning/11_CAMI_evaluation.md). Reads the truth directory and the upstream deduplicated reads
# (read only); writes runs/cami/validation_<job>/ only.
#   sbatch slurm/cami_validate.sbatch 4
#
#SBATCH --job-name=argx_cami_validate
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

N=${1:?usage: sbatch slurm/cami_validate.sbatch SAMPLE_NUMBER}
READS=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome/results/trimmed_dedup/paired_end/sample_$N/sample_$N
OUT=$RUNS/cami/validation_$JOB_ID
mkdir -p "$RUNS/cami/tmp_$JOB_ID"
use_job_tmp "$RUNS/cami/tmp_$JOB_ID"
job_header
/usr/bin/time -v -o "$RUNS/cami/tmp_$JOB_ID/time.txt" \
    python slurm/cami_validate.py --truth "$RUNS/cami/truth/sample_$N" \
    --reads-1 "${READS}_1.dedup.fastq" --reads-2 "${READS}_2.dedup.fastq" \
    --minimap2 "$ENV_ROOT/argextender-eval/bin/minimap2" --threads "$SLURM_CPUS_PER_TASK" --out "$OUT"
mv "$RUNS/cami/tmp_$JOB_ID/time.txt" "$OUT/time.txt"
rm -rf "$RUNS/cami/tmp_$JOB_ID"
echo "finished:  $(date --iso-8601=seconds)"
