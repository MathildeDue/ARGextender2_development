#!/usr/bin/env bash
# CAMI readiness, read-only (docs/planning/09_CAMI_pilot_plan.md §5): list the members (names, sizes)
# of the CAMI toy human-gut archives needed for ground truth, and checksum the pilot sample's inputs.
# Nothing is extracted or modified; outputs go to runs/cami/inventory_<job>/.
#   sbatch slurm/cami_inventory.sbatch [SAMPLE]      (default sample_4)
#
#SBATCH --job-name=argx_cami_inventory
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

SAMPLE=${1:-sample_4}
CAMI=/hpc/projects/2026/unseenbio/CAMI_benchmark/toy_human_gut/raw
UPSTREAM=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome/results
OUT=$RUNS/cami/inventory_$JOB_ID
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
for archive in source_genomes.tar.gz "${SAMPLE}_gsa.tar.gz" "${SAMPLE}_reads.tar.gz"; do
    echo "listing $archive"
    tar -tvzf "$CAMI/$archive" > "$OUT/${archive%.tar.gz}.members.txt"
done
sha256sum "$UPSTREAM"/trimmed_dedup/paired_end/"$SAMPLE"/"$SAMPLE"_{1,2,singleton}.dedup.fastq \
    "$UPSTREAM"/kma_panres/paired_end/"$SAMPLE"/"$SAMPLE".mapstat.filtered \
    /hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome/prerequisites/manual_panres/v2.1.0/{panres_genes.fa,PanGenes.tsv} \
    > "$OUT/${SAMPLE}_inputs.sha256"
echo "finished:  $(date --iso-8601=seconds)"
