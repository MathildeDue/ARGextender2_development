#!/usr/bin/env bash
# CAMI A/B/C pilot (docs/planning/09_CAMI_pilot_plan.md): one CAMI toy human-gut sample, read-only
# upstream ARGprofiler inputs (deduplicated reads; seeds = references detected in mapstat.filtered,
# PanRes v2.1.0, D2), KMA 1.6.18 and SPAdes 3.15.5 from argextender-dev, fixed-rounds.
#   task 0  A-graph     task 1  A-scaffold     task 2  B3-graph     task 3  C
# Arguments: [TOTAL_ROUNDS (default 15)] [SAMPLE (default sample_4)]
#   resource probe:  sbatch --array=1 --time=06:00:00 slurm/cami_pilot.sbatch 2
#   pilot:           sbatch --array=0-3 slurm/cami_pilot.sbatch 15
# Outputs: runs/cami/<job>/<arm>/<sample>/ (git-ignored). Upstream results are never written.
#
#SBATCH --job-name=argx_cami_pilot
#SBATCH --partition=standard
#SBATCH --array=0-3
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%A_%a.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

TOTAL_ROUNDS=${1:-15}
SAMPLE=${2:-sample_4}
UPSTREAM=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
READS=$UPSTREAM/results/trimmed_dedup/paired_end/$SAMPLE
MAPSTAT=$UPSTREAM/results/kma_panres/paired_end/$SAMPLE/$SAMPLE.mapstat.filtered
PANRES=$UPSTREAM/prerequisites/manual_panres/v2.1.0/panres_genes.fa   # PanRes v2.1.0 (as indexed upstream)
for f in "$READS/${SAMPLE}_1.dedup.fastq" "$READS/${SAMPLE}_2.dedup.fastq" "$READS/${SAMPLE}_singleton.dedup.fastq" \
         "$MAPSTAT" "$PANRES"; do
    [[ -s $f ]] || { echo "error: missing input $f" >&2; exit 2; }
done
TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
GRAPH=(--profile msg --target-source strain-graph --graph-policy component)
case $TASK in
    0) ARM=A-graph;    ARM_ARGS=("${GRAPH[@]}" --schedule A) ;;
    1) ARM=A-scaffold; ARM_ARGS=(--profile compat --schedule A) ;;
    2) ARM=B3-graph;   ARM_ARGS=("${GRAPH[@]}" --schedule B --assemble-every 3) ;;
    3) ARM=C;          ARM_ARGS=(--profile compat --schedule C) ;;
    *) echo "error: task $TASK out of range" >&2; exit 2 ;;
esac
OUT=$RUNS/cami/$JOB_ID/$ARM/$SAMPLE
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
echo "sample:    $SAMPLE; arm: $ARM (${ARM_ARGS[*]}); recruitment rounds: $TOTAL_ROUNDS" | tee -a "$OUT/job_header.txt"
df -h "$OUT" | tail -1 | tee -a "$OUT/job_header.txt"

/usr/bin/time -v -o "$OUT/time.txt" \
    argextender run "${ARM_ARGS[@]}" --stop-rule fixed-rounds --total-rounds "$TOTAL_ROUNDS" \
    --threads "$SLURM_CPUS_PER_TASK" --mapstat-filtered "$MAPSTAT" --panres "$PANRES" \
    --reads-1 "$READS/${SAMPLE}_1.dedup.fastq" --reads-2 "$READS/${SAMPLE}_2.dedup.fastq" \
    --singletons "$READS/${SAMPLE}_singleton.dedup.fastq" \
    --tool-prefix "$DEV_ENV" --expect-kma 1.6.18 --expect-spades 3.15.5 --out-prefix "$OUT/$SAMPLE"
du -sh "$OUT" | tee -a "$OUT/job_header.txt"
echo "finished:  $(date --iso-8601=seconds)"
