#!/usr/bin/env bash
# HISTORICAL: uses graph options retired with D56 (--graph-policy, --graph-anchor-rule, --graph-depth);
# it documents earlier jobs and runs only with commit 920a47c or earlier.
# CAMI A/B/C pilot (docs/planning/09_CAMI_pilot_plan.md): one CAMI toy human-gut sample, read-only
# upstream ARGprofiler inputs (deduplicated reads; seeds = every PanRes v2.1.0 gene listed in the
# unfiltered <sample>.mapstat, D2/D52), KMA 1.6.18 and SPAdes 3.15.5 from argextender-dev, fixed-rounds.
# (Job 182030 ran before D52 with the 104 references of mapstat.filtered: a historical benchmark.)
#   task 0  A-graph     task 1  A-scaffold     task 2  B3-graph     task 3  C
#   comparison arms (anchors by the D49 >= 0.97 rule; not in the default array):
#   task 4  A-graph-d49    task 5  B3-graph-d49
# Arguments: [TOTAL_ROUNDS (default 15)] [SAMPLE (default sample_4)] [READ_STORE stream|memory (default stream)]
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
READ_STORE=${3:-stream}
UPSTREAM=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
READS=$UPSTREAM/results/trimmed_dedup/paired_end/$SAMPLE
MAPSTAT=$UPSTREAM/results/kma_panres/paired_end/$SAMPLE/$SAMPLE.mapstat   # unfiltered (D52)
PANRES=$UPSTREAM/prerequisites/manual_panres/v2.1.0/panres_genes.fa   # PanRes v2.1.0 (as indexed upstream)
for f in "$READS/${SAMPLE}_1.dedup.fastq" "$READS/${SAMPLE}_2.dedup.fastq" "$READS/${SAMPLE}_singleton.dedup.fastq" \
         "$MAPSTAT" "$PANRES"; do
    [[ -s $f ]] || { echo "error: missing input $f" >&2; exit 2; }
done
TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
D49=(--profile msg --target-source strain-graph --graph-policy component --graph-anchor-rule seed-consistent)
# graph arms: whole ARG-connected components; anchors by the original KMA selection + matchAsm (D50)
GRAPH=(--profile msg --target-source strain-graph --graph-policy component --graph-anchor-rule legacy-match)
case $TASK in
    0) ARM=A-graph;    ARM_ARGS=("${GRAPH[@]}" --schedule A) ;;
    1) ARM=A-scaffold; ARM_ARGS=(--profile compat --schedule A) ;;
    2) ARM=B3-graph;   ARM_ARGS=("${GRAPH[@]}" --schedule B --assemble-every 3) ;;
    3) ARM=C;          ARM_ARGS=(--profile compat --schedule C) ;;
    4) ARM=A-graph-d49;  ARM_ARGS=("${D49[@]}" --schedule A) ;;
    5) ARM=B3-graph-d49; ARM_ARGS=("${D49[@]}" --schedule B --assemble-every 3) ;;
    *) echo "error: task $TASK out of range" >&2; exit 2 ;;
esac
OUT=$RUNS/cami/$JOB_ID/$ARM/$SAMPLE
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
echo "sample:    $SAMPLE; arm: $ARM (${ARM_ARGS[*]}); recruitment rounds: $TOTAL_ROUNDS; read store: $READ_STORE" \
    | tee -a "$OUT/job_header.txt"
df -h "$OUT" | tail -1 | tee -a "$OUT/job_header.txt"

/usr/bin/time -v -o "$OUT/time.txt" \
    argextender run "${ARM_ARGS[@]}" --read-store "$READ_STORE" --stop-rule fixed-rounds --total-rounds "$TOTAL_ROUNDS" \
    --threads "$SLURM_CPUS_PER_TASK" --mapstat "$MAPSTAT" --panres "$PANRES" \
    --reads-1 "$READS/${SAMPLE}_1.dedup.fastq" --reads-2 "$READS/${SAMPLE}_2.dedup.fastq" \
    --singletons "$READS/${SAMPLE}_singleton.dedup.fastq" \
    --tool-prefix "$DEV_ENV" --expect-kma 1.6.18 --expect-spades 3.15.5 --out-prefix "$OUT/$SAMPLE"
du -sh "$OUT" | tee -a "$OUT/job_header.txt"
echo "finished:  $(date --iso-8601=seconds)"
