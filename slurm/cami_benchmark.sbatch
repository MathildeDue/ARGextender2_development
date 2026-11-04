#!/usr/bin/env bash
# HISTORICAL: uses graph options retired with D56 (--graph-policy, --graph-anchor-rule, --graph-depth);
# it documents earlier jobs and runs only with commit 920a47c or earlier.
# CAMI A/B/C benchmark: A-scaffold, A-graph, B(3)-graph on the five CAMI toy human-gut samples, with the
# design of ARGextender 2.0: seeds = every PanRes v2.1.0 gene in the unfiltered <sample>.mapstat (D52),
# streaming read handling (--read-store stream), legacy-match graph anchors (D50), whole ARG-connected
# components (D48), 15 recruitment rounds (fixed-rounds), KMA 1.6.18 and SPAdes 3.15.5 (argextender-dev).
# Task = sample index x 3 + arm; samples 0 2 3 4 6 (indices 0-4); arms 0 A-scaffold, 1 A-graph, 2 B3-graph.
# Outputs: runs/cami/bench_<job>/<arm>/<sample>/ (read the upstream ARGprofiler files only).
#   j=$(sbatch --parsable --array=0-14%5 slurm/cami_benchmark.sbatch)
#
#SBATCH --job-name=argx_cami_bench
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%A_%a.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

SAMPLES=(sample_0 sample_2 sample_3 sample_4 sample_6)
TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
(( TASK < 15 )) || { echo "error: task $TASK out of range" >&2; exit 2; }
SAMPLE=${SAMPLES[$((TASK / 3))]}
UPSTREAM=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
READS=$UPSTREAM/results/trimmed_dedup/paired_end/$SAMPLE/$SAMPLE
MAPSTAT=$UPSTREAM/results/kma_panres/paired_end/$SAMPLE/$SAMPLE.mapstat
PANRES=$UPSTREAM/prerequisites/manual_panres/v2.1.0/panres_genes.fa
GRAPH=(--profile msg --target-source strain-graph --graph-policy component --graph-anchor-rule legacy-match)
case $((TASK % 3)) in
    0) ARM=A-scaffold; ARM_ARGS=(--profile compat --schedule A) ;;
    1) ARM=A-graph;    ARM_ARGS=("${GRAPH[@]}" --schedule A) ;;
    2) ARM=B3-graph;   ARM_ARGS=("${GRAPH[@]}" --schedule B --assemble-every 3) ;;
esac
for f in "${READS}_1.dedup.fastq" "${READS}_2.dedup.fastq" "${READS}_singleton.dedup.fastq" "$MAPSTAT" "$PANRES"; do
    [[ -s $f ]] || { echo "error: missing input $f" >&2; exit 2; }
done
OUT=$RUNS/cami/bench_$JOB_ID/$ARM/$SAMPLE
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
echo "sample: $SAMPLE; arm: $ARM (${ARM_ARGS[*]}); 15 rounds; read store: stream; seeds: unfiltered mapstat" \
    | tee -a "$OUT/job_header.txt"
/usr/bin/time -v -o "$OUT/time.txt" \
    argextender run "${ARM_ARGS[@]}" --read-store stream --stop-rule fixed-rounds --total-rounds 15 \
    --threads "$SLURM_CPUS_PER_TASK" --mapstat "$MAPSTAT" --panres "$PANRES" \
    --reads-1 "${READS}_1.dedup.fastq" --reads-2 "${READS}_2.dedup.fastq" --singletons "${READS}_singleton.dedup.fastq" \
    --tool-prefix "$DEV_ENV" --expect-kma 1.6.18 --expect-spades 3.15.5 --out-prefix "$OUT/$SAMPLE"
du -sb "$OUT" | tee -a "$OUT/job_header.txt"
echo "finished:  $(date --iso-8601=seconds)"
