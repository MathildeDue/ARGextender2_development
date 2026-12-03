#!/usr/bin/env bash
# ARGextender2 (final version) on the eight Toy Gut samples: A-scaffold and B-graph, 15 fixed rounds.
# Same inputs and resources as the timing benchmark (runs/cami/timing_bench/rep1).
# Array task i: strategy i / 8, sample i % 8. Output: runs/cami/<BENCH>/<strategy>/<sample>/<sample>.*
#
#   sbatch --array=0-15 slurm/cami_argx2_equiv.sbatch argx2_equiv
#
#SBATCH --job-name=argx2_equiv
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%A_%a.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"

BENCH=${1:?usage: sbatch --array=0-15 slurm/cami_argx2_equiv.sbatch BENCH}
STRATEGIES=(A-scaffold B-graph)
SAMPLES=(sample_0 sample_2 sample_3 sample_4 sample_6 sample_12 sample_15 sample_18)
STRATEGY=${STRATEGIES[SLURM_ARRAY_TASK_ID / 8]}
SAMPLE=${SAMPLES[SLURM_ARRAY_TASK_ID % 8]}

UPSTREAM=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
UPRES=$UPSTREAM/results   # the Toy Gut results (moved from results_cami_toy_human_gut on 2026-11-19)
READS=$UPRES/trimmed_dedup/paired_end/$SAMPLE/$SAMPLE

# KMA + SPAdes from argextender-dev (config.sh), Bandage + BLAST+ at the end of PATH;
# PYTHONPATH makes python import ARGextender2 instead of the old package in the dev env.
ARGX2=/hpc/projects/2026/unseenbio/ARGextender/ARGextender2
export PATH="$PATH:$ENV_ROOT/argextender-bandage/bin"
export PYTHONPATH=$ARGX2

OUT=$RUNS/cami/$BENCH/$STRATEGY/$SAMPLE
mkdir -p "$OUT"
use_job_tmp "$OUT"
cd "$OUT"
echo "$STRATEGY $SAMPLE on $(hostname); ARGextender2 $(git -C "$ARGX2" rev-parse --short HEAD)" | tee job_header.txt

/usr/bin/time -v -o time.txt \
    python -m argextender --strategy "$STRATEGY" --rounds 15 --min-growth 0 --threads "$SLURM_CPUS_PER_TASK" \
    --r1 "${READS}_1.dedup.fastq" --r2 "${READS}_2.dedup.fastq" --singletons "${READS}_singleton.dedup.fastq" \
    --mapstat "$UPRES/kma_panres/paired_end/$SAMPLE/$SAMPLE.mapstat" \
    --panres "$UPSTREAM/prerequisites/manual_panres/v2.1.0/panres_genes.fa" \
    --out "$OUT/$SAMPLE"
rm -rf "$OUT/tmp"
