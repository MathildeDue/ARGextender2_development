#!/usr/bin/env bash
# One run of the controlled runtime benchmark (submitted by slurm/cami_timing_submit.sh).
# Runs slurm/cami_bench_arm.sbatch unchanged for one BENCH/ARM/SAMPLE inside this job, and samples the
# node's load every 30 s into runs/cami/<BENCH>/node_load/<ARM>_<SAMPLE>.tsv:
#   load1, load5         /proc/loadavg (includes this run itself)
#   node_cpus_alloc      CPUs allocated on the node to all jobs (this job: 8)
#   other_jobs           every other job on the node as jobid:user:cpus (empty = run had the node alone)
# Settings of the run itself are those of cami_bench_arm.sbatch (8 CPUs, 32 GB, 15 rounds, streamed reads).
#
#SBATCH --job-name=argx_timing
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

USAGE="usage: sbatch slurm/cami_timing_run.sbatch BENCH ARM SAMPLE"
BENCH=${1:?$USAGE}
ARM=${2:?$USAGE}
SAMPLE=${3:?$USAGE}
NODE=$(hostname)
LOADDIR=$RUNS/cami/$BENCH/node_load
# uutils mkdir -p fails with "Already exists" when parallel jobs create the same parent
for _ in 1 2 3 4 5; do mkdir -p "$LOADDIR" 2>/dev/null && break; sleep 2; done
LOAD=$LOADDIR/${ARM}_${SAMPLE}.tsv
[[ -e $LOAD ]] && { echo "error: $LOAD exists" >&2; exit 2; }

sample_load() {
    printf 'time\tnode\tload1\tload5\tnode_cpus_alloc\tother_jobs\n'
    while :; do
        read -r l1 l5 _ < /proc/loadavg
        alloc=$(scontrol show node "$NODE" 2>/dev/null | tr ' ' '\n' | awk -F= '$1 == "CPUAlloc" {print $2}')
        others=$(squeue -h -w "$NODE" -o '%A:%u:%C' 2>/dev/null \
                 | awk -F: -v me="$SLURM_JOB_ID" '$1 != me' | paste -sd, - || true)
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$(date --iso-8601=seconds)" "$NODE" "$l1" "$l5" "${alloc:-NA}" "$others"
        sleep 30
    done
}
sample_load > "$LOAD" &
SAMPLER=$!
trap 'kill "$SAMPLER" 2>/dev/null || true' EXIT

echo "timing run: $BENCH $ARM $SAMPLE on $NODE (job $SLURM_JOB_ID)"
# Warm-up, not timed (the run's times come from its own manifest and time.txt): read the inputs once so
# every run starts with them in the node's file cache, not only the runs after the first of a sample.
UPSTREAM=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
UPRES=$UPSTREAM/${UPSTREAM_RESULTS:-results_cami_toy_human_gut}
READS=$UPRES/trimmed_dedup/paired_end/$SAMPLE/$SAMPLE
start=$(date +%s)
cat "${READS}_1.dedup.fastq" "${READS}_2.dedup.fastq" "${READS}_singleton.dedup.fastq" \
    "$UPRES/kma_panres/paired_end/$SAMPLE/$SAMPLE.mapstat" \
    "$UPSTREAM/prerequisites/manual_panres/v2.1.0/panres_genes.fa" > /dev/null
echo "warm-up: inputs read in $(( $(date +%s) - start )) s"
SLURM_ARRAY_TASK_ID=0 bash "$REPO/slurm/cami_bench_arm.sbatch" "$BENCH" "$ARM" "$SAMPLE"
