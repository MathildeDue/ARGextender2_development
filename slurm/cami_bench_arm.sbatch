#!/usr/bin/env bash
# One CAMI benchmark arm on a list of samples (one array task per sample), written to
# runs/cami/<bench>/<arm>/<sample>/ (refuses to overwrite), so that one evaluation scores all arms of a
# benchmark together and arms with different resources (C) can be submitted separately.
# Settings exactly as slurm/cami_benchmark.sbatch (legacy-match arms) and slurm/cami_bench_bandage.sbatch
# (D55 bandage-reduce arms): seeds = every PanRes v2.1.0 gene in the unfiltered <sample>.mapstat (D52),
# streaming reads (D53), whole ARG-connected components (D48), 15 recruitment rounds (fixed-rounds),
# KMA 1.6.18, SPAdes 3.15.5 (argextender-dev), Bandage 0.9.0 + BLAST+ 2.17.0 (argextender-bandage).
# Arms: A-scaffold, A-graph, B3-graph (legacy-match), A-graph-bandage, B3-graph-bandage (bandage-reduce,
# identity >= 90%, alignment >= 100 bp), C (compat, schedule C: read recruitment only, one final assembly).
# UPSTREAM_RESULTS (environment) = the ARGprofiler results directory holding the samples
# (default results_cami_toy_human_gut). Reads the upstream ARGprofiler files only.
#   sbatch --array=0-2 slurm/cami_bench_arm.sbatch bench_toy_extra A-scaffold sample_12 sample_15 sample_18
#   sbatch --array=0-2 --cpus-per-task=16 --mem=120G --time=7-00:00:00 \
#       slurm/cami_bench_arm.sbatch bench_toy_extra C sample_12 sample_15 sample_18
#
#SBATCH --job-name=argx_cami_bench_arm
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%A_%a.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

USAGE="usage: sbatch --array=0-<n-1> slurm/cami_bench_arm.sbatch BENCH_DIR ARM SAMPLE..."
BENCH=${1:?$USAGE}
ARM=${2:?$USAGE}
shift 2
SAMPLES=("$@")
(( ${#SAMPLES[@]} > 0 )) || { echo "error: no samples; $USAGE" >&2; exit 2; }
TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
(( TASK < ${#SAMPLES[@]} )) || { echo "error: task $TASK out of range" >&2; exit 2; }
SAMPLE=${SAMPLES[$TASK]}
UPSTREAM=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
UPRES=$UPSTREAM/${UPSTREAM_RESULTS:-results_cami_toy_human_gut}
READS=$UPRES/trimmed_dedup/paired_end/$SAMPLE/$SAMPLE
MAPSTAT=$UPRES/kma_panres/paired_end/$SAMPLE/$SAMPLE.mapstat
PANRES=$UPSTREAM/prerequisites/manual_panres/v2.1.0/panres_genes.fa
LEGACY=(--profile msg --target-source strain-graph --graph-policy component --graph-anchor-rule legacy-match)
BANDAGE=(--profile msg --target-source strain-graph --graph-policy component
         --graph-anchor-rule bandage-reduce --bandage-prefix "$ENV_ROOT/argextender-bandage"
         --bandage-min-identity 90 --bandage-min-alignment 100)
case $ARM in
    A-scaffold)       ARM_ARGS=(--profile compat --schedule A) ;;
    A-graph)          ARM_ARGS=("${LEGACY[@]}" --schedule A) ;;
    B3-graph)         ARM_ARGS=("${LEGACY[@]}" --schedule B --assemble-every 3) ;;
    A-graph-bandage)  ARM_ARGS=("${BANDAGE[@]}" --schedule A) ;;
    B3-graph-bandage) ARM_ARGS=("${BANDAGE[@]}" --schedule B --assemble-every 3) ;;
    C)                ARM_ARGS=(--profile compat --schedule C) ;;
    *) echo "error: unknown arm $ARM" >&2; exit 2 ;;
esac
for f in "${READS}_1.dedup.fastq" "${READS}_2.dedup.fastq" "${READS}_singleton.dedup.fastq" "$MAPSTAT" "$PANRES"; do
    [[ -s $f ]] || { echo "error: missing input $f" >&2; exit 2; }
done
OUT=$RUNS/cami/$BENCH/$ARM/$SAMPLE
[[ -e $OUT ]] && { echo "error: $OUT exists (an interrupted run continues with: argextender resume)" >&2; exit 2; }
# uutils mkdir -p (the system mkdir) fails with "Already exists" when parallel tasks create the same parent
for _ in 1 2 3 4 5; do mkdir -p "$OUT" 2>/dev/null && break; sleep 2; done
[[ -d $OUT ]] || { echo "error: cannot create $OUT" >&2; exit 2; }
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
echo "sample: $SAMPLE ($UPRES); arm: $ARM (${ARM_ARGS[*]}); 15 rounds; read store: stream; seeds: unfiltered mapstat" \
    | tee -a "$OUT/job_header.txt"
/usr/bin/time -v -o "$OUT/time.txt" \
    argextender run "${ARM_ARGS[@]}" --read-store stream --stop-rule fixed-rounds --total-rounds 15 \
    --threads "$SLURM_CPUS_PER_TASK" --mapstat "$MAPSTAT" --panres "$PANRES" \
    --reads-1 "${READS}_1.dedup.fastq" --reads-2 "${READS}_2.dedup.fastq" --singletons "${READS}_singleton.dedup.fastq" \
    --tool-prefix "$DEV_ENV" --expect-kma 1.6.18 --expect-spades 3.15.5 --out-prefix "$OUT/$SAMPLE"
du -sb "$OUT" | tee -a "$OUT/job_header.txt"
echo "finished:  $(date --iso-8601=seconds)"
