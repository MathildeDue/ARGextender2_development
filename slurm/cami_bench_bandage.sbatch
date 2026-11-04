#!/usr/bin/env bash
# CAMI benchmark arms with graph targets = every strain-graph component holding a Bandage anchor (D56; BLAST
# hits with identity >= 90% and alignment length >= 100 bp, D55, chosen by slurm/bandage_tune.py, job 182651)
# on the five CAMI toy human-gut samples: A-graph-bandage (schedule A; default) or B3-graph-bandage
# (schedule B, every 3 rounds). Everything else exactly as in slurm/cami_benchmark.sbatch: seeds = every
# PanRes v2.1.0 gene in the unfiltered <sample>.mapstat (D52), streaming reads, 15 recruitment rounds
# (fixed-rounds), KMA 1.6.18, SPAdes 3.15.5, Bandage 0.9.0, BLAST+ 2.17.0. UPSTREAM_RESULTS (environment)
# = the ARGprofiler results directory holding the samples (default results_cami_toy_human_gut). Task = sample index (0-4: samples 0 2 3 4 6). The runs are written next to the arms of an
# existing benchmark, runs/cami/<bench>/A-graph-bandage/<sample>/ (refuses to overwrite), so that one
# evaluation scores all arms together. Reads the upstream ARGprofiler files only.
#   j=$(sbatch --parsable --array=0-4%5 slurm/cami_bench_bandage.sbatch bench_182133 [A|B3])
#
#SBATCH --job-name=argx_cami_bench_bandage
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%A_%a.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

BENCH=${1:?usage: sbatch --array=0-4%5 slurm/cami_bench_bandage.sbatch BENCH_DIR (e.g. bench_182133) [A|B3]}
SCHEDULE=${2:-A}
SAMPLES=(sample_0 sample_2 sample_3 sample_4 sample_6)
TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
(( TASK < 5 )) || { echo "error: task $TASK out of range" >&2; exit 2; }
SAMPLE=${SAMPLES[$TASK]}
[[ -d $RUNS/cami/$BENCH/A-graph/$SAMPLE ]] || { echo "error: $RUNS/cami/$BENCH has no A-graph run of $SAMPLE" >&2; exit 2; }
UPSTREAM=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
UPRES=$UPSTREAM/${UPSTREAM_RESULTS:-results_cami_toy_human_gut}
READS=$UPRES/trimmed_dedup/paired_end/$SAMPLE/$SAMPLE
MAPSTAT=$UPRES/kma_panres/paired_end/$SAMPLE/$SAMPLE.mapstat
PANRES=$UPSTREAM/prerequisites/manual_panres/v2.1.0/panres_genes.fa
GRAPH=(--profile msg --target-source strain-graph --bandage-prefix "$ENV_ROOT/argextender-bandage"
       --bandage-min-identity 90 --bandage-min-alignment 100)
case $SCHEDULE in
    A)  ARM=A-graph-bandage;  ARM_ARGS=("${GRAPH[@]}" --schedule A) ;;
    B3) ARM=B3-graph-bandage; ARM_ARGS=("${GRAPH[@]}" --schedule B --assemble-every 3) ;;
    *)  echo "error: schedule must be A or B3" >&2; exit 2 ;;
esac
for f in "${READS}_1.dedup.fastq" "${READS}_2.dedup.fastq" "${READS}_singleton.dedup.fastq" "$MAPSTAT" "$PANRES"; do
    [[ -s $f ]] || { echo "error: missing input $f" >&2; exit 2; }
done
OUT=$RUNS/cami/$BENCH/$ARM/$SAMPLE
[[ -e $OUT ]] && { echo "error: $OUT exists" >&2; exit 2; }
# uutils mkdir -p (the system mkdir) fails with "Already exists" when parallel tasks create the same parent
for _ in 1 2 3 4 5; do mkdir -p "$OUT" 2>/dev/null && break; sleep 2; done
[[ -d $OUT ]] || { echo "error: cannot create $OUT" >&2; exit 2; }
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
