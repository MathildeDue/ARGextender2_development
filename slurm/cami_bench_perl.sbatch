#!/usr/bin/env bash
# Original Perl ARGextender as the CAMI benchmark baseline (user decision 2026-11-02): the pipeline's
# targetAsm.pl run as the committed ARGprofiler rule runs it (whole PanRes v2.1.0 as the target database,
# KMA 1.4.9 and SPAdes 3.15.5 from argextender-baseline = ARGprofiler's env/argextender.yaml pins), with
# one change only: the fixed-rounds comparator (legacy/corrected/targetAsm_fixed_rounds.pl, saturation
# stop commented out) and iter = 14, i.e. exactly 15 recruitment/assembly rounds as every Python arm.
# Same input reads, CPUs and node class as slurm/cami_bench_arm.sbatch (8 CPUs; the pipeline gives it 20);
# 1700 MB (Perl peaked at 0.5 GB on sample_4, jobs 182056/182067; Python A-scaffold <= 1 GB): what is
# allocatable beside a 120 GB C run on a 128 GB node (4 GB MemSpecLimit), so timings stay on this node class.
# One array task per sample; output runs/cami/<bench>/Perl-fixed15/<sample>/ (refuses to overwrite).
# UPSTREAM_RESULTS (environment) = the ARGprofiler results directory holding the samples
# (default results_cami_toy_human_gut). Reads the upstream files only.
#   sbatch --array=0-<n-1> slurm/cami_bench_perl.sbatch BENCH_DIR SAMPLE...
#   e.g. sbatch --array=0-4 slurm/cami_bench_perl.sbatch bench_182133 sample_0 sample_2 sample_3 sample_4 sample_6
#
#SBATCH --job-name=argx_cami_bench_perl
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=1700M
#SBATCH --time=24:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%A_%a.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

USAGE="usage: sbatch --array=0-<n-1> slurm/cami_bench_perl.sbatch BENCH_DIR SAMPLE..."
BENCH=${1:?$USAGE}
shift
SAMPLES=("$@")
(( ${#SAMPLES[@]} )) || { echo "$USAGE" >&2; exit 2; }
SAMPLE=${SAMPLES[${SLURM_ARRAY_TASK_ID:?run as an array job}]}
UPSTREAM=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
UPRES=$UPSTREAM/${UPSTREAM_RESULTS:-results_cami_toy_human_gut}
READS=$UPRES/trimmed_dedup/paired_end/$SAMPLE/$SAMPLE
PANRES=$UPSTREAM/prerequisites/db_panres/panres_genes.fa   # the pipeline's target database
ARM=Perl-fixed15
OUT=$RUNS/cami/$BENCH/$ARM/$SAMPLE
[[ -e $OUT ]] && { echo "error: $OUT exists" >&2; exit 2; }
for _ in 1 2 3 4 5; do mkdir -p "$OUT" 2>/dev/null && break; sleep 2; done
[[ -d $OUT ]] || { echo "error: cannot create $OUT" >&2; exit 2; }
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
echo "sample: $SAMPLE ($UPRES); arm: $ARM (targetAsm_fixed_rounds.pl, iter 14 = 15 rounds); env: $BASELINE_ENV;" \
    "target db: $PANRES ($(grep -c '>' "$PANRES") sequences, sha256 $(sha256sum "$PANRES" | cut -c1-16))" \
    | tee -a "$OUT/job_header.txt"
/usr/bin/time -v -o "$OUT/time.txt" \
    argextender legacy run --script human_microbiome_fixed_rounds --iter 14 --threads "$SLURM_CPUS_PER_TASK" \
    --db "$PANRES" --reads-1 "${READS}_1.dedup.fastq" --reads-2 "${READS}_2.dedup.fastq" \
    --singletons "${READS}_singleton.dedup.fastq" --out-prefix "$OUT/$SAMPLE" \
    --env-prefix "$BASELINE_ENV" --expect-kma 1.4.9 --expect-spades 3.15.5
du -sb "$OUT" | tee -a "$OUT/job_header.txt"
echo "finished:  $(date --iso-8601=seconds)"
