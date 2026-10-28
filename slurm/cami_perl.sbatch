#!/usr/bin/env bash
# Resource comparison: the original Perl ARGextender (vendored targetAsm.pl, unmodified; the pipeline's
# copy) on one CAMI sample with the same inputs as the Python pilot: the upstream deduplicated reads,
# the run's seeds (the detected references, written by the pilot's A-scaffold run), KMA 1.6.18 and
# SPAdes 3.15.5 (argextender-dev), and iter = 14. The pipeline script never stops early (stopping bug),
# so it makes exactly 15 recruitment passes, as the 15-round pilot. Run through the legacy harness in
# a fresh work directory; nothing upstream or historical is written.
#   sbatch slurm/cami_perl.sbatch PILOT_JOB SAMPLE        (e.g. 182030 sample_4)
#
#SBATCH --job-name=argx_cami_perl
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

PILOT=${1:?usage: sbatch slurm/cami_perl.sbatch PILOT_JOB SAMPLE}
SAMPLE=${2:?sample, e.g. sample_4}
READS=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome/results/trimmed_dedup/paired_end/$SAMPLE/$SAMPLE
SEEDS_SRC=$RUNS/cami/$PILOT/A-scaffold/$SAMPLE/$SAMPLE.argx_work/seeds.fasta
OUT=$RUNS/cami/perl_$JOB_ID/$SAMPLE
mkdir -p "$OUT"
use_job_tmp "$OUT"
[[ -s $SEEDS_SRC ]] || { echo "error: no seeds at $SEEDS_SRC" >&2; exit 2; }
cp "$SEEDS_SRC" "$OUT/seeds.fasta"   # the same 104 detected references as the Python pilot
job_header | tee "$OUT/job_header.txt"
echo "seeds:     $(grep -c '>' "$OUT/seeds.fasta") references, sha256 $(sha256sum "$OUT/seeds.fasta" | cut -c1-16)" | tee -a "$OUT/job_header.txt"

/usr/bin/time -v -o "$OUT/time.txt" \
    argextender legacy run --script human_microbiome --iter 14 --threads "$SLURM_CPUS_PER_TASK" \
    --db "$OUT/seeds.fasta" --reads-1 "${READS}_1.dedup.fastq" --reads-2 "${READS}_2.dedup.fastq" \
    --singletons "${READS}_singleton.dedup.fastq" --out-prefix "$OUT/$SAMPLE" \
    --env-prefix "$DEV_ENV" --expect-kma 1.6.18 --expect-spades 3.15.5
du -sb "$OUT" | tee -a "$OUT/job_header.txt"
echo "finished:  $(date --iso-8601=seconds)"
