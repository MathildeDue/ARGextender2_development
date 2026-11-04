#!/usr/bin/env bash
# Small strategy C test on CAMI sample_4: schedule C (recruit every round, assemble once at the end) with
# 7 recruitment rounds, three recruitment variants (task 0-2):
#   0 C7            production recruitment (KMA with read alignment; targets indexed -m 14, k 16)
#   1 C7-sasm-k25   k-mer mapping only (kma -sasm), round targets indexed with k = 25
#   2 C7-sasm-k31   k-mer mapping only (kma -sasm), round targets indexed with k = 31
# Everything else as in slurm/cami_benchmark.sbatch: seeds = every PanRes v2.1.0 gene in the unfiltered
# mapstat (D52), streaming reads, scaffold selection after the final assembly, fixed-rounds, KMA 1.6.18,
# SPAdes 3.15.5. Outputs: runs/cami/ctest_<job>/<arm>/sample_4/. Reads the upstream files only.
#   j=$(sbatch --parsable --array=0-2 slurm/cami_c_test.sbatch)
#
#SBATCH --job-name=argx_cami_c_test
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%A_%a.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
case $TASK in
    0) ARM=C7;          VARIANT=() ;;
    1) ARM=C7-sasm-k25; VARIANT=(--recruit-skip-alignment --recruit-kmer-size 25) ;;
    2) ARM=C7-sasm-k31; VARIANT=(--recruit-skip-alignment --recruit-kmer-size 31) ;;
    *) echo "error: task $TASK out of range" >&2; exit 2 ;;
esac
SAMPLE=sample_4
UPSTREAM=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
READS=$UPSTREAM/results/trimmed_dedup/paired_end/$SAMPLE/$SAMPLE
MAPSTAT=$UPSTREAM/results/kma_panres/paired_end/$SAMPLE/$SAMPLE.mapstat
PANRES=$UPSTREAM/prerequisites/manual_panres/v2.1.0/panres_genes.fa
for f in "${READS}_1.dedup.fastq" "${READS}_2.dedup.fastq" "${READS}_singleton.dedup.fastq" "$MAPSTAT" "$PANRES"; do
    [[ -s $f ]] || { echo "error: missing input $f" >&2; exit 2; }
done
OUT=$RUNS/cami/ctest_$JOB_ID/$ARM/$SAMPLE
[[ -e $OUT ]] && { echo "error: $OUT exists" >&2; exit 2; }
# uutils mkdir -p (the system mkdir) fails with "Already exists" when parallel tasks create the same parent
for _ in 1 2 3 4 5; do mkdir -p "$OUT" 2>/dev/null && break; sleep 2; done
[[ -d $OUT ]] || { echo "error: cannot create $OUT" >&2; exit 2; }
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
echo "sample: $SAMPLE; arm: $ARM (schedule C, ${VARIANT[*]:-production recruitment}); 7 rounds; read store: stream" \
    | tee -a "$OUT/job_header.txt"
/usr/bin/time -v -o "$OUT/time.txt" \
    argextender run --profile compat --target-source scaffolds --schedule C "${VARIANT[@]}" \
    --read-store stream --stop-rule fixed-rounds --total-rounds 7 \
    --threads "$SLURM_CPUS_PER_TASK" --mapstat "$MAPSTAT" --panres "$PANRES" \
    --reads-1 "${READS}_1.dedup.fastq" --reads-2 "${READS}_2.dedup.fastq" --singletons "${READS}_singleton.dedup.fastq" \
    --tool-prefix "$DEV_ENV" --expect-kma 1.6.18 --expect-spades 3.15.5 --out-prefix "$OUT/$SAMPLE"
du -sb "$OUT" | tee -a "$OUT/job_header.txt"
echo "finished:  $(date --iso-8601=seconds)"
