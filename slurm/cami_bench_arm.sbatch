#!/usr/bin/env bash
# One CAMI benchmark arm on a list of samples (one array task per sample), written to
# runs/cami/<bench>/<arm>/<sample>/ (refuses to overwrite), so that one evaluation scores all arms of a
# benchmark together and arms with different resources (C) can be submitted separately.
# Settings exactly as slurm/cami_bench_bandage.sbatch: seeds = every PanRes v2.1.0 gene in the unfiltered
# <sample>.mapstat (D52), streaming reads (D53), graph targets = every strain-graph component holding a
# Bandage anchor (D56; identity >= 90%, alignment >= 100 bp, D55), 15 recruitment rounds (fixed-rounds),
# KMA 1.6.18, SPAdes 3.15.5 (argextender-dev), Bandage 0.9.0 + BLAST+ 2.17.0 (argextender-bandage).
# Arms: A-scaffold, A-graph-bandage, B3-graph-bandage, C (compat, schedule C: read recruitment only, one
# final assembly). Experimental arms B3-graph-bandage-sasm-k25 and C-sasm-k25: the same without read
# alignment in recruitment (kma -sasm, round targets indexed with k = 25, no minimizers); arms
# B3-graph-bandage-sasm-k16 and C-sasm-k16: the same with k = 16 (kma -sasm, targets indexed with k = 16,
# no minimizers; production is -m 14 over k = 16). The KMA-anchored arms A-graph and B3-graph (legacy-match, D50) were retired with D56;
# their existing runs came from commit 920a47c or earlier.
# Arm T-scaffold (D57): compat, schedule T (assembly every round; recruitment to the 400 bp ends of the
# previous round's selected contigs, which go to SPAdes as --trusted-contigs).
# Arms T1000-scaffold (1000 bp ends) and T-whole-scaffold (--contig-end-bp 0: A's recruitment to the whole
# contigs, with the trusted contigs) separate the ends' length from the trusted contigs.
# Arms A-scaffold-sasm-k25, T-whole-scaffold-sasm-k25 and T-scaffold-sasm-k25: the same with mapping-only recruitment.
# Arm A-graph-bandage-sasm-k25: A-graph-bandage with mapping-only recruitment.
# D58: schedule T now selects from SPAdes contigs.fasta instead of scaffolds.fasta. The arms above that
# selected from scaffolds (T-scaffold, T1000-scaffold, T-whole-scaffold, T-*-scaffold-sasm-k25) are retired;
# their existing runs came from commit 6fa206e. Arms T-contigs (400 bp ends), T-whole-contigs (whole
# contigs) and their mapping-only versions T-contigs-sasm-k25 and T-whole-contigs-sasm-k25 select from contigs.
# Arm B3-graph-bandage-trusted-sasm-k25 (D59): B3-graph-bandage-sasm-k25 with the previous assembly's selected
# contigs (from contigs.fasta) as SPAdes --trusted-contigs; recruitment and graph targets unchanged.
# UPSTREAM_RESULTS (environment) = the ARGprofiler results directory holding the samples
# (default results_cami_toy_human_gut). Reads the upstream ARGprofiler files only.
#   sbatch --array=0-2 slurm/cami_bench_arm.sbatch bench_toy_extra A-scaffold sample_12 sample_15 sample_18
#   sbatch --array=0-2 --cpus-per-task=16 --mem=120G --time=7-00:00:00 \
#       slurm/cami_bench_arm.sbatch bench_toy_extra C sample_12 sample_15 sample_18
#   sbatch --array=0-2 --cpus-per-task=16 --mem=64G --time=3-00:00:00 \
#       slurm/cami_bench_arm.sbatch bench_sasm C-sasm-k25 sample_0 sample_2 sample_18
#   sbatch --array=0-2 --cpus-per-task=16 --mem=120G --time=3-00:00:00 \
#       slurm/cami_bench_arm.sbatch bench_sasm_k16 C-sasm-k16 sample_0 sample_2 sample_18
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
BANDAGE=(--profile msg --target-source strain-graph --bandage-prefix "$ENV_ROOT/argextender-bandage"
         --bandage-min-identity 90 --bandage-min-alignment 100)
SASM=(--recruit-skip-alignment --recruit-kmer-size 25)
SASM16=(--recruit-skip-alignment --recruit-kmer-size 16)
case $ARM in
    A-scaffold)       ARM_ARGS=(--profile compat --schedule A) ;;
    A-graph|B3-graph) echo "error: $ARM (KMA anchors, legacy-match) was retired with D56; use commit 920a47c" >&2
                      exit 2 ;;
    A-graph-bandage)  ARM_ARGS=("${BANDAGE[@]}" --schedule A) ;;
    B3-graph-bandage) ARM_ARGS=("${BANDAGE[@]}" --schedule B --assemble-every 3) ;;
    C)                ARM_ARGS=(--profile compat --schedule C) ;;
    T-scaffold|T1000-scaffold|T-whole-scaffold|T-whole-scaffold-sasm-k25|T-scaffold-sasm-k25)
                      echo "error: $ARM (schedule T selecting from scaffolds.fasta) was replaced with D58;" \
                           "use commit 6fa206e" >&2
                      exit 2 ;;
    T-contigs)        ARM_ARGS=(--profile compat --schedule T) ;;
    T-whole-contigs)  ARM_ARGS=(--profile compat --schedule T --contig-end-bp 0) ;;
    T-contigs-sasm-k25)       ARM_ARGS=(--profile compat --schedule T "${SASM[@]}") ;;
    T-whole-contigs-sasm-k25) ARM_ARGS=(--profile compat --schedule T --contig-end-bp 0 "${SASM[@]}") ;;
    B3-graph-bandage-sasm-k25) ARM_ARGS=("${BANDAGE[@]}" --schedule B --assemble-every 3 "${SASM[@]}") ;;
    B3-graph-bandage-trusted-sasm-k25)
                      ARM_ARGS=("${BANDAGE[@]}" --schedule B --assemble-every 3 --trusted-contigs "${SASM[@]}") ;;
    C-sasm-k25)       ARM_ARGS=(--profile compat --schedule C "${SASM[@]}") ;;
    A-scaffold-sasm-k25)       ARM_ARGS=(--profile compat --schedule A "${SASM[@]}") ;;
    A-graph-bandage-sasm-k25)  ARM_ARGS=("${BANDAGE[@]}" --schedule A "${SASM[@]}") ;;
    B3-graph-bandage-sasm-k16) ARM_ARGS=("${BANDAGE[@]}" --schedule B --assemble-every 3 "${SASM16[@]}") ;;
    C-sasm-k16)       ARM_ARGS=(--profile compat --schedule C "${SASM16[@]}") ;;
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
