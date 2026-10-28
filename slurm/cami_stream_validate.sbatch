#!/usr/bin/env bash
# Real-data validation of streaming read handling (docs/planning/12_streaming_reads.md): the CAMI pilot's
# arms rerun on sample_4 with --read-store stream and exactly the pilot's inputs, to be compared byte for
# byte with the in-memory pilot (job 182030) by slurm/stream_compare.py:
#   seeds = the pilot's 104 references (copied from its A-scaffold run; passed as --targets, with the
#   complete PanRes as annotation database, which is what the pilot used), the same reads, KMA 1.6.18,
#   SPAdes 3.15.5, 15 recruitment rounds, legacy-match anchors.
#   task 0 A-scaffold   task 1 A-graph   task 2 B3-graph   task 3 C (6 rounds: rounds 1-5 must equal
#   the pilot's C, whose 15 rounds take far too long to repeat)
#   j=$(sbatch --parsable --array=0-3 slurm/cami_stream_validate.sbatch 182030)
#   sbatch --dependency=afterany:$j slurm/stream_compare.sbatch $j 182030
#
#SBATCH --job-name=argx_stream_validate
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%A_%a.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

PILOT=${1:?usage: sbatch slurm/cami_stream_validate.sbatch PILOT_JOB}
SAMPLE=sample_4
UPSTREAM=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
READS=$UPSTREAM/results/trimmed_dedup/paired_end/$SAMPLE/$SAMPLE
PANRES=$UPSTREAM/prerequisites/manual_panres/v2.1.0/panres_genes.fa
TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
ROUNDS=15
GRAPH=(--profile msg --target-source strain-graph --graph-policy component --graph-anchor-rule legacy-match)
case $TASK in
    0) ARM=A-scaffold; ARM_ARGS=(--profile compat --schedule A) ;;
    1) ARM=A-graph;    ARM_ARGS=("${GRAPH[@]}" --schedule A) ;;
    2) ARM=B3-graph;   ARM_ARGS=("${GRAPH[@]}" --schedule B --assemble-every 3) ;;
    3) ARM=C;          ARM_ARGS=(--profile compat --schedule C); ROUNDS=6 ;;
    *) echo "error: task $TASK out of range" >&2; exit 2 ;;
esac
OUT=$RUNS/cami/stream_$JOB_ID/$ARM/$SAMPLE
mkdir -p "$OUT"
use_job_tmp "$OUT"
cp "$RUNS/cami/$PILOT/A-scaffold/$SAMPLE/$SAMPLE.argx_work/seeds.fasta" "$OUT/pilot_seeds.fasta"
job_header | tee "$OUT/job_header.txt"
echo "arm: $ARM (${ARM_ARGS[*]}); rounds $ROUNDS; read store: stream; seeds: $(grep -c '>' "$OUT/pilot_seeds.fasta") (pilot $PILOT)" \
    | tee -a "$OUT/job_header.txt"
/usr/bin/time -v -o "$OUT/time.txt" \
    argextender run "${ARM_ARGS[@]}" --read-store stream --stop-rule fixed-rounds --total-rounds "$ROUNDS" \
    --threads "$SLURM_CPUS_PER_TASK" --targets "$OUT/pilot_seeds.fasta" --annotation-db "$PANRES" \
    --reads-1 "${READS}_1.dedup.fastq" --reads-2 "${READS}_2.dedup.fastq" --singletons "${READS}_singleton.dedup.fastq" \
    --tool-prefix "$DEV_ENV" --expect-kma 1.6.18 --expect-spades 3.15.5 --out-prefix "$OUT/$SAMPLE"
du -sb "$OUT" | tee -a "$OUT/job_header.txt"
echo "finished:  $(date --iso-8601=seconds)"
