#!/usr/bin/env bash
# Paired controlled runtime benchmark: Perl-fixed15 vs Python A-scaffold.
# Submit from ARGprofiler2 repository root:
#   mkdir -p runs/slurm
#   sbatch --array=0 slurm/cami_timing_perl_vs_ascaffold.sbatch
#   sbatch --array=1-15%4 slurm/cami_timing_perl_vs_ascaffold.sbatch
# Every task benchmarks one CAMI sample and one replicate, running BOTH
# methods sequentially on the SAME compute node. The order alternates by replicate.

#SBATCH --job-name=perl_vs_ascaffold
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen,oldearth
#SBATCH --output=runs/slurm/%x_%A_%a.out
#SBATCH --error=runs/slurm/%x_%A_%a.err

export UPSTREAM_RESULTS=results

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

SAMPLES=(sample_0 sample_2 sample_3 sample_4 sample_6 sample_12 sample_15 sample_18)
TASK=${SLURM_ARRAY_TASK_ID:?Submit as a SLURM array}
(( TASK >= 0 && TASK < 16 )) || { echo "Invalid array task: $TASK" >&2; exit 2; }
SAMPLE=${SAMPLES[$(( TASK / 2 ))]}
REP=$(( TASK % 2 + 1 ))
BENCH=perl_vs_ascaffold_timing_20261125
BENCH_REP="$BENCH/rep$REP"
NODE=$(hostname)
METADATA="$RUNS/cami/$BENCH/metadata"
mkdir -p "$METADATA"
STATUS="$METADATA/${SAMPLE}_rep${REP}_status.tsv"
LOAD="$METADATA/${SAMPLE}_rep${REP}_node_load.tsv"
[[ ! -e "$STATUS" && ! -e "$LOAD" ]] || { echo "Metadata exists; refusing to overwrite: $STATUS / $LOAD" >&2; exit 2; }

# Inputs are the same for both implementations.
UPSTREAM=/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome
UPRES=$UPSTREAM/${UPSTREAM_RESULTS:-results_cami_toy_human_gut}
READS=$UPRES/trimmed_dedup/paired_end/$SAMPLE/$SAMPLE
MAPSTAT=$UPRES/kma_panres/paired_end/$SAMPLE/$SAMPLE.mapstat
PANRES_PY=$UPSTREAM/prerequisites/manual_panres/v2.1.0/panres_genes.fa
PANRES_PERL=$UPSTREAM/prerequisites/db_panres/panres_genes.fa

for f in "${READS}_1.dedup.fastq" "${READS}_2.dedup.fastq" \
         "${READS}_singleton.dedup.fastq" "$MAPSTAT" "$PANRES_PY" "$PANRES_PERL"; do
    [[ -s "$f" ]] || { echo "Missing/empty input: $f" >&2; exit 2; }
done

# Fail before running anything if either output already exists.
for ARM in Perl-fixed15 A-scaffold; do
    OUT="$RUNS/cami/$BENCH_REP/$ARM/$SAMPLE"
    [[ ! -e "$OUT" ]] || { echo "Output exists; refusing to overwrite: $OUT" >&2; exit 2; }
done

printf 'sample\treplicate\tstrategy\tnode\tstart\tend\texit_code\n' > "$STATUS"
printf 'time\tnode\tload1\tload5\tother_jobs\n' > "$LOAD"

monitor_node() {
    while :; do
        read -r l1 l5 _ < /proc/loadavg
        # Includes this job; save all jobs so contention can be checked later.
        jobs=$(squeue -h -w "$NODE" -o '%i:%u:%C' 2>/dev/null | paste -sd, - || true)
        printf '%s\t%s\t%s\t%s\t%s\n' "$(date --iso-8601=seconds)" "$NODE" "$l1" "$l5" "$jobs" >> "$LOAD"
        sleep 30
    done
}
monitor_node &
SAMPLER=$!
trap 'kill "$SAMPLER" 2>/dev/null || true' EXIT

echo "Benchmark=$BENCH sample=$SAMPLE replicate=$REP node=$NODE job=$SLURM_JOB_ID"
echo "CPU allocation: ${SLURM_CPUS_PER_TASK:-unknown}; memory allocation: 32G"

# Reverse the order for replicate 2 to reduce systematic run-order effects.
if (( REP == 1 )); then
    ARMS=(Perl-fixed15 A-scaffold)
else
    ARMS=(A-scaffold Perl-fixed15)
fi

for ARM in "${ARMS[@]}"; do
    echo "Starting $ARM on $SAMPLE (rep$REP)"
    # Warm up the relevant input files before EACH timed method.
    cat "${READS}_1.dedup.fastq" "${READS}_2.dedup.fastq" \
        "${READS}_singleton.dedup.fastq" "$MAPSTAT" \
        "$PANRES_PY" "$PANRES_PERL" > /dev/null

    START=$(date --iso-8601=seconds)
    RC=0
    if [[ "$ARM" == Perl-fixed15 ]]; then
        SLURM_ARRAY_TASK_ID=0 bash "$REPO/slurm/cami_bench_perl.sbatch" \
            "$BENCH_REP" "$SAMPLE" || RC=$?
    else
        SLURM_ARRAY_TASK_ID=0 bash "$REPO/slurm/cami_bench_arm.sbatch" \
            "$BENCH_REP" A-scaffold "$SAMPLE" || RC=$?
    fi
    END=$(date --iso-8601=seconds)
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$SAMPLE" "$REP" "$ARM" "$NODE" "$START" "$END" "$RC" >> "$STATUS"
    echo "Finished $ARM exit=$RC"
    (( RC == 0 )) || exit "$RC"
done

echo "Both methods completed for $SAMPLE replicate $REP."
