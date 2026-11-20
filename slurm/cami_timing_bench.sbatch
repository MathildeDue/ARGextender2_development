#!/usr/bin/env bash
# Controlled runtime benchmark: the runs of ONE node (submitted by slurm/cami_timing_submit.sh, one job per
# node, pinned with --nodelist; the script writes runs/cami/<BENCH>/plan.tsv first). Works through the
# node's runs of plan.tsv in plan order, one at a time, through slurm/cami_timing_run.sbatch (run with bash:
# warm-up, node-load log, cami_bench_arm.sbatch unchanged). A failed run is recorded in status_<node>.tsv
# and the next one starts. Runs whose output folder exists are skipped (so a resubmission only does the
# missing ones; delete a failed run's folder first).
#
#SBATCH --job-name=argx_timing
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

USAGE="usage: sbatch --nodelist=NODE slurm/cami_timing_bench.sbatch BENCH NODE"
BENCH=${1:?$USAGE}
NODE=${2:?$USAGE}
[[ $(hostname) == "$NODE" ]] || { echo "error: running on $(hostname), plan node is $NODE" >&2; exit 2; }
PLAN=$RUNS/cami/$BENCH/plan.tsv
[[ -s $PLAN ]] || { echo "error: $PLAN missing" >&2; exit 2; }
LOGS=$RUNS/cami/$BENCH/logs
for _ in 1 2 3 4 5; do mkdir -p "$LOGS" 2>/dev/null && break; sleep 2; done
STATUS=$RUNS/cami/$BENCH/status_$NODE.tsv
[[ -e $STATUS ]] || printf 'order\treplicate\tstrategy\tsample\tstart\tend\texit\n' > "$STATUS"
echo "job $SLURM_JOB_ID on $NODE: $(awk -F'\t' -v n="$NODE" '$2 == n' "$PLAN" | wc -l) runs"

mapfile -t RUNLIST < <(awk -F'\t' -v n="$NODE" 'NR > 1 && $2 == n' "$PLAN")
for line in "${RUNLIST[@]}"; do
    IFS=$'\t' read -r order _ _ rep strategy sample <<< "$line"
    if [[ -e $RUNS/cami/$BENCH/rep$rep/$strategy/$sample ]]; then
        printf '%s\t%s\t%s\t%s\t\t\tskipped (exists)\n' "$order" "$rep" "$strategy" "$sample" >> "$STATUS"
        continue
    fi
    start=$(date --iso-8601=seconds)
    rc=0
    bash "$REPO/slurm/cami_timing_run.sbatch" "$BENCH/rep$rep" "$strategy" "$sample" \
        > "$LOGS/${NODE}_${order}_rep${rep}_${strategy}_${sample}.log" 2>&1 || rc=$?
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$order" "$rep" "$strategy" "$sample" "$start" \
        "$(date --iso-8601=seconds)" "$rc" >> "$STATUS"
    echo "run $order (rep$rep $strategy $sample) exit $rc"
done
echo "finished: $(date --iso-8601=seconds)"
