#!/usr/bin/env bash
# Controlled runtime benchmark of the four paired-flank strategies (2026-11-18).
#
# Design:
#   - 4 strategies x 8 Toy Gut samples, plus 2 extra replicates of 4 samples (one per node) = 64 runs;
#   - one commit for all runs (uncommitted diff saved as code_at_submission.patch);
#   - 4 nodes of the same speed (poritrin, quadra, rossak, salusa; oldearth is ~19% slower and left out);
#     each sample runs all its strategies and replicates on one node, so per-sample ratios carry no node effect;
#   - one Slurm job per node (slurm/cami_timing_bench.sbatch, 8 CPUs, 32 GB, pinned with --nodelist)
#     that runs that node's runs one at a time, in plan order;
#   - mixed order per node: block 1 = replicate 1 of both samples (8 runs, shuffled), block 2 and 3 =
#     replicates 2 and 3 of the replicated sample (4 runs each, shuffled); fixed random seed;
#   - normal shared jobs (8 CPUs, 32 GB, as all earlier runs); other users' jobs on the node are recorded
#     by cami_timing_run.sbatch in node_load/ so disturbed runs can be flagged.
# Outputs: runs/cami/<BENCH>/rep<N>/<strategy>/<sample>/ (as cami_bench_arm.sbatch), plan.tsv, job_ids.tsv,
# status_<node>.tsv (start, end, exit status per run), logs/.
#
#   slurm/cami_timing_submit.sh --test-only timing_bench   # sbatch --test-only, writes nothing
#   slurm/cami_timing_submit.sh --submit    timing_bench   # submits one job per node
set -euo pipefail

MODE=${1:?usage: $0 --test-only|--submit BENCH}
BENCH=${2:?usage: $0 --test-only|--submit BENCH}
[[ $MODE == --test-only || $MODE == --submit ]] || { echo "error: mode must be --test-only or --submit" >&2; exit 2; }
REPO=$(git rev-parse --show-toplevel)
cd "$REPO"
[[ -f legacy/checksums.sha256 ]] || { echo "error: not the ARGextender repository" >&2; exit 2; }
ROOT=runs/cami/$BENCH

STRATEGIES=(A-scaffold-sasm-k25 T-whole-contigs-sasm-k25 A-graph-bandage-sasm-k25 B3-graph-bandage-sasm-k25)
# node: replicated sample (3 runs per strategy), other sample (1 run per strategy);
# replicated samples cover small to large (sample_6, sample_15, sample_3, sample_18), pairs balance the load.
NODE_PLAN=(
    "salusa   sample_6  sample_12"
    "poritrin sample_15 sample_2"
    "quadra   sample_3  sample_4"
    "rossak   sample_18 sample_0"
)

PLAN=$(python3 - "${STRATEGIES[*]}" "${NODE_PLAN[@]}" <<'EOF'
import random, sys
strategies = sys.argv[1].split()
rng = random.Random(20261118)
print("order\tnode\tblock\treplicate\tstrategy\tsample")
for line in sys.argv[2:]:
    node, rep_sample, other = line.split()
    blocks = [[(1, s, x) for x in (rep_sample, other) for s in strategies],
              [(2, s, rep_sample) for s in strategies],
              [(3, s, rep_sample) for s in strategies]]
    order = 0
    for b, runs in enumerate(blocks, 1):
        rng.shuffle(runs)
        for rep, s, x in runs:
            order += 1
            print(f"{order}\t{node}\t{b}\t{rep}\t{s}\t{x}")
EOF
)
echo "$PLAN" | column -t
echo "runs: $(( $(echo "$PLAN" | wc -l) - 1 ))"

mapfile -t NODES < <(echo "$PLAN" | tail -n +2 | cut -f2 | awk '!seen[$0]++')
if [[ $MODE == --test-only ]]; then
    for node in "${NODES[@]}"; do
        printf '%-8s ' "$node"
        sbatch --test-only --nodelist="$node" slurm/cami_timing_bench.sbatch "$BENCH" "$node" 2>&1 | tail -1
    done
    exit 0
fi
[[ -e $ROOT ]] && { echo "error: $ROOT exists; refusing to overwrite" >&2; exit 2; }
mkdir -p "$ROOT"
echo "$PLAN" > "$ROOT/plan.tsv"
git rev-parse HEAD > "$ROOT/commit.txt"
git diff HEAD > "$ROOT/code_at_submission.patch"
git status --porcelain > "$ROOT/git_status.txt"
# Create every shared parent folder now, one at a time: jobs starting at the same second on several nodes
# otherwise race on them (uutils mkdir -p "Already exists"; poritrin's first run failed this way in the
# first submission). Each run then only creates its own <strategy>/<sample> leaf, which no other run shares.
mkdir -p "$ROOT/logs"
echo "$PLAN" | tail -n +2 | cut -f4,5 | sort -u | while IFS=$'\t' read -r rep strategy; do
    mkdir -p "$ROOT/rep$rep/$strategy" "$ROOT/rep$rep/node_load"
done
printf 'node\tjob_id\n' > "$ROOT/job_ids.tsv"
for node in "${NODES[@]}"; do
    id=$(sbatch --parsable --nodelist="$node" slurm/cami_timing_bench.sbatch "$BENCH" "$node")
    printf '%s\t%s\n' "$node" "$id" >> "$ROOT/job_ids.tsv"
    echo "submitted job $id on $node"
done
