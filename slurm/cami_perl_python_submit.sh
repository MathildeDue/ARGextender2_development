#!/usr/bin/env bash
# Submit one controller job per node (shared allocation; NOT --exclusive).
# Usage: bash slurm/cami_perl_python_submit.sh --check|--test-only|--submit
set -euo pipefail
MODE=${1:---check}
[[ "$MODE" == --check || "$MODE" == --test-only || "$MODE" == --submit ]] || { echo "Usage: $0 --check|--test-only|--submit" >&2; exit 2; }
REPO=$(git rev-parse --show-toplevel)
cd "$REPO"
BENCH=perl_vs_ascaffold_timing_20261125
ROOT="runs/cami/$BENCH"
[[ -f slurm/cami_perl_python_node.sbatch && -f slurm/cami_timing_perl_vs_ascaffold.sbatch ]] || { echo 'Missing benchmark scripts in slurm/' >&2; exit 2; }
[[ -s "$ROOT/metadata/sample_0_rep1_status.tsv" ]] || { echo 'Missing successful sample_0 rep1 status file' >&2; exit 2; }
# Verify sample_0/rep1 has a completed Perl/Python pair.
python3 - "$ROOT" <<'PY'
import pathlib, sys, csv
root=pathlib.Path(sys.argv[1]); status=root/'metadata/sample_0_rep1_status.tsv'
with status.open() as f: rows=list(csv.DictReader(f, delimiter='\t'))
assert len(rows)==2 and {r['strategy'] for r in rows}=={'Perl-fixed15','A-scaffold'} and all(r['exit_code']=='0' for r in rows), 'sample_0 rep1 status not successful'
for arm in ('Perl-fixed15','A-scaffold'):
    assert (root/'rep1'/arm/'sample_0'/'time.txt').is_file(), f'Missing completed {arm} time.txt'
PY
NODES=(poritrin quadra salusa rossak)
SAMPLES=(sample_0 sample_2 sample_3 sample_4 sample_6 sample_12 sample_15 sample_18)
TASKS=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15)
# Preflight: no stale metadata or output folders for remaining tasks.
for t in "${TASKS[@]}"; do
  s=${SAMPLES[$(( t / 2 ))]}; rep=$(( t % 2 + 1 ))
  for p in "$ROOT/metadata/${s}_rep${rep}_status.tsv" "$ROOT/metadata/${s}_rep${rep}_node_load.tsv" "$ROOT/rep$rep/Perl-fixed15/$s" "$ROOT/rep$rep/A-scaffold/$s"; do
    [[ ! -e "$p" ]] || { echo "Stale/partial result: $p" >&2; exit 2; }
  done
done
for node in "${NODES[@]}"; do
  [[ ! -e "$ROOT/controllers/${node}_status.tsv" ]] || { echo "Existing controller status on $node; refusing duplicate submission" >&2; exit 2; }
done
printf 'Node assignments (one controller per node; each pair runs sequentially):\n'
printf '  poritrin: sample_0 rep2; sample_2 rep1,rep2\n'
printf '  quadra:   sample_3 rep1,rep2; sample_4 rep1,rep2\n'
printf '  salusa:   sample_6 rep1,rep2; sample_12 rep1,rep2\n'
printf '  rossak:   sample_15 rep1,rep2; sample_18 rep1,rep2\n'
if [[ "$MODE" == --check ]]; then exit 0; fi
mkdir -p runs/slurm "$ROOT/controllers"
# Precreate shared parents to avoid concurrent mkdir races on the HPC filesystem.
for rep in 1 2; do
  for arm in Perl-fixed15 A-scaffold; do
    mkdir -p "$ROOT/rep$rep/$arm"
  done
done
if [[ "$MODE" == --test-only ]]; then
  for node in "${NODES[@]}"; do
    echo "=== $node ==="
    sbatch --test-only --nodelist="$node" slurm/cami_perl_python_node.sbatch "$node"
  done
  exit 0
fi
printf 'node\tjob_id\n' > "$ROOT/controllers/job_ids.tsv"
for node in "${NODES[@]}"; do
  jobid=$(sbatch --parsable --nodelist="$node" slurm/cami_perl_python_node.sbatch "$node")
  printf '%s\t%s\n' "$node" "$jobid" >> "$ROOT/controllers/job_ids.tsv"
  echo "Submitted $jobid to $node"
done
