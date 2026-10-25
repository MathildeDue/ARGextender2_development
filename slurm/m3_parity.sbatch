#!/usr/bin/env bash
# M3 parity (P7, decided 2026-10-25): the Python compat workflow (`argextender run`)
# against the stopping-corrected Perl comparator, both with KMA 1.6.18 and SPAdes
# 3.15.5 from argextender-dev, iter / max rounds = 25, threads = 1, identical
# synthetic reads and databases. Compared round by round (slurm/m3_parity_compare.py).
#
# Array tasks:
#   0  F1_single_context (M2 fixture, 27-gene DB)  comparator + Python
#   1  fixture #1 (committed, 20-gene DB)          comparator + Python
#   2  F2_is_flanked_plasmid                       Python only; comparator run reused from job 180690 (s5)
#   3  F3_two_contexts                             Python only; reused from 180690
#   4  F4_near_identical_alleles                   Python only; reused from 180690
#   5  F5_ambiguous_overlapping_hits               Python only; reused from 180690
#
# Synthetic data only. Submit from the repository root (after approval):
#   mkdir -p runs/slurm && sbatch --array=0-1 slurm/m3_parity.sbatch     # F1 and fixture #1 first
#   sbatch --array=2-5 slurm/m3_parity.sbatch                           # then F2-F5
#
#SBATCH --job-name=argx_m3_parity
#SBATCH --partition=standard
#SBATCH --array=0-5
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%A_%a.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

STOPFIX_JOB=${ARGX_STOPFIX_JOB:-180690}
FIXTURES=$RUNS/m2/fixtures
TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
case $TASK in
    0) NAME=F1_single_context; READS=$FIXTURES/$NAME; DB=$M2_DB; PERL_PREFIX= ;;
    1) NAME=fixture1; READS=$REPO/tests/fixtures/data/fixture1; DB=$REPO/tests/fixtures/data/panres2_filtered_subset20.fasta; PERL_PREFIX= ;;
    2|3|4|5)
        NAMES=(F2_is_flanked_plasmid F3_two_contexts F4_near_identical_alleles F5_ambiguous_overlapping_hits)
        NAME=${NAMES[$((TASK - 2))]}; READS=$FIXTURES/$NAME; DB=$M2_DB
        PERL_PREFIX=$RUNS/m2/$STOPFIX_JOB/s5_stopfix_kma1.6.18_whole_db/$NAME/$NAME ;;
    *) echo "error: task $TASK out of range" >&2; exit 2 ;;
esac
[[ $TASK -le 1 || -f $FIXTURES/VERIFIED ]] || { echo "error: M2 fixtures missing" >&2; exit 2; }

OUT=$RUNS/m3/$JOB_ID/$NAME
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"
READ_ARGS=(--reads-1 "$READS/reads_1.fastq" --reads-2 "$READS/reads_2.fastq" --singletons "$READS/reads_singleton.fastq")

if [[ -z $PERL_PREFIX ]]; then
    echo "== corrected Perl comparator, KMA 1.6.18"
    PERL_PREFIX=$OUT/perl/$NAME
    argextender legacy run --script human_microbiome_stopfix --env-prefix "$DEV_ENV" \
        --expect-kma 1.6.18 --expect-spades 3.15.5 --iter "$LEGACY_ITER" --threads 1 --db "$DB" \
        "${READ_ARGS[@]}" --out-prefix "$PERL_PREFIX" --instrumented
fi
[[ -f $PERL_PREFIX.run_manifest.json ]] || { echo "error: no comparator run at $PERL_PREFIX" >&2; exit 2; }

echo "== Python compat, KMA 1.6.18"
argextender run --profile compat --schedule A --stop-rule legacy-corrected --max-rounds "$LEGACY_ITER" \
    --threads 1 --targets "$DB" "${READ_ARGS[@]}" --tool-prefix "$DEV_ENV" \
    --expect-kma 1.6.18 --expect-spades 3.15.5 --out-prefix "$OUT/python/$NAME"

echo "== parity"
status=0
python slurm/m3_parity_compare.py --perl "$PERL_PREFIX" --python "$OUT/python/$NAME" --report "$OUT/parity.json" || status=1

echo "== diagnostic: FASTQ inputs given to SPAdes (Perl rebuilt with the script's own extractFastqById)"
python slurm/m3_spades_inputs.py --perl "$PERL_PREFIX" --python "$OUT/python/$NAME" \
    --reads-1 "$READS/reads_1.fastq" --reads-2 "$READS/reads_2.fastq" --singletons "$READS/reads_singleton.fastq" \
    --perl-exe "$DEV_ENV/bin/perl" --out "$OUT/spades_inputs" || status=1
echo "finished:  $(date --iso-8601=seconds); exit status $status"
exit $status
