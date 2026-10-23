#!/usr/bin/env bash
# M2 targeted check: does KMA 1.6.18 accept an empty singletons FASTQ?
#
# Background (M1, job 179676): with KMA 1.4.9 the legacy script stops in its
# first recruitment call when the singletons file is empty ("Cannot determine
# format of file"). This job checks the same case with KMA 1.6.18. It is
# separate from the primary recruitment-strategy comparison and from the M2
# baseline arrays; its outcome is a finding, not a pass/fail criterion.
#
#  1. KMA alone (both versions): the legacy recruitment command on fixture #1
#     against the 20-gene subset, with R1 + R2 + the empty singletons file and,
#     as a reference, R1 + R2 only. Records exit code, the format error and the
#     recruited read IDs (.frag.gz column 7, first token, as targetAsm.pl does).
#  2. The vendored Perl script with KMA 1.6.18 (argextender-dev), unmodified,
#     iter = 25, threads = 1, on fixture #1 with the empty singletons file.
#     Records whether it completes and whether the seed ARG is recovered.
#
# Results: runs/m2/<job id>/empty_singletons/results.tsv. Synthetic data only.
# Submit from the repository root (after approval):
#   mkdir -p runs/slurm && sbatch slurm/m2_empty_singletons.sbatch
#
#SBATCH --job-name=argx_m2_empty_singletons
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

OUT=$RUNS/m2/$JOB_ID/empty_singletons
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"

FX=$REPO/tests/fixtures/data/fixture1
DB=$REPO/tests/fixtures/data/panres2_filtered_subset20.fasta
EMPTY=$FX/reads_singleton_empty.fastq
[[ ! -s $EMPTY ]] || { echo "error: $EMPTY is not empty" >&2; exit 2; }
RESULTS=$OUT/results.tsv
printf 'test\tkma_version\tinputs\texit_code\tformat_error\trecruited_reads\n' > "$RESULTS"

echo "== 1. KMA alone, legacy recruitment command"
for prefix in "$BASELINE_ENV" "$DEV_ENV"; do
    kma=$prefix/bin/kma
    version=$("$kma" -v 2>&1 | head -n1)
    dir=$OUT/kma_${version}
    mkdir -p "$dir"
    "$kma" index -i "$DB" -o "$dir/index" -m 14 > "$dir/index.log" 2>&1
    for inputs in with_empty r1_r2_only; do
        reads=("$FX/reads_1.fastq" "$FX/reads_2.fastq")
        [[ $inputs == with_empty ]] && reads+=("$EMPTY")
        log=$dir/$inputs.log
        rc=0
        (cd "$dir" && "$kma" -i "${reads[@]}" -o "$dir/$inputs" -tmp -t_db "$dir/index" \
            -mem_mode -1t1 -mrc 0.25 -ID 50 -na -nc -ef -t 1) > "$log" 2>&1 || rc=$?
        format_error=no
        grep -q 'Cannot determine format of file' "$log" && format_error=yes
        recruited=NA
        if [[ -s $dir/$inputs.frag.gz ]]; then
            recruited=$(gzip -dc "$dir/$inputs.frag.gz" | cut -f7 | cut -d' ' -f1 | sort -u | wc -l)
        fi
        printf 'kma_alone\t%s\t%s\t%s\t%s\t%s\n' "$version" "$inputs" "$rc" "$format_error" "$recruited" | tee -a "$RESULTS"
    done
done

echo "== 2. vendored Perl script with KMA 1.6.18, empty singletons"
rc=0
argextender legacy run --script human_microbiome --env-prefix "$DEV_ENV" \
    --expect-kma 1.6.18 --expect-spades 3.15.5 \
    --iter "$LEGACY_ITER" --threads 1 --db "$DB" \
    --reads-1 "$FX/reads_1.fastq" --reads-2 "$FX/reads_2.fastq" --singletons "$EMPTY" \
    --out-prefix "$OUT/perl_kma_1.6.18/fixture1" --instrumented || rc=$?
python - "$OUT/perl_kma_1.6.18/fixture1" "$DB" "$RESULTS" "$rc" <<'EOF'
import json, sys
from pathlib import Path
prefix, db, results, rc = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4]
m = json.loads(Path(f"{prefix}.run_manifest.json").read_text())
log = Path(m["log"]).read_text()
seqs, name = {}, None
for line in db.read_text().splitlines():
    if line.startswith(">"):
        name = line[1:].split()[0]; seqs[name] = []
    elif name:
        seqs[name].append(line.strip())
gene = "".join(seqs["pan_27"]).upper()
rc_gene = gene.translate(str.maketrans("ACGT", "TGCA"))[::-1]
fasta = Path(f"{prefix}.fasta")
recovered = fasta.is_file() and any(gene in s or rc_gene in s for s in
    ["".join(b.splitlines()[1:]).upper() for b in fasta.read_text().split(">")[1:]])
outputs = sum(v is not None for v in m["outputs"].values())
row = (f"perl_legacy\t{m['tools']['kma']['version_line']}\tr1_r2_empty_singletons\t{rc}\t"
       f"{'yes' if 'Cannot determine format of file' in log else 'no'}\t"
       f"outputs={outputs}/4;pan_27_recovered={'yes' if recovered else 'no'};"
       f"iterations={m['legacy_reported_iterations']};wall_s={m['resources']['wall_seconds']}")
with open(results, "a") as handle:
    handle.write(row + "\n")
print(row)
EOF

echo "== results"
column -t -s $'\t' "$RESULTS"
echo "finished:  $(date --iso-8601=seconds); results in $RESULTS"
