#!/usr/bin/env bash
# M1 integration (plan §15): the legacy baseline on synthetic fixture #1.
#
#  0. Preflight: every executable resolves inside its pinned environment.
#  1. Full pytest suite with both pinned environments named, so the five
#     integration tests run (legacy iter = 2): four outputs, ARG recovered,
#     instrumented = plain, manifest + rounds.tsv, empty singletons file, and
#     the KMA 1.6.18 control. Fails if any test is skipped or the suite takes
#     longer than 5 minutes.
#  2. Pipeline-like runs with iter = 25 (ARGprofiler's value), threads = 1,
#     unmodified and instrumented.
#  3. slurm/check_legacy_run.py: four outputs, seed ARG in an output contig,
#     identical outputs (compressed files compared after decompression),
#     complete manifests, one rounds.tsv row per iteration.
#  4. Runtime and peak memory of every step (GNU time and the run manifests)
#     in m1_resources.tsv; output checksums in m1_outputs.sha256.
#
# Synthetic data only (tests/fixtures/data/fixture1, 3,000 pairs). Submit from
# the repository root, after committing (the manifest check requires a clean
# tree). Slurm does not create the log directory, so create it first:
#   mkdir -p runs/slurm && sbatch slurm/m1_integration.sbatch
#
#SBATCH --job-name=argx_m1_integration
#SBATCH --partition=standard
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

OUT=$RUNS/m1/$JOB_ID
mkdir -p "$OUT"
use_job_tmp "$OUT"
job_header | tee "$OUT/job_header.txt"

FX=tests/fixtures/data/fixture1
DB=tests/fixtures/data/panres2_filtered_subset20.fasta
TIME=/usr/bin/time
status=0

echo "== 0. preflight"
# No conda activation hooks exist in either environment, so putting bin/ first
# on PATH (slurm/config.sh) is equivalent to activating argextender-dev.
for tool in python argextender patch git; do
    path=$(command -v "$tool")
    echo "$tool: $path"
    [[ $path == "$DEV_ENV/bin/"* ]] || { echo "error: $tool is not from $DEV_ENV" >&2; exit 2; }
done
for prefix in "$BASELINE_ENV" "$DEV_ENV"; do
    for tool in perl kma spades.py; do
        [[ -x $prefix/bin/$tool ]] || { echo "error: $prefix/bin/$tool missing" >&2; exit 2; }
    done
    echo "$prefix: $("$prefix/bin/kma" -v 2>&1 | head -n1), $(PATH="$prefix/bin:$PATH" spades.py --version 2>/dev/null | head -n1)"
done
[[ -x $TIME ]] || { echo "error: $TIME (GNU time) missing" >&2; exit 2; }
python -c "import argextender, sys; print('argextender', argextender.__version__, 'from', argextender.__file__)"

echo "== 1. pytest (unit + integration tests)"
ARGEXTENDER_LEGACY_ENV=$BASELINE_ENV ARGEXTENDER_DEV_ENV=$DEV_ENV \
    "$TIME" -v -o "$OUT/pytest.time" \
    python -m pytest -p no:cacheprovider -rs --durations=10 \
    --basetemp="$OUT/pytest" --junitxml="$OUT/pytest.xml" || status=1
python - "$OUT/pytest.xml" <<'EOF' || status=1
import sys, xml.etree.ElementTree as ET
root = ET.parse(sys.argv[1]).getroot()
suite = root if root.tag == "testsuite" else root.find("testsuite")
n = {k: int(suite.get(k, 0)) for k in ("tests", "failures", "errors", "skipped")}
t = float(suite.get("time", 0))
print(f"pytest: {n}, {t:.1f} s")
ok = n["failures"] == n["errors"] == n["skipped"] == 0 and t < 300
print("pytest acceptance:", "PASS" if ok else "FAIL (no failures, no skipped tests, < 5 min required)")
sys.exit(0 if ok else 1)
EOF

echo "== 2. legacy runs, iter = $LEGACY_ITER, threads = 1"
for mode in plain instrumented; do
    flag=()
    [[ $mode == instrumented ]] && flag=(--instrumented)
    argextender legacy run --script human_microbiome --env-prefix "$BASELINE_ENV" \
        --expect-kma 1.4.9 --expect-spades 3.15.5 \
        --iter "$LEGACY_ITER" --threads 1 --db "$DB" \
        --reads-1 "$FX/reads_1.fastq" --reads-2 "$FX/reads_2.fastq" --singletons "$FX/reads_singleton.fastq" \
        --out-prefix "$OUT/iter$LEGACY_ITER/$mode/fixture1" "${flag[@]}" || status=1
done

echo "== 3. output and manifest checks"
python slurm/check_legacy_run.py \
    --plain "$OUT/iter$LEGACY_ITER/plain/fixture1" \
    --instrumented "$OUT/iter$LEGACY_ITER/instrumented/fixture1" \
    --db "$DB" --gene pan_27 --env-prefix "$BASELINE_ENV" \
    --expect-kma 1.4.9 --expect-spades 3.15.5 \
    --report "$OUT/m1_checks.json" || status=1

echo "== 4. runtime, peak memory and output checksums"
python - "$OUT" "$LEGACY_ITER" <<'EOF' || status=1
import json, re, sys
from pathlib import Path
out, it = Path(sys.argv[1]), sys.argv[2]

def gnu_time(path):
    text = path.read_text() if path.exists() else ""
    get = lambda pat: (m.group(1) if (m := re.search(pat, text)) else "")
    return get(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)"), get(r"Maximum resident set size \(kbytes\): (\d+)")

rows = [("step", "wall", "cpu_seconds", "peak_rss_mb")]
wall, rss = gnu_time(out / "pytest.time")
rows.append(("pytest (incl. integration tests)", wall, "", f"{int(rss) / 1024:.0f}" if rss else ""))
for mode in ("plain", "instrumented"):
    m = json.loads((out / f"iter{it}/{mode}/fixture1.run_manifest.json").read_text())
    r = m["resources"]
    rows.append((f"legacy iter={it} {mode}", f"{r['wall_seconds']:.1f} s", f"{r.get('cpu_seconds', '')}",
                 f"{r['peak_rss_kb'] / 1024:.0f}" if "peak_rss_kb" in r else ""))
(out / "m1_resources.tsv").write_text("".join("\t".join(map(str, row)) + "\n" for row in rows))
for row in rows:
    print("\t".join(map(str, row)))

with (out / "m1_outputs.sha256").open("w") as handle:
    for mode in ("plain", "instrumented"):
        m = json.loads((out / f"iter{it}/{mode}/fixture1.run_manifest.json").read_text())
        for suffix, rec in m["outputs"].items():
            handle.write(f"{rec['sha256'] if rec else '-'}  {mode}/fixture1{suffix}\n")
print((out / "m1_outputs.sha256").read_text(), end="")
EOF

echo "finished:  $(date --iso-8601=seconds); exit status $status; results in $OUT"
exit $status
