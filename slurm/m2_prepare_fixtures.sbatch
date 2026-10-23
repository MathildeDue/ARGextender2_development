#!/usr/bin/env bash
# M2: generate the synthetic fixture suite (13 scenarios, tests/fixtures/suite.py)
# into runs/m2/fixtures, verify every file against
# tests/fixtures/suite_expected_sha256.json, and write the control-2 seed FASTA
# (the seed ARG only). The M2 baseline and KMA-control arrays read from here.
#
# Synthetic data only (~51 MB). Submit from the repository root:
#   mkdir -p runs/slurm && sbatch slurm/m2_prepare_fixtures.sbatch
#
#SBATCH --job-name=argx_m2_fixtures
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

FIXTURES=$RUNS/m2/fixtures
mkdir -p "$FIXTURES"
use_job_tmp "$RUNS/m2/prepare_$JOB_ID"
job_header | tee "$RUNS/m2/prepare_$JOB_ID/job_header.txt"
rm -f "$FIXTURES/VERIFIED"

python tests/fixtures/suite.py "$FIXTURES" --scenario "${M2_SCENARIOS[@]}"

# Independent check: hash every generated file here (decompressed content for
# .gz, as in suite.py) instead of trusting scenario.json, and require exactly
# the expected file set. Writes fixtures.sha256 (sha256sum format, raw bytes).
python - "$FIXTURES" tests/fixtures/suite_expected_sha256.json "${M2_SCENARIOS[@]}" <<'EOF'
import gzip, hashlib, json, sys
from pathlib import Path
root, expected = Path(sys.argv[1]), json.loads(Path(sys.argv[2]).read_text())
names = sys.argv[3:]
bad = []
if sorted(names) != sorted(expected):
    bad.append(f"scenario list differs from the expected checksums: {sorted(set(names) ^ set(expected))}")
raw = []
for name in names:
    d = root / name
    files = sorted(p.name for p in d.iterdir() if p.name != "scenario.json")
    if files != sorted(expected[name]):
        bad.append(f"{name}: file set {files} != expected {sorted(expected[name])}")
        continue
    mismatched = []
    for f in files:
        data = (d / f).read_bytes()
        content = gzip.decompress(data) if f.endswith(".gz") else data
        if hashlib.sha256(content).hexdigest() != expected[name][f]:
            mismatched.append(f)
        raw.append(f"{hashlib.sha256(data).hexdigest()}  {name}/{f}")
    recorded = json.loads((d / "scenario.json").read_text())["sha256"]
    if recorded != expected[name]:
        mismatched.append("scenario.json record")
    print(f"{name}: {len(files)} files, {'OK' if not mismatched else 'MISMATCH ' + ', '.join(mismatched)}")
    if mismatched:
        bad.append(name)
(root / "fixtures.sha256").write_text("\n".join(raw) + "\n")
for b in bad:
    print("FAIL:", b)
print(f"{len(names)} scenarios, {len(raw)} files checked: {'ALL OK' if not bad else 'FAILED'}")
sys.exit(1 if bad else 0)
EOF

python - "$M2_DB" "$M2_SEED" "$FIXTURES/seeds_$M2_SEED.fasta" <<'EOF'
import sys
from pathlib import Path
db, seed, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
records, keep = [], False
for line in db.read_text().splitlines():
    if line.startswith(">"):
        keep = line[1:].split()[0] == seed
    if keep:
        records.append(line)
if not records:
    sys.exit(f"{seed} not found in {db}")
out.write_text("\n".join(records) + "\n")
print(f"control-2 seed FASTA: {out}")
EOF

{
    echo "commit $(git -C "$REPO" rev-parse HEAD)"
    echo "date   $(date --iso-8601=seconds)"
    echo "job    $JOB_ID"
    sha256sum "$M2_DB" "$FIXTURES/seeds_$M2_SEED.fasta" "$FIXTURES/fixtures.sha256"
} > "$FIXTURES/VERIFIED"
cat "$FIXTURES/VERIFIED"
echo "fixtures verified in $FIXTURES"
