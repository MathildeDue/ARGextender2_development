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

python - "$FIXTURES" tests/fixtures/suite_expected_sha256.json "${M2_SCENARIOS[@]}" <<'EOF'
import json, sys
from pathlib import Path
root, expected = Path(sys.argv[1]), json.loads(Path(sys.argv[2]).read_text())
bad = []
for name in sys.argv[3:]:
    got = json.loads((root / name / "scenario.json").read_text())["sha256"]
    if got != expected[name]:
        bad.append(name)
    print(f"{name}: {'OK' if got == expected[name] else 'CHECKSUM MISMATCH'}")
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

{ git -C "$REPO" rev-parse HEAD; date --iso-8601=seconds; } > "$FIXTURES/VERIFIED"
echo "fixtures verified in $FIXTURES"
