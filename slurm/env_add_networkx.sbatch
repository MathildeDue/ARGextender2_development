#!/usr/bin/env bash
# Adds networkx (pinned) to the project-owned argextender-dev environment, for the networkx-based graph
# selection (argextender.graph.graph_selection). Nothing else may change: a dry run is checked first and
# the job stops if any package other than networkx would be installed, updated or removed. KMA and
# SPAdes versions are checked before and after. The package cache is the project cache, never the
# shared /hpc/opt/conda/pkgs. Writes the new explicit lock to runs/env/ (copy it to envs/ after review).
#   sbatch slurm/env_add_networkx.sbatch
#
#SBATCH --job-name=argx_env_networkx
#SBATCH --partition=standard
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --exclude=arrakis,atreides,dune,fremen,harkonnen
#SBATCH --output=runs/slurm/%x_%j.out

set -euo pipefail
source "${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}/slurm/config.sh"
cd "$REPO"

SPEC="networkx=3.4.2"
export CONDA_PKGS_DIRS=$ENV_ROOT/pkgs
OUT=$RUNS/env
mkdir -p "$OUT"
job_header
versions() { "$DEV_ENV/bin/kma" -v 2>&1 | head -n 1; "$DEV_ENV/bin/spades.py" --version 2>&1 | head -n 1; }
before=$(versions)
echo "before: $before"

/hpc/opt/conda/condabin/mamba install -y --dry-run --json -p "$DEV_ENV" -c conda-forge --override-channels \
    "$SPEC" > "$OUT/networkx_dryrun.json"
"$DEV_ENV/bin/python" - "$OUT/networkx_dryrun.json" <<'EOF'
import json, sys
d = json.load(open(sys.argv[1]))
act = d.get("actions", {})
link = sorted(p["name"] for p in act.get("LINK", []))
unlink = sorted(p["name"] for p in act.get("UNLINK", []))
print("would link:", link, "unlink:", unlink)
if link != ["networkx"] or unlink:
    sys.exit("error: the install would change more than networkx; nothing installed")
EOF

/hpc/opt/conda/condabin/mamba install -y -p "$DEV_ENV" -c conda-forge --override-channels "$SPEC"
after=$(versions)
echo "after:  $after"
[[ "$before" == "$after" ]] || { echo "error: KMA/SPAdes versions changed" >&2; exit 1; }
"$DEV_ENV/bin/python" -c "import networkx; print('networkx', networkx.__version__)"
/hpc/opt/conda/condabin/conda list --explicit --md5 -p "$DEV_ENV" > "$OUT/argextender-dev.linux-64.lock.txt"
echo "finished:  $(date --iso-8601=seconds)"
