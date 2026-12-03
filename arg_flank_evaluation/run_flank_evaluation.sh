#!/bin/bash
#SBATCH --job-name=flank_eval
#SBATCH --output=flank_eval_%j.out
#SBATCH --error=flank_eval_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00

set -euo pipefail

cd /hpc/projects/2026/unseenbio/ARGprofiler2/arg_flank_evaluation

export PYTHONPATH=/hpc/projects/2026/unseenbio/ARGextender/ARGextender2

PYTHON=/hpc/projects/2026/unseenbio/ARGprofiler2-envs/argextender-dev/bin/python3
KMA=/hpc/projects/2026/unseenbio/ARGprofiler2-envs/pkgs/kma-1.6.18-h118bc1c_0/bin/kma

"$PYTHON" standardize_flanks.py \
  --manifest dev_manifest.tsv \
  --out dev_flank_evaluation \
  --expected-package-root "$PYTHONPATH" \
  --kma "$KMA" \
  --threads 8
