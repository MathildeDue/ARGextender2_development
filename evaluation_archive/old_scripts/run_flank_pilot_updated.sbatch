#!/bin/bash
#SBATCH --job-name=flank_pilot
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=flank_pilot_%j.out
#SBATCH --error=flank_pilot_%j.err

set -euo pipefail

cd /hpc/projects/2026/unseenbio/ARGprofiler2/arg_flank_evaluation

python3 score_flank_placement.py \
  --hits dev_flank_evaluation/hits.tsv \
  --truth-root /hpc/projects/2026/unseenbio/ARGprofiler2/data/cami_truth \
  --sample sample_0 \
  --strategy A-scaffold_align \
  --strategy A-graph-bandage_align \
  --out correct_flank_pilot_updated \
  --threads 8
