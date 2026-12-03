#!/bin/bash
#SBATCH --job-name=cami_flanks_pilot
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=flanks_pilot_%j.out
#SBATCH --error=flanks_pilot_%j.err
set -euo pipefail
cd /hpc/projects/2026/unseenbio/ARGprofiler2/arg_flank_evaluation
python3 flank_evaluation_unified/score_flank_placement.py \
  --hits dev_flank_evaluation/hits.tsv \
  --truth-root /hpc/projects/2026/unseenbio/ARGprofiler2/data/cami_truth \
  --sample sample_0 \
  --strategy A-scaffold_align \
  --strategy A-graph-bandage_align \
  --out flank_unified_sample0_pilot \
  --threads 8
