#!/bin/bash
#SBATCH --job-name=flank_eval
#SBATCH --array=0-7
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=flank_eval_%A_%a.out
#SBATCH --error=flank_eval_%A_%a.err

set -euo pipefail

cd /hpc/projects/2026/unseenbio/ARGprofiler2/arg_flank_evaluation

SAMPLES=(0 2 3 4 6 12 15 18)
SAMPLE="sample_${SAMPLES[$SLURM_ARRAY_TASK_ID]}"

python3 score_flank_placement.py \
  --hits dev_flank_evaluation/hits.tsv \
  --truth-root /hpc/projects/2026/unseenbio/ARGprofiler2/data/cami_truth \
  --sample "$SAMPLE" \
  --out "correct_flank_all_strategies/$SAMPLE" \
  --threads 8
