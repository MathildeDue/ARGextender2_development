#!/bin/bash
#SBATCH --job-name=termination_eval
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/termination_eval_%j.out
#SBATCH --error=logs/termination_eval_%j.err

set -euo pipefail

BASE=/hpc/projects/2026/unseenbio

REPO="$BASE/ARGprofiler2"
FINAL="$BASE/ARGextender/ARGextender2"
E="$BASE/ARGprofiler2-envs"

export PATH="$E/argextender-dev/bin:$E/argextender-eval/bin:$PATH"

export PYTHONPATH="$FINAL"

cd "$REPO"

EVAL="$REPO/arg_flank_evaluation"
OUT="$EVAL/termination_evaluation"
TRUTH="$REPO/data/cami_truth"

THREADS="$SLURM_CPUS_PER_TASK"

# ==========================================
# Verify environment
# ==========================================

echo "=== Environment ==="

which python
which kma
which minimap2

python -c "import argextender.flanks as f; print(f.__file__)"

# ==========================================
# Standardized KMA annotation
# ==========================================

echo "=== Standardized annotation ==="

python "$EVAL/standardize_flanks.py" \
    --manifest "$OUT/manifest.tsv" \
    --out "$OUT/standardized" \
    --threads "$THREADS" \
    --expected-package-root "$FINAL"

# ==========================================
# Score correct flank recovery
# ==========================================

echo "=== Flank placement scoring ==="

python "$EVAL/score_flank_placement.py" \
    --hits "$OUT/standardized/hits.tsv" \
    --truth-root "$TRUTH" \
    --out "$OUT/scored" \
    --threads "$THREADS"

echo "=== Evaluation completed ==="
