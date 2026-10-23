# shellcheck shell=bash disable=SC2034  # variables are used by the sourcing scripts
# Shared settings for the ARGextender 2.0 Slurm jobs. Sourced by every
# slurm/*.sbatch script; see slurm/README.md and docs/hpc/README.md.
#
# Jobs are submitted from the repository root (`sbatch slurm/<job>.sbatch`):
# Slurm runs a copy of the script from its spool directory, so the repository
# is located through SLURM_SUBMIT_DIR (or ARGX_REPO).

REPO=${ARGX_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}
if [[ ! -f "$REPO/legacy/checksums.sha256" ]]; then
    echo "error: $REPO is not the ARGextender repository; submit from the repository root or set ARGX_REPO" >&2
    exit 2
fi

# Pinned environments (plan D7, D44), outside git; created from envs/*.yml,
# exact package lists in envs/*.linux-64.lock.txt.
ENV_ROOT=${ARGX_ENV_ROOT:-/hpc/projects/2026/unseenbio/ARGprofiler2-envs}
BASELINE_ENV=$ENV_ROOT/argextender-baseline   # perl, KMA 1.4.9, SPAdes 3.15.5
DEV_ENV=$ENV_ROOT/argextender-dev             # Python package, KMA 1.6.18, SPAdes 3.15.5
for prefix in "$BASELINE_ENV" "$DEV_ENV"; do
    if [[ ! -x "$prefix/bin/kma" || ! -x "$prefix/bin/spades.py" ]]; then
        echo "error: environment $prefix is missing kma or spades.py" >&2
        exit 2
    fi
done

# The harness and checks run from argextender-dev. Its bin/ goes first on PATH
# for python, argextender and patch; the legacy harness still takes perl, kma
# and spades.py only from the environment named by --env-prefix.
export PATH="$DEV_ENV/bin:$PATH"

RUNS=$REPO/runs                       # git-ignored
JOB_ID=${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-local}}

# /tmp on the compute nodes is a RAM-backed tmpfs mounted noexec: temporary
# files there count against job memory and executables cannot run. Keep all
# temporary files in the job's run directory on the project file system.
use_job_tmp() {
    export TMPDIR="$1/tmp"
    mkdir -p "$TMPDIR"
}

# Record where and from what the job ran.
job_header() {
    echo "job:       ${SLURM_JOB_NAME:-local} ${SLURM_JOB_ID:-} array ${SLURM_ARRAY_JOB_ID:-}_${SLURM_ARRAY_TASK_ID:-}"
    echo "node:      $(hostname) [$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ //')]"
    echo "cpus/mem:  ${SLURM_CPUS_PER_TASK:-?} cpus, ${SLURM_MEM_PER_NODE:-?} MB"
    echo "commit:    $(git -C "$REPO" rev-parse HEAD)"
    local dirty
    dirty=$(git -C "$REPO" status --porcelain --untracked-files=no)
    echo "tree:      ${dirty:+DIRTY (uncommitted changes to tracked files)}${dirty:-clean}"
    echo "baseline:  $BASELINE_ENV"
    echo "dev:       $DEV_ENV"
    echo "started:   $(date --iso-8601=seconds)"
}

# The 13 M2 fixture scenarios (tests/fixtures/suite.py), in array-index order.
M2_SCENARIOS=(
    F1_single_context
    F2_is_flanked_plasmid
    F3_two_contexts
    F4_near_identical_alleles
    F5_ambiguous_overlapping_hits
    F6_homologs_and_paralogs
    F7_decoy
    F8_coverage_5x
    F8_coverage_15x
    F8_coverage_50x
    F1e_errors
    F1n_illumina_names
    F1n_sra_names
)
M2_DB=$REPO/tests/fixtures/data/panres2_filtered_subset_m2.fasta
# Control 2 on fixtures: oracle seed approximation (plan §10.5). The fixtures have no
# upstream ARG detection stage, so the known seed pan_27 alone stands in for the
# detected references; other ARGs (F4 pan_81, F5 pan_2) are not starting seeds.
M2_SEED=pan_27
LEGACY_ITER=25   # ARGprofiler's rule ARG_extender_paired_reads
