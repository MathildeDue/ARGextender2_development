#!/usr/bin/env bash
# Read-only check of an HPC system for ARGextender 2.0 testing (plan D41).
#
# It installs nothing, writes nothing except its own report, and touches no
# data: it only prints system information, lists modules and software, and
# asks the conda solver (dry run) whether the pinned tools could be installed.
#
# Usage on a login node (light commands only):
#   bash check_hpc_environment.sh > hpc_check_report.txt 2>&1
# Then review the report before sharing it; it may contain host or path names.
set -u

section() { printf '\n===== %s =====\n' "$1"; }
have() { command -v "$1" >/dev/null 2>&1; }

section "Architecture and OS"
uname -m
uname -sr
[ -r /etc/os-release ] && grep -E '^(NAME|VERSION)=' /etc/os-release
ldd --version 2>&1 | head -n 1            # glibc version (bioconda needs >= 2.17; SPAdes 4.x binaries >= 2.28)
lscpu 2>/dev/null | grep -E '^(Model name|CPU\(s\)|Flags)' | cut -c1-200   # x86-64 SSE flags matter for SPAdes 3.15.5

section "Resources on this node (login nodes are usually smaller than compute nodes)"
nproc
free -g 2>/dev/null | head -n 2
df -h "$HOME" 2>/dev/null | tail -n 1
have quota && quota -s 2>/dev/null | tail -n 3

section "Scheduler"
for s in sbatch qsub bsub; do have "$s" && echo "$s: $(command -v "$s")"; done
have sinfo && sinfo -s 2>/dev/null | head -n 10
have qstat && qstat -Q 2>/dev/null | head -n 10

section "Environment modules"
if have module || type module >/dev/null 2>&1; then
    module --version 2>&1 | head -n 2
    # ARGprofiler's HPC rules load modules named "tools", "kma/1.4.12a" and similar
    for name in kma spades perl python miniconda anaconda mamba micromamba apptainer singularity tools; do
        module -t avail "$name" 2>&1 | grep -v -E '^\s*$|:$' | head -n 20
    done
else
    echo "no module command"
fi

section "Tools already on PATH"
for t in kma spades.py perl python3 conda mamba micromamba apptainer singularity docker podman git; do
    if have "$t"; then
        case "$t" in
            kma) v=$(kma -v 2>&1 | head -n 1) ;;
            spades.py) v=$(spades.py --version 2>&1 | head -n 1) ;;
            perl) v=$(perl -e 'print $^V') ;;
            *) v=$("$t" --version 2>&1 | head -n 1) ;;
        esac
        echo "$t: $(command -v "$t")  [$v]"
    else
        echo "$t: not found"
    fi
done

section "Network access to conda channels (needed to install from bioconda)"
for url in https://conda.anaconda.org/bioconda/linux-64/repodata.json https://conda.anaconda.org/conda-forge/noarch/repodata.json; do
    code=$(curl -s -o /dev/null -w '%{http_code}' --max-time 15 -r 0-0 "$url" 2>/dev/null || echo "curl failed")
    echo "$url -> $code"
done

section "Could the pinned tools be installed? (solver dry run; installs nothing)"
solver=""
for s in micromamba mamba conda; do have "$s" && { solver=$s; break; }; done
if [ -n "$solver" ]; then
    echo "using $solver"
    for spec in "kma=1.4.9" "kma=1.6.18" "spades=3.15.5" "kma=1.4.9 spades=3.15.5 perl" "kma=1.6.18 spades=3.15.5 perl python=3.12"; do
        echo "--- $spec"
        # shellcheck disable=SC2086
        "$solver" create --dry-run -y -n argextender-hpc-check -c conda-forge -c bioconda $spec 2>&1 | grep -E -i 'kma|spades|error|conflict|nothing provides|could not' | head -n 8
    done
else
    echo "no conda/mamba/micromamba on PATH (check the module list above, or a user-space micromamba install)"
fi

section "Container runtimes (for the later M6 containerisation)"
have apptainer && apptainer --version
have singularity && singularity --version
have docker && docker --version 2>&1 | head -n 1

section "Done"
echo "No files other than this report were written."
