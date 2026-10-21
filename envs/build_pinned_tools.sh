#!/usr/bin/env bash
# Build KMA 1.4.9 (the version pinned by ARGprofiler's env/argextender.yaml)
# from source and install it into the active conda environment.
#
# Needed only for the baseline environment on linux-aarch64, where bioconda has
# no build of this version. On linux-64 use argextender-baseline.yml instead.
# SPAdes 3.15.5 is not built here: it does not compile on aarch64 (bundled
# libraries use x86 SSE intrinsics; see README.md).
#
# Usage (with the argextender-baseline environment):
#   micromamba run -n argextender-baseline bash envs/build_pinned_tools.sh [BUILD_DIR]
set -euo pipefail

KMA_VERSION=1.4.9
KMA_URL="https://bitbucket.org/genomicepidemiology/kma/get/${KMA_VERSION}.tar.gz"
KMA_SHA256=6434e6fcc23420edc29922baf289e4a6d923f31949c34d8efd2331f3bb5e8e8b

: "${CONDA_PREFIX:?activate the argextender-baseline environment first}"

# Use the environment's conda-forge toolchain (<triplet>-gcc etc.); CC and AR
# are not always set, e.g. under `micromamba run`.
host_gcc=$(ls "$CONDA_PREFIX"/bin/*-conda-linux-gnu-gcc 2>/dev/null | head -n 1 || true)
if [[ -n "$host_gcc" ]]; then
    triplet=$(basename "${host_gcc%-gcc}")
    export CC="${CC:-$CONDA_PREFIX/bin/${triplet}-gcc}"
    export AR="${AR:-$CONDA_PREFIX/bin/${triplet}-ar}"
fi

BUILD_DIR="${1:-${TMPDIR:-/tmp}/argextender-build}"
JOBS="${JOBS:-$(nproc)}"
mkdir -p "$BUILD_DIR"

if [[ "$("$CONDA_PREFIX/bin/kma" -v 2>/dev/null || true)" != *"${KMA_VERSION}"* ]]; then
    archive="$BUILD_DIR/kma-${KMA_VERSION}.tar.gz"
    [[ -f "$archive" ]] || curl -sfL -o "$archive" "$KMA_URL"
    # Bitbucket generates its tarballs on demand; if the checksum ever changes,
    # compare the extracted sources before accepting a new one.
    echo "${KMA_SHA256}  ${archive}" | sha256sum -c -
    src="$BUILD_DIR/kma-${KMA_VERSION}"
    rm -rf "$src"
    mkdir -p "$src"
    tar -xzf "$archive" -C "$src" --strip-components=1
    make -C "$src" -j "$JOBS" \
        CC="${CC:-cc}" CFLAGS="-Wall -O3 -I${CONDA_PREFIX}/include" \
        LDFLAGS="-L${CONDA_PREFIX}/lib -Wl,-rpath,${CONDA_PREFIX}/lib" kma
    install -m 755 "$src/kma" "$CONDA_PREFIX/bin/kma"
fi
"$CONDA_PREFIX/bin/kma" -v
