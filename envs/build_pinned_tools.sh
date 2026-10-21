#!/usr/bin/env bash
# Build the KMA and SPAdes versions pinned by ARGprofiler (env/argextender.yaml)
# from source and install them into the active conda environment.
#
# Needed on linux-aarch64, where bioconda has no builds of these versions.
# Usage (inside the activated argextender-dev environment):
#   bash envs/build_pinned_tools.sh [BUILD_DIR]
set -euo pipefail

KMA_VERSION=1.4.9
KMA_URL="https://bitbucket.org/genomicepidemiology/kma/get/${KMA_VERSION}.tar.gz"
KMA_SHA256=6434e6fcc23420edc29922baf289e4a6d923f31949c34d8efd2331f3bb5e8e8b

SPADES_VERSION=3.15.5
SPADES_URL="https://github.com/ablab/spades/releases/download/v${SPADES_VERSION}/SPAdes-${SPADES_VERSION}.tar.gz"
SPADES_SHA256=155c3640d571f2e7b19a05031d1fd0d19bd82df785d38870fb93bd241b12bbfa

: "${CONDA_PREFIX:?activate the argextender-dev environment first}"

# Use the environment's conda-forge toolchain (<triplet>-gcc etc.); CC, CXX
# and AR are not always set, e.g. under `micromamba run`.
host_gcc=$(ls "$CONDA_PREFIX"/bin/*-conda-linux-gnu-gcc 2>/dev/null | head -n 1 || true)
if [[ -n "$host_gcc" ]]; then
    triplet=$(basename "${host_gcc%-gcc}")
    export CC="${CC:-$CONDA_PREFIX/bin/${triplet}-gcc}"
    export CXX="${CXX:-$CONDA_PREFIX/bin/${triplet}-g++}"
    export AR="${AR:-$CONDA_PREFIX/bin/${triplet}-ar}"
    export RANLIB="${RANLIB:-$CONDA_PREFIX/bin/${triplet}-ranlib}"
fi

BUILD_DIR="${1:-${TMPDIR:-/tmp}/argextender-build}"
JOBS="${JOBS:-$(nproc)}"
mkdir -p "$BUILD_DIR"

fetch() {
    local url=$1 out=$2 sha=$3
    [[ -f "$out" ]] || curl -sfL -o "$out" "$url"
    # Bitbucket generates its tarballs on demand; if the checksum ever changes,
    # compare the extracted sources before accepting a new one.
    echo "${sha}  ${out}" | sha256sum -c -
}

# --- KMA ---------------------------------------------------------------------
if [[ "$(kma -v 2>/dev/null || true)" != *"${KMA_VERSION}"* ]]; then
    fetch "$KMA_URL" "$BUILD_DIR/kma-${KMA_VERSION}.tar.gz" "$KMA_SHA256"
    rm -rf "$BUILD_DIR/kma-${KMA_VERSION}"
    mkdir -p "$BUILD_DIR/kma-${KMA_VERSION}"
    tar -xzf "$BUILD_DIR/kma-${KMA_VERSION}.tar.gz" -C "$BUILD_DIR/kma-${KMA_VERSION}" --strip-components=1
    make -C "$BUILD_DIR/kma-${KMA_VERSION}" -j "$JOBS" \
        CC="${CC:-cc}" CFLAGS="-Wall -O3 -I${CONDA_PREFIX}/include" \
        LDFLAGS="-L${CONDA_PREFIX}/lib -Wl,-rpath,${CONDA_PREFIX}/lib" kma
    install -m 755 "$BUILD_DIR/kma-${KMA_VERSION}/kma" "$CONDA_PREFIX/bin/kma"
fi
kma -v

# --- SPAdes ------------------------------------------------------------------
if [[ "$(spades.py --version 2>/dev/null || true)" != *"v${SPADES_VERSION}"* ]]; then
    fetch "$SPADES_URL" "$BUILD_DIR/SPAdes-${SPADES_VERSION}.tar.gz" "$SPADES_SHA256"
    rm -rf "$BUILD_DIR/SPAdes-${SPADES_VERSION}"
    tar -xzf "$BUILD_DIR/SPAdes-${SPADES_VERSION}.tar.gz" -C "$BUILD_DIR"
    (
        cd "$BUILD_DIR/SPAdes-${SPADES_VERSION}"
        PREFIX="$CONDA_PREFIX/opt/spades-${SPADES_VERSION}" ./spades_compile.sh -j"$JOBS" \
            -DCMAKE_PREFIX_PATH="$CONDA_PREFIX"
    )
    for exe in "$CONDA_PREFIX/opt/spades-${SPADES_VERSION}/bin/"*; do
        ln -sf "$exe" "$CONDA_PREFIX/bin/$(basename "$exe")"
    done
fi
spades.py --version
