# Environment

`argextender-dev.yml` defines the development environment (Python 3.12, Perl, git, patch, test tools and a C/C++ toolchain). KMA and SPAdes are pinned to the versions in ARGprofiler's `env/argextender.yaml`: **KMA 1.4.9** and **SPAdes 3.15.5**.

## Platform notes (checked 2026-10-21)

| Platform | KMA 1.4.9 | SPAdes 3.15.5 |
|---|---|---|
| linux-64 (x86-64) | bioconda | bioconda |
| linux-aarch64 (the current development VM) | **no bioconda build**; built from source by `build_pinned_tools.sh` (works) | **no bioconda build; does not build from source**: bundled SSW, BWA and ConsensusCore use x86-only SSE intrinsics (`emmintrin.h`, `xmmintrin.h`), and bundled LLVM code fails with GCC 15 (`uintptr_t` undeclared) |

bioconda's linux-aarch64 builds start at KMA 1.4.14 and SPAdes 4.0.0.

## Setup on the development VM (linux-aarch64)

```bash
micromamba create -f envs/argextender-dev.yml
micromamba run -n argextender-dev bash envs/build_pinned_tools.sh [BUILD_DIR]   # installs KMA 1.4.9; the SPAdes step fails (see above)
micromamba run -n argextender-dev pip install --no-deps --no-build-isolation -e .
```

`argextender-dev.linux-aarch64.lock.txt` is the exact package list of the environment (`micromamba env export --explicit --md5`). It does not include KMA and SPAdes, which are built separately.

## Setup on linux-64

Create the environment from `argextender-dev.yml`, then add the pinned tools from bioconda instead of building them:

```bash
micromamba install -n argextender-dev -c conda-forge -c bioconda kma=1.4.9 spades=3.15.5
```
