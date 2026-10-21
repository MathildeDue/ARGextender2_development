# Environments

Two separate environments with exact version pins (plan D7, D44). Versions are bumped only deliberately, with the reason recorded in the plan.

| Environment | Purpose | KMA | SPAdes | Files |
|---|---|---|---|---|
| `argextender-baseline` | Historical baseline: the vendored Perl ARGextender, run by `argextender legacy run` | **1.4.9** (ARGprofiler's pin) | **3.15.5** | `argextender-baseline.yml` (linux-64), `argextender-baseline.linux-aarch64.yml` |
| `argextender-dev` | ARGextender 2.0 Python implementation, V1, the A/B/C comparison, tests and tooling | **1.6.18** (bioconda) | **3.15.5** (the approved version; a newer one only after review, D43) | `argextender-dev.yml` |

The legacy harness never takes tools from `PATH`: `--env-prefix` (or `ARGEXTENDER_LEGACY_ENV`) names the environment, `perl`, `kma` and `spades.py` must be in its `bin/`, and their versions must match `--expect-kma` / `--expect-spades` (default 1.4.9 / 3.15.5). The manifest records each executable's path, version and SHA-256.

Controls (plan §10.5):

- **Implementation parity:** Perl and Python with the same KMA (1.6.18) and matched settings.
- **KMA version effect:** Perl with 1.4.9 vs Perl with 1.6.18 on identical inputs: `argextender legacy run --env-prefix <argextender-dev prefix> --expect-kma 1.6.18 …`.

## Platform notes (checked 2026-10-21)

| Platform | KMA 1.4.9 | KMA 1.6.18 | SPAdes 3.15.5 |
|---|---|---|---|
| linux-64 (x86-64) | bioconda | bioconda | bioconda |
| linux-aarch64 (the development VM) | no bioconda build; built from source by `build_pinned_tools.sh` | bioconda | **not available**: no bioconda build, and the source does not compile (bundled SSW, BWA and ConsensusCore use x86 SSE intrinsics; bundled LLVM code fails with GCC 15) |

So on the VM neither environment can run SPAdes; integration tests that need it are skipped and run on x86-64 (plan D41).

## Setup on linux-64

```bash
micromamba create -f envs/argextender-baseline.yml
micromamba create -f envs/argextender-dev.yml
micromamba install -n argextender-dev -c conda-forge -c bioconda spades=3.15.5
micromamba run -n argextender-dev pip install --no-deps --no-build-isolation -e .
ARGEXTENDER_LEGACY_ENV=$MAMBA_ROOT_PREFIX/envs/argextender-baseline \
ARGEXTENDER_DEV_ENV=$MAMBA_ROOT_PREFIX/envs/argextender-dev \
  micromamba run -n argextender-dev pytest
```

## Setup on the development VM (linux-aarch64)

```bash
micromamba create -f envs/argextender-baseline.linux-aarch64.yml
micromamba run -n argextender-baseline bash envs/build_pinned_tools.sh [BUILD_DIR]   # KMA 1.4.9
micromamba create -f envs/argextender-dev.yml
micromamba run -n argextender-dev pip install --no-deps --no-build-isolation -e .
micromamba run -n argextender-dev pytest
```

`*.linux-aarch64.lock.txt` are the exact package lists of the two VM environments (`micromamba env export --explicit --md5`). The baseline lock does not include the source-built KMA 1.4.9.
