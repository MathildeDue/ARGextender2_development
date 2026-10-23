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

## Platform notes (checked 2026-10-21, linux-64 builds confirmed 2026-10-23)

| Platform | KMA 1.4.9 | KMA 1.6.18 | SPAdes 3.15.5 |
|---|---|---|---|
| linux-64 (x86-64, the HPC) | bioconda | bioconda | bioconda |
| linux-aarch64 (the former development VM) | no bioconda build; built from source by `build_pinned_tools.sh` | bioconda | **not available**: no bioconda build, and the source does not compile (bundled SSW, BWA and ConsensusCore use x86 SSE intrinsics; bundled LLVM code fails with GCC 15) |

## Setup on the HPC (linux-64)

Created 2026-10-23 inside a Slurm allocation; HPC details in [`docs/hpc/README.md`](../docs/hpc/README.md). The environments live outside git under a project-owned prefix, and the package cache is redirected because conda's default cache is the shared `/hpc/opt/conda/pkgs`:

```bash
E=/hpc/projects/2026/unseenbio/ARGprofiler2-envs
export CONDA_PKGS_DIRS=$E/pkgs
mamba env create -y -p $E/argextender-baseline -f envs/argextender-baseline.yml
mamba env create -y -p $E/argextender-dev -f envs/argextender-dev.yml
mamba install -y -p $E/argextender-dev -c conda-forge -c bioconda --override-channels spades=3.15.5
$E/argextender-dev/bin/pip install --no-deps --no-build-isolation -e .
```

To reproduce the exact builds instead: `mamba create -y -p PREFIX --file envs/<env>.linux-64.lock.txt` (exported with `conda list --explicit --md5`; the dev lock does not include the editable `argextender` install).

Tests (inside a Slurm allocation; `/tmp` on compute nodes is `noexec`, hence `--basetemp`):

```bash
export PATH=$E/argextender-dev/bin:$PATH
ARGEXTENDER_LEGACY_ENV=$E/argextender-baseline ARGEXTENDER_DEV_ENV=$E/argextender-dev \
  python -m pytest -p no:cacheprovider --basetemp=runs/dev/pytest
```

The integration tests run SPAdes; run them through `slurm/m1_integration.sbatch`.

## Setup on the former development VM (linux-aarch64)

```bash
micromamba create -f envs/argextender-baseline.linux-aarch64.yml
micromamba run -n argextender-baseline bash envs/build_pinned_tools.sh [BUILD_DIR]   # KMA 1.4.9
micromamba create -f envs/argextender-dev.yml
micromamba run -n argextender-dev pip install --no-deps --no-build-isolation -e .
micromamba run -n argextender-dev pytest
```

`*.linux-aarch64.lock.txt` are the exact package lists of the two VM environments (`micromamba env export --explicit --md5`). The baseline lock does not include the source-built KMA 1.4.9. SPAdes cannot run there, so the integration tests are skipped.
