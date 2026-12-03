# ARGextender 2.0

ARGextender recovers the genomic context of antimicrobial resistance genes (ARGs) in short-read metagenomes by alternating KMA read recruitment and targeted assembly. ARGextender 2.0 is a Python redesign inside [ARGprofiler](https://github.com/genomicepidemiology/ARGprofiler) that compares assembly schedules (after every round, every N rounds, or only at the end) against the original Perl implementation as a baseline.

Status: **finished; kept as the development and benchmark record.** The final, minimal ARGextender (strategies `A-scaffold` and `B-graph`, mapping-only recruitment, KMA-based flank-growth stopping) lives in its own repository, [ARGextender2](https://github.com/MathildeDue/ARGextender2); its specification is [`docs/planning/14_final_version_spec.md`](docs/planning/14_final_version_spec.md). This repository holds the code, Slurm jobs, plans and reports that produced the benchmark results the final version is based on.

Where to read:

- Decisions and roadmap: [`docs/planning/02_development_plan.md`](docs/planning/02_development_plan.md) (single source of truth); evidence record: [`docs/planning/01_initial_investigation.md`](docs/planning/01_initial_investigation.md).
- Experiment plans, in order: `docs/planning/03`–`14` (evaluation spec, M3, strain-graph targets, schedules A/B/C, CAMI pilot and evaluation, seed selection, final version).
- Milestone and experiment reports: [`docs/reports/`](docs/reports/); an early overview (2026-11-04) is in [`docs/PROJECT_STATUS.md`](docs/PROJECT_STATUS.md).

The run outputs and the CAMI data are not part of the repository (see the layout below). Slurm scripts and some documents contain the absolute paths of the DTU HPC where the work was done.

## Layout

| Path | Contents |
|---|---|
| `src/argextender/` | Python package (`argextender` command) |
| `legacy/` | Unmodified vendored Perl baseline, its licence, provenance and checksums, and the run-time instrumentation patch; `legacy/corrected/` holds the separately named stopping-corrected comparator |
| `envs/` | The two pinned environment definitions and lock files |
| `slurm/` | Batch jobs for the legacy baseline, M1 integration and M2 runs |
| `tests/` | Unit and integration tests; `tests/fixtures/` holds the synthetic fixture generator and committed fixture #1 |
| `docs/planning/` | Planning documents |
| `docs/reports/` | Milestone reports |
| `docs/hpc/` | HPC environment and Slurm requirements |
| `results/`, `data/`, `development/`, `logs/`, `scratch/` | Run outputs (git-ignored, HPC only): **the actual data**. See [`docs/RESULTS_LAYOUT.md`](docs/RESULTS_LAYOUT.md) |
| `runs/` | Git-ignored **compatibility view**: the pre-2026-11-22 paths as symlinks into the folders above (`slurm/make_runs_links.py`), so scripts and manifests keep working |

## Setup

See [`envs/README.md`](envs/README.md) and, on the HPC, [`docs/hpc/README.md`](docs/hpc/README.md): all computation runs through Slurm. In short:

Two environments: `argextender-baseline` (KMA 1.4.9, SPAdes 3.15.5, Perl) for the original tool, and `argextender-dev` (KMA 1.6.18, SPAdes 3.15.5) for ARGextender 2.0.

```bash
micromamba create -f envs/argextender-baseline.yml      # linux-aarch64: see envs/README.md
micromamba create -f envs/argextender-dev.yml
micromamba run -n argextender-dev pip install --no-deps --no-build-isolation -e .
micromamba run -n argextender-dev pytest
```

## Running the legacy baseline

```bash
argextender legacy run --env-prefix $MAMBA_ROOT_PREFIX/envs/argextender-baseline \
  --iter 25 --threads 4 --db panres_genes.fa --reads-1 R1.fastq --reads-2 R2.fastq --singletons S.fastq \
  --out-prefix runs/sample1/sample1 [--instrumented]
```

This writes the four legacy outputs (`.fasta`, `.gfa`, `.frag.gz`, `.frag_raw.gz`) to the prefix, plus `<prefix>.run_manifest.json` (command, the environment used, each tool's path, version and checksum, input checksums, wall/CPU time, peak memory). Tools come only from `--env-prefix` and must match the expected versions (default KMA 1.4.9, SPAdes 3.15.5). With `--instrumented`, a patched copy of the script keeps every iteration's intermediates in the work directory and `<prefix>.rounds.tsv` summarises them. The vendored script itself is never modified.

## Licence

Apache-2.0, as ARGprofiler (full text in [`LICENSE`](LICENSE)). The vendored scripts are Apache-2.0 (see `legacy/SOURCE.md`); the fixture gene subset comes from PanRes (see `tests/fixtures/data/ATTRIBUTION.md`).
