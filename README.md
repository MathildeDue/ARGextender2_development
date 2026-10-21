# ARGextender 2.0

ARGextender recovers the genomic context of antimicrobial resistance genes (ARGs) in short-read metagenomes by alternating KMA read recruitment and targeted assembly. ARGextender 2.0 is a Python redesign inside [ARGprofiler](https://github.com/genomicepidemiology/ARGprofiler) that compares assembly schedules (after every round, every N rounds, or only at the end) against the original Perl implementation as a baseline.

Status: **milestone M1** (foundation and legacy baseline harness). No new algorithm is implemented yet. The plan is in [`docs/planning/02_development_plan.md`](docs/planning/02_development_plan.md); the evidence record is [`docs/planning/01_initial_investigation.md`](docs/planning/01_initial_investigation.md).

## Layout

| Path | Contents |
|---|---|
| `src/argextender/` | Python package (`argextender` command) |
| `legacy/` | Unmodified vendored Perl baseline, its licence, provenance and checksums, and the run-time instrumentation patch |
| `envs/` | Pinned development environment and build script for KMA/SPAdes |
| `tests/` | Unit and integration tests; `tests/fixtures/` holds the synthetic fixture generator and committed fixture #1 |
| `docs/planning/` | Planning documents |

## Setup

See [`envs/README.md`](envs/README.md). In short:

```bash
micromamba create -f envs/argextender-dev.yml
micromamba run -n argextender-dev bash envs/build_pinned_tools.sh   # KMA 1.4.9 (+ SPAdes 3.15.5 where it builds)
micromamba run -n argextender-dev pip install --no-deps --no-build-isolation -e .
micromamba run -n argextender-dev pytest
```

## Running the legacy baseline

```bash
argextender legacy run --iter 25 --threads 4 \
  --db panres_genes.fa --reads-1 R1.fastq --reads-2 R2.fastq --singletons S.fastq \
  --out-prefix runs/sample1/sample1 [--instrumented]
```

This writes the four legacy outputs (`.fasta`, `.gfa`, `.frag.gz`, `.frag_raw.gz`) to the prefix, plus `<prefix>.run_manifest.json` (command, tool versions, checksums, wall/CPU time, peak memory). With `--instrumented`, a patched copy of the script keeps every iteration's intermediates in the work directory and `<prefix>.rounds.tsv` summarises them. The vendored script itself is never modified.

## Licence

Apache-2.0, as ARGprofiler. The vendored scripts are Apache-2.0 (see `legacy/SOURCE.md`); the fixture gene subset comes from PanRes (see `tests/fixtures/data/ATTRIBUTION.md`).
