# M1 report: foundation and legacy baseline harness

2026-10-21 · Plan reference: `docs/planning/02_development_plan.md` §15

**Final status (2026-10-23): M1 complete.** All acceptance criteria are met on the HPC (Slurm job 179679; see the last section). The text below records the history.

**Result on the VM (2026-10-21): M1 is complete except for every acceptance criterion that needs SPAdes.** The development VM is **linux-aarch64**. SPAdes 3.15.5, the version the baseline uses, is not available for that platform and does not build there without source changes. The integration tests are written but skipped. A decision is needed (below).

## What was done

| Deliverable | Status | Where |
|---|---|---|
| Repository | Done. `git init` on branch `main`; **nothing committed yet** | project root |
| Packaging | `pyproject.toml` (`src/argextender`, CLI `argextender`), README, `.gitignore`, ruff/mypy/pytest config | root |
| Environment | micromamba 2.9.0 in `~/.local/bin`; env `argextender-dev` (2.3 GB) from `envs/argextender-dev.yml`; exact lock file `envs/argextender-dev.linux-aarch64.lock.txt` | `envs/` |
| KMA 1.4.9 | **Built from source** (bioconda has no aarch64 build of 1.4.9) by `envs/build_pinned_tools.sh`, source SHA-256 checked | env `bin/kma` |
| SPAdes 3.15.5 | **Not installed**: no aarch64 build, and the source build fails (see Issues) | — |
| Vendored baseline | Both `targetAsm.pl` files, unmodified and read-only, with `LICENSE` (Apache-2.0), `SOURCE.md` (repository, commit, SHA-256) and `checksums.sha256` | `legacy/` |
| Instrumentation patch | `legacy/patches/keep_intermediates.patch`: only **adds** lines (checked by a test). It copies each iteration's target, recruitment KMA output, read-ID list, selection KMA output, SPAdes scaffolds, graphs and log to `<output>.iters/iter_NNN/`. No command, control flow or output changes | `legacy/patches/` |
| Harness | `argextender legacy run`: verifies the script checksum, copies it (patched if `--instrumented`) into a fresh work directory, runs it under `/usr/bin/time -v` (as the pipeline does), copies the four outputs, writes `<prefix>.run_manifest.json`, and with `--instrumented` `<prefix>.rounds.tsv` | `src/argextender/legacy/` |
| Fixture #1 | Seeded generator; 30 kb replicon with `pan_27` (blaCTX-M-15) at 14,001–14,876 (+); 20-gene `panres2_filtered` subset (ARG + 19 decoys from other gene clusters); 3,000 error-free 2 × 150 bp pairs (insert 270 ± 20, 30×), 200 singletons, an empty singletons file, `truth.tsv`. 2.0 MB, committed | `tests/fixtures/` |

## Test results

`pytest`: **21 passed, 4 skipped** in 0.1 s. `ruff check`, `ruff format --check` and `mypy --strict` all pass.

| Acceptance criterion (02 §15) | Result |
|---|---|
| `pytest` passes: fixture determinism, truth coordinates, command construction, vendored checksums, missing-tool error | **Pass** |
| Human-microbiome script on fixture #1 produces the four files; ARG in ≥ 1 output contig | **Not run**: needs SPAdes (test written, skipped) |
| Instrumented outputs identical to unmodified outputs (`threads = 1`) | **Not run**: needs SPAdes (test written, skipped). The patch is shown to add lines only and to compile (`perl -c`) |
| Manifest complete; `rounds.tsv` one row per iteration | **Partly**: parsing is unit-tested on constructed snapshots; real run pending SPAdes |
| Empty-singletons run completes or failure documented | **Not run**: needs SPAdes |
| Suite < 5 minutes | Pass (0.1 s without integration tests; to be re-measured with them) |

**KMA smoke test (manual, outside the test suite).** The legacy recruitment command (`kma index -m 14`, then `kma -mem_mode -1t1 -mrc 0.25 -ID 50 -na -nc -ef -t 1`) on fixture #1 against the 20-gene subset recruited **218 reads, all assigned to `pan_27`**. That is close to the ~220 expected from the fixture's read density over the gene plus the 25% overlap rule; no decoy recruited a read.

## Issues needing decisions

### 1. SPAdes 3.15.5 on linux-aarch64 (blocks M1 integration, M2 and M3)

- bioconda's aarch64 builds start at **SPAdes 4.0.0** and **KMA 1.4.14**.
- Building 3.15.5 from source fails. Its bundled SSW, BWA and ConsensusCore libraries use x86-only SSE intrinsics (`emmintrin.h`, `xmmintrin.h`), and bundled LLVM code fails with the current GCC 15 (`uintptr_t` undeclared).

| Option | What it means | Assessment |
|---|---|---|
| **A. Run the baseline on an x86-64 machine** (recommended) | Bioconda `kma=1.4.9`, `spades=3.15.5`, exactly as the pipeline pins them. Python development continues on the VM; integration tests and baseline runs happen on x86-64 | Faithful baseline with no source changes. Needs access to an x86-64 Linux machine (Dune, if it is x86-64, or another VM) |
| B. Port SPAdes 3.15.5 to ARM | Replace the SSE headers with a translation layer (e.g. SIMDe or sse2neon) and add a missing `#include` | A **modified build** of the baseline assembler. Output would still need checking against an x86-64 build, so it does not remove the need for x86 access |
| C. Use SPAdes 4.x on ARM | Available from bioconda | Changes the baseline's assembler version. Not recommended for baseline comparisons |
| D. x86 emulation on the VM | qemu user-mode emulation | Needs `sudo` (binfmt) and is several times slower |

Whatever is chosen, **all benchmark runs should use one architecture**. KMA 1.4.9 built on ARM is expected to give the same results as the x86 build (plain C, no intrinsics), but this should be confirmed once on fixture data when an x86-64 build is available.

### 2. Questions

1. Which option above? If A: which x86-64 machine can be used, and what architecture is Dune?
2. May I make the initial git commit of the M1 files? Git is initialised, but nothing is committed, because commits need your go-ahead.

## Deviations from the M1 plan

- KMA built from source instead of installed from bioconda (aarch64). Build script and source checksums are in `envs/`.
- `cmake<4`, `patch`, `pip` and `setuptools` were added to the environment (needed for the source build, the instrumentation patch and the editable install).
- Peak memory is taken from `/usr/bin/time -v`, the same tool the pipeline uses for its `.bench` files.
- The integration tests use legacy `iter = 2` (at most 3 iterations) to keep the suite short; the pipeline uses 25.

## Follow-up (2026-10-21): proposal for an x86-64 test environment

Decided meanwhile: the pinned SPAdes 3.15.5 stays (D7, D41), and confidential data never leaves the HPC (D42). Everything SPAdes-dependent in M1–M4 uses synthetic data only, so the x86-64 environment for **development tests** does not have to be the HPC.

| Tier | Where | What runs there | What leaves the VM |
|---|---|---|---|
| 1. Development tests (recommended now) | **CI on x86-64 runners** of a private Git remote, e.g. a private GitHub repository with GitHub Actions (`ubuntu-latest` is x86-64) or a DTU GitLab instance with x86-64 runners | On every push: create the environment with bioconda `kma=1.4.9`, `spades=3.15.5`, run the full `pytest` suite including the integration tests, keep the test logs | The repository only: code, vendored public scripts, synthetic fixtures, the 20-gene public PanRes subset |
| 2. Real-data validation and benchmark (later, M-sg real-data check, M5) | **The authorised HPC** | Same pinned environment (later the container, M6); code fetched from the private remote; outputs stay on the HPC | Nothing confidential; summary tables only if you decide so |

**Why:** both tiers use the exact pinned bioconda builds, with no change to the baseline. CI gives an automatic x86-64 check of every change without moving any data.

**Needs from you:**
1. Which private remote and CI service is permitted (GitHub private repository, DTU GitLab, or none). I cannot create accounts; you would create the empty repository and give this VM push access (for example a deploy key).
2. The HPC's architecture (`uname -m`) and whether conda/bioconda environments are allowed there. Note that ARGprofiler's HPC rules load the module `kma/1.4.12a` while its conda env pins 1.4.9 (01 §0); baseline runs must use 1.4.9 explicitly.

**Fallback if no external remote is allowed:** transfer the repository to the HPC with `git bundle` and run the integration tests there by hand. This works, but every check needs a manual round trip.

**Not recommended:** patching SPAdes 3.15.5 for ARM (it modifies the baseline and still needs x86-64 validation), SPAdes 4.x (changes the pinned version), x86 emulation on the VM (needs `sudo`, slow).

## Update (2026-10-21): two environments

Per decisions D7 and D44 (plan v3.3), the single development environment was replaced by two:

- `argextender-baseline` (KMA 1.4.9 built from source on aarch64; Perl; SPAdes 3.15.5 on linux-64 only), used only by the legacy harness;
- `argextender-dev` (KMA 1.6.18 from bioconda; the Python tooling), recreated from scratch so that the earlier source-built KMA 1.4.9 is no longer in it.

The harness now requires `--env-prefix` (or `ARGEXTENDER_LEGACY_ENV`), takes `perl`, `kma` and `spades.py` only from that environment's `bin/`, checks their versions before running (default 1.4.9 / 3.15.5; `--expect-kma 1.6.18` for the KMA-version control) and records each executable's path, version and SHA-256 in the manifest (schema 2). Tests: 28 passed, 5 integration tests skipped (no SPAdes 3.15.5 on aarch64).

## Update (2026-10-23): HPC environment and the M1 integration job

Development moved to the HPC (x86-64; plan D14, D41; `docs/hpc/README.md`).

- **Environments:** `argextender-baseline` (KMA 1.4.9, SPAdes 3.15.5, Perl 5.44.0) and `argextender-dev` (KMA 1.6.18, SPAdes 3.15.5) created from bioconda under `/hpc/projects/2026/unseenbio/ARGprofiler2-envs` (outside git, own package cache), inside Slurm job 179661; exact lists in `envs/*.linux-64.lock.txt`. No version changed.
- **Harness fix:** the tool version check ran `spades.py` without its environment on PATH; conda's `spades.py` starts with `#!/usr/bin/env python` and the HPC has no system `python`, so the check would have rejected the pinned SPAdes. The check now puts the environment's `bin/` first on PATH, as the run already did (test added).
- **Manifest schema 3:** adds `host` (hostname, CPU model, CPUs available), `slurm` (job ID, array IDs, partition, nodes, CPUs, memory; null outside Slurm) and `source` (git commit, whether tracked files differ). Tests added; the integration test checks them too.
- **Tests** (unit only, in the interactive allocation): 91 passed, 5 skipped (the integration tests); ruff and mypy clean. `/tmp` on compute nodes is `noexec`, so pytest needs `--basetemp` under `runs/`.
- **M1 integration job** `slurm/m1_integration.sbatch`, prepared and validated with `sbatch --test-only`, **not submitted**: full pytest with both environments (fails on any skipped test or > 5 min), iter = 25 runs plain and instrumented on fixture #1, and `slurm/check_legacy_run.py` (four outputs, ARG in a contig, identical outputs, complete manifests, rounds.tsv rows).

The SPAdes-dependent acceptance criteria above remain open until that job has run.

## M1 integration job 179676 (2026-10-23)

Node `oldearth` (Intel Xeon E5-2683 v3), 2 CPUs / 8 GB requested, commit `0b7fdda` (clean tree); log `runs/slurm/argx_m1_integration_179676.out`, results `runs/m1/179676/`.

| Criterion | Result |
|---|---|
| pytest incl. the five integration tests | 95 passed, **1 failed** (empty singletons), 0 skipped; 48 s |
| Four outputs; ARG in ≥ 1 output contig | Pass (iter = 25 and iter = 2): all four files; `pan_27` in 1 of 1 output contigs |
| Instrumented = unmodified (`threads = 1`) | Pass: all four outputs byte-identical (iter = 25) |
| Manifest complete; `rounds.tsv` one row per iteration | Pass: 26 rows = 25 reported loop iterations + the first call |
| Resources | ~100 s wall, ~67 s CPU, ~44 MB peak RSS per iter = 25 run; job 4 min 15 s, peak 265 MB |

### Confirmed legacy limitation: empty singletons file

With KMA 1.4.9, the vendored `targetAsm.pl` **fails when the singletons FASTQ is empty**. KMA cannot read the 0-byte file (`Cannot determine format of file: …reads_singleton_empty.fastq`) and exits non-zero in the **first recruitment call** (`kma -i R1 R2 S … -mem_mode -1t1 -mrc 0.25 -ID 50 -na -nc -ef`), after the two `kma index` calls and before any assembly; the script stops with `Failed command:` and writes none of the four outputs (exit code 1).

This is behaviour of the original Perl ARGextender with KMA 1.4.9, not of the harness. It satisfies the acceptance criterion "completes, or its failure is documented as legacy behaviour". The baseline is not altered: the script stays unmodified, the harness does not drop the empty file, and the invocation is unchanged. The integration test now expects and verifies this failure (error message, stage, no SPAdes call, no outputs, manifest still written).

Consequence for real data: the ARGprofiler rule always passes the `_singleton.dedup.fastq` file, so a sample whose singletons file is empty would make the original ARGextender fail. Whether KMA 1.6.18 accepts an empty FASTQ is checked separately in M2 (`slurm/m2_empty_singletons.sbatch`), outside the strategy comparison.

The checker's "source tree clean" line now reports `clean` / `uncommitted changes` instead of the raw `dirty` flag (cosmetic).

## M1 rerun, job 179679 (2026-10-23): all acceptance criteria met

Node `oldearth` (Intel Xeon E5-2683 v3), 2 CPUs / 8 GB requested, commit `84bd4f7` (clean tree), argextender-baseline (KMA 1.4.9, SPAdes 3.15.5). Log `runs/slurm/argx_m1_integration_179679.out`; results `runs/m1/179679/` (`m1_checks.json`, `pytest.xml`, `m1_resources.tsv`, `m1_outputs.sha256`).

| Acceptance criterion (plan §15) | Result |
|---|---|
| `pytest` passes | **96 passed, 0 failed, 0 skipped**, incl. the five integration tests (four outputs and ARG, instrumented = plain, manifest + `rounds.tsv`, empty singletons, KMA 1.6.18 control) |
| Four outputs; ARG in ≥ 1 output contig | Pass: `.fasta`, `.gfa`, `.frag.gz`, `.frag_raw.gz` (iter = 2 in the tests, iter = 25 in the pipeline-like runs); `pan_27` in 1 of 1 output contigs |
| Instrumented = unmodified (`threads = 1`) | Pass: all four outputs byte-identical (iter = 25) |
| Manifest complete; `rounds.tsv` one row per iteration | Pass: all 57 checks of `check_legacy_run.py` (tools and versions from the named environment, checksums, resources, host, Slurm job, commit, clean tree); `rounds.tsv` 26 rows = 25 reported iterations + the first call |
| Empty-singletons run completes or failure documented | Pass: **documented legacy limitation** (above), verified by the test: KMA 1.4.9 format error in the first recruitment call, `Failed command`, no SPAdes call, no outputs |
| Suite < 5 minutes | Pass: 47 s |
| M1 report | this document |

**Reproducibility.** The four iter = 25 outputs of job 179679 are byte-identical to those of job 179676 (separate jobs on the same node type; `m1_outputs.sha256`), and within each job the instrumented and unmodified outputs are identical.

**Runtime and memory.** Per iter = 25 legacy run on fixture #1: about 100 s wall (99.0 s plain, 102.6 s instrumented), 66 s CPU, 43 MB peak RSS. pytest incl. integration tests: 48 s, 74 MB. Whole job: 4 min 15 s, peak 265 MB (Slurm `MaxRSS`) of 8 GB requested.

**Limitation carried forward.** With KMA 1.4.9 the original ARGextender fails on an empty singletons FASTQ; whether KMA 1.6.18 accepts it is a separate M2 check (`slurm/m2_empty_singletons.sbatch`).
