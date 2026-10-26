# HPC environment and Slurm requirements

Checked 2026-10-23 on the DTU genepi HPC (plan D41). The project moved here from the linux-aarch64 development VM because SPAdes 3.15.5, the pinned baseline assembler, has no aarch64 build.

## Rules

1. **All computation runs through Slurm.** Interactive allocations (`interactive` partition) only for environment setup, lightweight development and the unit tests, within the allocation's CPU, memory and time. KMA, SPAdes, Perl-baseline and benchmark runs are **batch jobs** from `slurm/`, submitted only after approval.
2. **Tools come only from the pinned project environments**, never from PATH or modules (below).
3. **Temporary and work files go under the project file system** (`runs/`, git-ignored), never `/tmp` on compute nodes.
4. **Commit before a batch job.** Every manifest records the git commit and whether tracked files had uncommitted changes; the M1 checks require a clean tree.
5. **Timings and memory are compared within one node type** (below).
6. **Synthetic data only** for development and testing (D15, D42). Real or benchmark data (e.g. CAMI) is not accessed or preprocessed by the development jobs; that needs its own approval.
7. The original pipeline checkout (`../ARGprofiler_human_microbiome`) is never modified.

## Machines

| | Login host `thopter` | Compute nodes |
|---|---|---|
| Architecture | x86_64, AMD EPYC-Milan | x86_64; CPU models differ per node (e.g. `atreides`: AMD EPYC 9965) |
| OS | Ubuntu 26.04.1 LTS, kernel 7.0.0, glibc 2.43 | same image |
| Use | editing, git, `sbatch` | everything that computes |

Slurm partitions: `standard` (default, 7 days), `interactive` (12 h), `exclusive` (1 day). Nodes:

| Nodes | CPUs | Memory |
|---|---|---|
| `oldearth`, `poritrin`, `quadra`, `rossak`, `salusa` | 56 | ~126 GB |
| `arrakis`, `fremen` | 128 | ~1.0 / ~0.75 TB |
| `dune` | 256 | ~2.3 TB |
| `atreides`, `harkonnen` | 768 | ~2.3 TB |

No node features are defined. The `slurm/` jobs use `--exclude=arrakis,atreides,dune,fremen,harkonnen` so that measured times and memory come from the 56-CPU node type; the manifest records host name and CPU model of every run. (A `sbatch --test-only` on 2026-10-23 estimated a late start even without the exclusion, so the exclusion is not the cause of queue delays; to be watched.)

## Storage

| Location | Notes |
|---|---|
| `/hpc/projects/2026/unseenbio/ARGprofiler2` | repository (NFS); run outputs in `runs/` (git-ignored) |
| `/hpc/projects/2026/unseenbio/ARGprofiler2-envs` | the pinned environments, their package cache and creation logs (outside git) |
| `/tmp` on compute nodes | **tmpfs (RAM-backed) and mounted `noexec`**: files there count against job memory (distorting peak-memory measurements) and executables there cannot run (pytest's fake-tool tests fail). Jobs set `TMPDIR` to their run directory; run pytest with `--basetemp` under `runs/` |
| `/scratch` | root-owned, not writable |

## Software

**Pinned project environments** (plan D7, D44), created 2026-10-23 with mamba 2.5.0 from `envs/*.yml`; exact package lists in `envs/*.linux-64.lock.txt`:

| Prefix | KMA | SPAdes | Perl | Python | Purpose |
|---|---|---|---|---|---|
| `…/ARGprofiler2-envs/argextender-baseline` | 1.4.9 (`he4a0461_2`) | 3.15.5 (`h5fb382e_3`) | 5.44.0 | 3.12.3 | the Perl baseline (legacy harness `--env-prefix`) |
| `…/ARGprofiler2-envs/argextender-dev` | 1.6.18 (`h118bc1c_0`) | 3.15.5 (`h5fb382e_3`) | 5.44.0 | 3.12.15 | the `argextender` package (editable install), tests, KMA-version control |

Created without touching shared locations: the default package cache is the shared `/hpc/opt/conda/pkgs`, so creation sets `CONDA_PKGS_DIRS` to the project's own cache (see `envs/README.md`).

**Not to be used** (present on PATH or as modules, but not the pinned builds): `kma` 1.6.13 (`/hpc/bin/kma`), modules `kma/1.4.12a`, `kma/1.6.10`–`1.6.13`; `/usr/bin/spades.py` 3.15.5 (system build, not bioconda's); system `perl` 5.40.1, `python3` 3.14. The legacy harness takes `perl`, `kma` and `spades.py` only from `--env-prefix` and checks their versions, so these cannot leak into a run. `minimap2` 2.27 is on PATH but is not yet pinned in `argextender-dev` (spec §7, D46).

**Two compatibility notes for SPAdes 3.15.5 here:**
- `spades.py` starts with `#!/usr/bin/env python` and the HPC has no system `python`, so it only runs with its environment's `bin/` first on PATH. The harness does this for the version check and for the run.
- SPAdes 3.15.5 imports `distutils`, which Python 3.12 removed; both environments provide it through setuptools' shim (checked). `spades.py --version` prints a harmless `SyntaxWarning` on stderr.

Network: bioconda and conda-forge are reachable from compute nodes.

## Slurm jobs (`slurm/`)

All scripts source `slurm/config.sh` (paths, environments, scenario list, `TMPDIR` rule, job header), are submitted **from the repository root**, write logs to `runs/slurm/` (create it first: Slurm does not) and results to `runs/<milestone>/<job id>/`.

| Script | What | Resources (provisional) |
|---|---|---|
| `m1_integration.sbatch` | M1 acceptance on fixture #1: full pytest incl. the integration tests; iter = 25 runs plain and instrumented; `check_legacy_run.py` (four outputs, ARG recovered, identical outputs, complete manifests) | 2 CPU, 8 GB, 1 h |
| `m2_prepare_fixtures.sbatch` | generate the 13 fixture scenarios into `runs/m2/fixtures`, verify checksums, write the control-2 seed FASTA | 1 CPU, 4 GB, 30 min |
| `m2_baseline.sbatch` | array 0–25: 13 scenarios × controls 1 (the 27-gene fixture database, not full PanRes) and 2 (`pan_27` only: oracle seed approximation, plan §10.5), KMA 1.4.9, instrumented, iter = 25 | per task 1 CPU, 4 GB, 1 h |
| `m2_kma_control.sbatch` | array 0–12: control 5, the same runs with KMA 1.6.18 | per task 1 CPU, 4 GB, 1 h |
| `m2_score.sbatch` | score M2 runs (final selected scaffolds vs truth; independent annotation against the 27-gene database for all controls; B13 provenance; per-iteration trajectory), evaluation spec §11 | 1 CPU, 4 GB, 1 h |
| `m2_stopfix.sbatch` | array 0–11: the stopping-corrected comparator on F2–F5 × (KMA 1.4.9 + 27-gene DB, KMA 1.6.18 + 27-gene DB, KMA 1.4.9 + `pan_27` only) | per task 1 CPU, 4 GB, 30 min |
| `m2_stopfix_analysis.sbatch` | compare each corrected run with the pilot run on the same inputs (iteration by iteration) and score all runs | 1 CPU, 4 GB, 1 h |
| `m3_parity.sbatch` | M3 parity: Python `compat` vs the corrected comparator (KMA 1.6.18, SPAdes 3.15.5), round by round; tasks 0–1 run both (F1, fixture #1), 2–5 Python only against the job-180690 comparator runs (F2–F5), 6–13 both (error, naming, paralog, decoy and coverage scenarios), 14 a real-tool kill-and-resume check on F1 | per task 1 CPU, 4 GB, 30 min |
| `msg_targets.sbatch` | M-sg: Python `--profile msg` on F1–F6 with strain-graph whole-component targets (tasks 0–5, the D48 default), strain-graph one-link (6–11) and final-graph whole-component (12–17), otherwise identical to the M3 controls | per task 1 CPU, 4 GB, 30 min |
| `msg_analysis.sbatch` | M-sg comparison with the M3 scaffold-only controls (`msg_compare.py`) | 1 CPU, 4 GB, 30 min |
| `m2_empty_singletons.sbatch` | targeted check, separate from the strategy comparison: does KMA 1.6.18 accept an empty singletons FASTQ (KMA alone, both versions; Perl script with 1.6.18) | 1 CPU, 4 GB, 1 h |

Every legacy run uses `threads = 1` (results comparable and deterministic; the pipeline uses 20). M1 (job 179676) measured ~100 s wall, ~67 s CPU and ~44 MB peak RSS per iter = 25 run on fixture #1 (job peak 265 MB); M2 starts at 1 CPU, 4 GB, 1 h per task and is lowered after representative scenarios are measured.

```bash
mkdir -p runs/slurm
sbatch slurm/m1_integration.sbatch                       # M1
prep=$(sbatch --parsable slurm/m2_prepare_fixtures.sbatch)
sbatch --dependency=afterok:$prep slurm/m2_baseline.sbatch
sbatch --dependency=afterok:$prep slurm/m2_kma_control.sbatch
```

Scoring the M2 runs with the evaluation module is a separate, light step (not yet scripted).

## Interactive work

```bash
srun -p interactive -c 2 --mem 8G -t 2:00:00 --pty bash   # example
export PATH=/hpc/projects/2026/unseenbio/ARGprofiler2-envs/argextender-dev/bin:$PATH
python -m pytest -p no:cacheprovider --basetemp=runs/dev/pytest    # unit tests; integration tests skip
```

The read-only check script `check_hpc_environment.sh` in this directory reproduces most of the facts above.
