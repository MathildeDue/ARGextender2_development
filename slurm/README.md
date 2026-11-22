# Slurm jobs

Batch jobs for reproducible KMA, SPAdes, Perl-baseline and benchmark runs. Requirements, machines and the job list: [`docs/hpc/README.md`](../docs/hpc/README.md).

| File | Purpose |
|---|---|
| `config.sh` | shared settings sourced by every job |
| `m1_integration.sbatch` | M1 acceptance on fixture #1 |
| `check_legacy_run.py` | output and manifest checks used by the M1 job |
| `m2_prepare_fixtures.sbatch` | M2 fixture suite into `runs/m2/fixtures` |
| `m2_baseline.sbatch` | M2 controls 1 and 2 (KMA 1.4.9) |
| `m2_kma_control.sbatch` | M2 control 5 (KMA 1.6.18) |
| `m2_score.sbatch`, `m2_score.py` | M2 scoring against the fixtures' truth (evaluation spec §11) |
| `m2_stopfix.sbatch` | validation of the stopping-corrected comparator on F2–F5 (KMA 1.4.9 / 1.6.18) |
| `m2_stopfix_analysis.sbatch`, `m2_stopfix_compare.py` | corrected vs historical runs, iteration by iteration, plus scoring |
| `m3_parity.sbatch`, `m3_parity_compare.py` | M3 parity of Python `compat` with the corrected comparator, round by round |
| `msg_targets.sbatch`, `msg_analysis.sbatch`, `msg_compare.py` | M-sg graph-target experiment and its comparison with the scaffold control |
| `msg_kma_detection.py` | M-sg: KMA-based ARG-segment detection against synthetic truth |
| `m2_empty_singletons.sbatch` | M2 targeted check: empty singletons FASTQ with KMA 1.4.9 vs 1.6.18 |
| `make_runs_links.py` | rebuilds `runs/` as symlinks into `results/`, `data/`, `development/`, `logs/`, `scratch/` from `restructure_mapping.tsv` (create / check / undo, `--dry-run`; [`docs/RESULTS_LAYOUT.md`](../docs/RESULTS_LAYOUT.md)) |

Submit from the repository root, after committing and after approval: `mkdir -p runs/slurm && sbatch slurm/<job>.sbatch`.

Since 2026-11-22 `runs/` is a compatibility view (symlinks; the data is under `results/` etc.): run
`python3 slurm/make_runs_links.py check` first. CAMI jobs that read the upstream ARGprofiler results need
`UPSTREAM_RESULTS=results` (the upstream folder was renamed on 2026-11-19; see `docs/RESULTS_LAYOUT.md`).
