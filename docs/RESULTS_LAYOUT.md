# Results layout: `results/` holds the data, `runs/` is a compatibility view

Updated 2026-11-22. All run outputs are git-ignored and live on the HPC project file system only.

## Where the data is

On 2026-11-22 everything that used to be under `runs/` was moved (renamed, nothing copied, rerun or
deleted) according to [`restructure_mapping.tsv`](../restructure_mapping.tsv) (`old_path`, `new_path`,
`category`, `job_id`, `note`; move log `logs/restructure_2026-11-22_moves.log`):

| Path | Contents |
|---|---|
| `results/assemblies/<strategy>_<recruitment>/sample_N/` | one folder per CAMI Toy Gut run (final `.fasta`, `.gfa`, `.frag*.gz`, `arg_hits.tsv`, `run_manifest.json`, `time.txt`, work dir). `<recruitment>` = `align` (KMA mapping + alignment, the original) or `mapping-k25` (`kma -sasm`, k = 25: the "sasm-k25" arms). |
| `results/assemblies/excluded/` | the scaffold-based schedule T runs (superseded by D58) |
| `results/assemblies/provenance/` | code snapshots (`code_at_submission.{commit,patch}`) of whole benchmark folders |
| `results/evaluation/`, `results/flanks/`, `results/runtime/`, `results/tuning/`, `results/reports/` | evaluation tables, flank tables, runtime tables, parameter tests, early reports |
| `data/cami_truth/` | the frozen CAMI truth per sample |
| `development/` | synthetic-fixture milestones (m1–m3, msg, abc), CAMI pilot, evaluator validation, `dev/` analyses |
| `logs/slurm/` | Slurm `.out` files; `scratch/` temporary files |

**These are the real files. Edit, move or delete them only deliberately; the `runs/` view depends on
them.**

## `runs/`: the old paths, as symlinks

The job scripts (`slurm/config.sh`: `RUNS=$REPO/runs`), the evaluation scripts, every run manifest
(`work_dir`, output paths: absolute `.../ARGprofiler2/runs/...` paths) and the stored tables
(`benchmark` columns) use the old layout `runs/cami/<benchmark>/<arm>/sample_N`. So that they keep working
unchanged, `runs/` is rebuilt as a **compatibility view**: real folders holding only relative symlinks into
the locations above, one per `runs/` row of `restructure_mapping.tsv` (300 links, plus the
`runs/cami/truth -> ../../data/cami_truth` link kept from the restructure).

```bash
python3 slurm/make_runs_links.py create --dry-run   # plan only: collisions, missing targets, wrong links
python3 slurm/make_runs_links.py create             # creates what is missing; never overwrites; rerun-safe
python3 slurm/make_runs_links.py check              # every link exists and resolves to its mapped target
python3 slurm/make_runs_links.py undo --dry-run     # what undo would remove
python3 slurm/make_runs_links.py undo               # removes only links it created and that are unchanged
```

Every created folder and link is recorded in `logs/runs_links.tsv`. Links are per sample for assemblies,
because the old benchmarks `bench_182133` and `bench_toy_extra` (and `bench_sasm`, `bench_sasm_rest`) share
one folder under `results/assemblies/`.

Consequences:

- A run is reachable under two names. Tools that follow links (`du -L`, `find -L`, `rsync -L`) see it twice.
- Old scripts write **new** outputs into `runs/cami/<new folder>/`, which is then a real folder inside the
  view. After it is finished, move it into `results/` (keep the evaluation naming
  `results/evaluation/<type>/<what>_<strategies>_<samples>/`), add a row to `restructure_mapping.tsv`
  and run `make_runs_links.py create` to link the old path again.
- `runs/slurm -> ../logs/slurm`, so `#SBATCH --output=runs/slurm/...` keeps working.

Checked on 2026-11-22 after creating the view: all 301 links resolve; the recorded `work_dir`, output and
`arg_hits` paths of every manifest under `results/` and `development/` exist as written (all 215 CAMI
Python runs, incl. `seeds.fasta`); `cami_flank_lengths.discover` finds every run of the three stored
flank-length validation tables in the same benchmark; `cami_runtime_table.py` and `cami_timing_table.py`,
run through the old paths into a temporary folder, reproduce the stored `runtime_flanks*.tsv` and
`timing_table/*.tsv` byte for byte.

## Naming: folder under `results/` vs arm name in scripts and tables

| `results/` folder | arm / `strategy` in tables | old benchmark folder(s) under `runs/cami/` |
|---|---|---|
| `assemblies/A-scaffold_align` | `A-scaffold` | `bench_182133`, `bench_toy_extra` |
| `assemblies/A-scaffold_mapping-k25` | `A-scaffold-sasm-k25` | `bench_sasm_trusted` |
| `assemblies/A-graph_align` | `A-graph` | `bench_182133`, `bench_toy_extra` |
| `assemblies/A-graph-bandage_align` | `A-graph-bandage` | `bench_182133`, `bench_toy_extra` |
| `assemblies/A-graph-bandage_mapping-k25` | `A-graph-bandage-sasm-k25` | `bench_sasm_agraph` |
| `assemblies/B3-graph_align` | `B3-graph` | `bench_182133`, `bench_toy_extra` |
| `assemblies/B3-graph-bandage_align` | `B3-graph-bandage` | `bench_182133`, `bench_toy_extra` |
| `assemblies/B3-graph-bandage_mapping-k25` | `B3-graph-bandage-sasm-k25` | `bench_sasm`, `bench_sasm_rest` |
| `assemblies/B3-graph-bandage-trusted_mapping-k25` | `B3-graph-bandage-trusted-sasm-k25` | `cami_human_gut_trusted_contigs` |
| `assemblies/C_align` | `C` | `bench_182133`, `bench_toy_extra` |
| `assemblies/C_mapping-k25` | `C-sasm-k25` | `bench_sasm`, `bench_sasm_rest` |
| `assemblies/Perl-fixed15_align` | `Perl-fixed15` | `bench_182133`, `bench_toy_extra` |
| `assemblies/T-contigs_align` | `T-contigs` | `cami_human_gut_trusted_contigs` |
| `assemblies/T-contigs_mapping-k25` | `T-contigs-sasm-k25` | `cami_human_gut_trusted_contigs` |
| `assemblies/T-whole-contigs_align` | `T-whole-contigs` | `cami_human_gut_trusted_contigs` |
| `assemblies/T-whole-contigs_mapping-k25` | `T-whole-contigs-sasm-k25` | `cami_human_gut_trusted_contigs` |
| `assemblies/excluded/T-scaffold_align` | `T-scaffold` | `bench_182133`, `bench_toy_extra` |
| `assemblies/excluded/T-scaffold_mapping-k25` | `T-scaffold-sasm-k25` | `bench_sasm_trusted` |
| `assemblies/excluded/T-whole-scaffold_align` | `T-whole-scaffold` | `bench_182133`, `bench_toy_extra` |
| `assemblies/excluded/T-whole-scaffold_mapping-k25` | `T-whole-scaffold-sasm-k25` | `bench_sasm_trusted` |
| `assemblies/excluded/T1000-scaffold_align` | `T1000-scaffold` | `bench_182133`, `bench_toy_extra` |
| `tuning/mapping-k16_no_assembly/B3-graph-bandage_mapping-k16` | `B3-graph-bandage-sasm-k16` | `bench_sasm_k16` |
| `tuning/mapping-k16_no_assembly/C_mapping-k16` | `C-sasm-k16` | `bench_sasm_k16` |

Evaluation, flank, runtime and tuning folders: see `restructure_mapping.tsv` (e.g.
`runs/cami/paired_flanks_sasm4` = `results/flanks/paired_flanks/mapping-k25_4strategies`).

## Not fixed by the view: the upstream ARGprofiler inputs

The upstream Toy Gut results moved from `ARGprofiler_human_microbiome/results_cami_toy_human_gut/` back to
`.../results/` on 2026-11-19 (same files: the mapstat sha256 and FASTQ sizes match the manifests). That
directory belongs to the sibling pipeline checkout and is not changed from here. Hence:

- `cami_bench_arm.sbatch`, `cami_bench_bandage.sbatch`, `cami_bench_perl.sbatch`, `cami_timing_run.sbatch`,
  `cami_truth_annotate.sbatch` default to the old name: submit with `UPSTREAM_RESULTS=results`.
- `cami_evaluate.py` (read-recruitment metrics) reads the FASTQs from the paths recorded in the manifests,
  and `kma_sasm_test.py`'s fallback maps paths the wrong way; both fail until given a path fallback.
- Manifests record their inputs with sha256, so the files can be verified at the new location.
