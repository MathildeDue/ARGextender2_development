# Standardized ARG-associated flank lengths

This package provides a **read-only evaluation of existing final contig FASTA files**. It does not rerun SPAdes, read recruitment or ARGextender. It uses the exact `parse_sam` algorithm from the final ARGextender2's `argextender/flanks.py` and the KMA placement command documented in the final implementation.

**Definition:** all accepted ARG hits are retained, including multiple genes per contig. For each ARG, raw flank bp = upstream + downstream bases around its detected KMA alignment. Complete and partial hits are classified by `flanks.py`. Distinct ARG flanks may overlap and are intentionally counted more than once. This is *not* a count of unique sequence or true correct genomic context. `best_only_total_bp` is a secondary comparison to the pipeline's stopping metric.

## Before running

1. Copy `standardize_flanks.py` to a suitable location in the development repository. Leave the repositories' original run directories unchanged.
2. Build a tab-delimited `manifest.tsv` with `sample`, `strategy`, `contigs`, `seeds` columns. Provide **the final contig FASTA and original sample-specific `seeds.fasta` for each run**. Use absolute paths. The example file is a template, not valid paths.
3. Ensure KMA 1.6.18 is on `PATH` and the **final** ARGextender2 package is imported through `PYTHONPATH`. Use `--expected-package-root` to reject accidental import of the older same-named package.
4. Prefer first annotating one existing ARGextender2 pilot and checking equivalence against its original `arg_hits.tsv` before the development batch. The script will refuse to overwrite existing output directories.

## Example: validate a pilot first

```bash
export PYTHONPATH=/hpc/projects/2026/unseenbio/ARGextender/ARGextender2
export PATH=/hpc/projects/2026/unseenbio/ARGprofiler2-envs/argextender-dev/bin:$PATH
python -m pytest -q tests/test_summary.py
python standardize_flanks.py \
  --manifest pilot_manifest.tsv \
  --out results/evaluation/standard_flanks/pilot_check \
  --expected-package-root "$PYTHONPATH" \
  --compare /ABS/PATH/to/original_pilot.arg_hits.tsv
```

`pilot_manifest.tsv` must have exactly one row. Check `pilot_check.txt` for PASS. The pilot's `seeds` file must contain its original seed set. If SAM or pilot comparison fails, investigate before using the full dataset.

## Run all existing development assemblies

```bash
python standardize_flanks.py \
  --manifest dev_manifest.tsv \
  --out results/evaluation/standard_flanks/dev_all \
  --expected-package-root "$PYTHONPATH" \
  --threads 8
```

On HPC, wrap the command in an `sbatch` script using the local environment and resource policy. **No jobs have been submitted by this package.**

## Output

- `hits.tsv`: one row per accepted ARG hit, including ARG coordinates, KMA identity, seed coverage, classification, flank lengths and source paths.
- `summary.tsv`: per sample × strategy; all/complete/partial/best-only totals and counts.
- `summary_by_strategy.tsv`: sums across available samples; **sample counts may differ**, so prefer paired-sample comparisons.
- `work/`: KMA indexes and SAM placement output; useful for auditing.
- `commands.log`, `provenance.json`: commands, source paths and SHA256 checksums.

## Important caveats

- The same seed FASTA should be used for all strategies of a given sample. The implementation caches databases by seed-file SHA256.
- The reference KMA command matches what was reported from `Kma.place`. Confirm against the actual `argextender/kma.py` if KMA changes.
- Some historical Perl contigs were originally selected against full PanRes; standardized reannotation cannot undo that difference in the original selection algorithm.
- This code deliberately does **not** change `flank_total()`, the ARGextender stopping rule, or your existing correct-flank scorer.
- Partial hits are measured relative to **detected alignment boundaries**, which may not be the full biological gene boundaries.
- Pilot equivalence compares all 15 original fields, ignoring row order. If it fails, do not run the batch until the difference is understood.

## Build a development manifest automatically

For runs retaining their `*.argx_work/seeds.fasta`, use:

```bash
python build_manifest.py \
  --assemblies /hpc/projects/2026/unseenbio/ARGprofiler2/results/assemblies \
  --out dev_manifest.tsv
```

This scans only the known two-level layout (`results/assemblies/<strategy>/sample_N/`), not the entire shared results tree. It skips the `excluded` directory, and **refuses to write** if any detected run lacks an unambiguous seeds file. In particular, historical Perl runs without `seeds.fasta` must be added manually to the manifest using the sample's verified seed FASTA from another strategy. Check that the sample-specific seeds agree before adding these rows. If the builder stops, do not remove runs silently to make it pass.
