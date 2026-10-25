# Proposal: an indel-aware aligner for ARG annotation (minimap2)

2026-10-25 · Status: **proposal, not started** (decision deferred until before CAMI evaluation) · Plan references: P8, D46, §9; evaluation spec §7

## Why

`arg_hits.tsv` and the M2/M3 scoring currently use a small gapless aligner (k-mer seeded, best diagonal). It is exact on synthetic substitution-only data but not suited to real contigs:

- an insertion or deletion inside a gene ends the hit or lowers its identity, so genes can be missed, truncated or misclassified;
- one hit per (contig, reference): a second copy of a gene on one contig is not reported;
- identity is computed over the seeded stretch only.

For real biological data (CAMI, then ARGprofiler samples) the user prefers a **pinned, indel-aware aligner**, with **minimap2 the primary candidate** (already approved as the evaluation aligner, D46). The reporting criterion stays the established candidate-hit rule: **≥ 90% identity over ≥ 100 bp** (spec §3.1); complete at ≥ 90% seed coverage.

## What would change

One alignment backend for both uses, behind the existing interfaces: the `arg_hits.tsv` hits (contig vs seed references) and the evaluation of contigs against source genomes (spec §7). The gapless aligner stays for unit tests and as a cross-check on substitution-only cases. No change to recruitment, assembly or selection (selection stays KMA, D16).

## Validation cases (synthetic, generated deterministically)

PanRes genes from the fixture databases (e.g. `pan_27`, 876 bp; `pan_2`, 1,146 bp; several others of 600–1,500 bp), embedded in random flanks; known truth for every case (coordinates, strand, variant positions, expected identity and coverage, expected class).

| Group | Cases |
|---|---|
| Substitutions | 0, 0.5, 1, 2, 5, 9, 11% uniformly spread; clustered (blocks of 3) |
| Insertions | 1, 3, 10, 30 bp, at the gene's middle and 20 bp from each end; one vs three events |
| Deletions | as insertions |
| Combined | substitutions + indels near the 90% identity boundary (89–91%) |
| Partial genes | contig ends inside the gene at 50, 80, 95% coverage (5' and 3'); internal fragments of 300–600 bp |
| Orientation and copies | reverse strand; two copies on one contig (same and opposite strands); gene split by a scaffold gap (`N` run) |
| Alleles and homologs | `pan_27` vs `pan_81` (1 substitution) and the other `pan_27` alleles (87–99.9%): correct best hit; non-PanRes homolog at 90% and 85% |
| Negatives | random contigs, decoy genes of other clusters: no hit |

## Comparison and metrics

For each case and aligner (minimap2 with each candidate setting; the gapless aligner):

- found / not found against the truth (sensitivity, false hits);
- reference and query coordinates (difference from truth, bp), strand;
- identity as matches / alignment columns (indels count, spec §3.3) and seed coverage, difference from truth;
- class (`complete`, `partial-truncated`, `partial-internal`) agreement;
- best hit among alleles;
- run time per 1,000 contigs (indicative).

**Candidate settings** (starting points, spec §7): `-c --cs=long --secondary=yes -N 50`, with preset `-x asm5`, `asm10` and `asm20`. ARG genes are short (~0.6–1.5 kb) and the criterion goes down to 90% identity, beyond what `asm5` is designed for, so `asm10`/`asm20` and the minimizer settings (`-k`, `-w`) for short targets are part of the test, not assumed. Parameters are chosen once on these cases and then frozen; any change later needs a documented reason.

## Acceptance (proposal)

1. Every true hit at ≥ 90% identity over ≥ 100 bp is found; no hit on negatives.
2. Coordinates within ±2 bp of truth; identity within 0.5 percentage points; coverage within 1 percentage point.
3. Class agrees with truth for every case more than 1 percentage point away from a threshold; cases at the boundary are reported, not tuned.
4. Both copies on one contig reported; the correct allele is the best hit in the allele panel.
5. On substitution-only cases, minimap2 and the gapless aligner agree on found/not found and class.

## Steps (each needs approval)

1. Add minimap2 to `argextender-dev`, an **exact bioconda version pinned** and recorded in the lock file (the system `minimap2` 2.27 on the HPC is not used).
2. Case generator (`tests/fixtures/aligner_cases.py`) and comparison script; unit tests on a few cases.
3. One small Slurm job running all cases; report with the metrics above and a recommended setting.
4. Decision: adopt minimap2 for `arg_hits.tsv` and evaluation before CAMI evaluation, or keep the gapless aligner restricted to synthetic data.
