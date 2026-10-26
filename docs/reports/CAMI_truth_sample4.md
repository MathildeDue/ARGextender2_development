# CAMI sample_4 ground truth: reference data, ARG placements and validation

2026-10-26 · Jobs 181219 (preparation, 11 min, 1 CPU) and 181228 (ARG annotation, 2 min, 8 CPU, 8 GB) · Plan `planning/10_CAMI_GSA_assessment.md` · Output `runs/cami/truth/sample_4/` (git-ignored; README and `MANIFEST.sha256` there). The CAMI raw directory and the ARGprofiler results were only read.

## Reference data

| Item | Value |
|---|---|
| Source archives | `coverages`, `sample_4_gsa`, `source_genomes`, `sample_4_reads` (.tar.gz); SHA-256 in `sources.tsv` |
| Microbial genomes | 291 genome files, 6,185 sequences, 787.5 Mbp; coverage known for all; 79 at ≥ 5× |
| GSA | 291 files, 401,418 contigs (+ 4 empty files; human `hASV1.0` excluded by decision) |
| Read origins | `reads_mapping.tsv.gz`, 33,285,864 reads over 292 genome IDs (1.4% human, kept and labelled) |
| Aligner | minimap2 2.28-r1209 in the new `argextender-eval` environment (lock file in `envs/`); KMA 1.6.18 and SPAdes 3.15.5 environments unchanged |
| PanRes | v2.1.0 `panres_genes.fa` (11,717 genes) with `PanGenes.tsv` clusters; seeds = sample_4's 104 detected references |

## ARG placements (complete PanRes → genomes; `annotation/loci.tsv`, `seeds.tsv`)

| | Loci |
|---|---|
| All PanRes loci | 2,056: 1,498 assigned, 117 ambiguous (two clusters within 1 pp), 441 unassigned (fragments, < 90% identity or < 90% gene coverage) |
| **Targets** (cluster of a detected seed) | 427 (380 assigned, 47 ambiguous) |
| **Recoverable targets** (genome ≥ 5×) | **188 in 20 genomes** (168 assigned, 20 ambiguous) |

**Seeds.**
- 52 of the 104 seeds have a recoverable target locus.
- 29 have targets only in genomes below 5×.
- 23 have no target locus: 12 have no PanRes locus in their cluster at all, and 11 only unassigned ones. These were detected from reads of divergent (< 90%) or fragmentary copies, and they stay reported.

**Identity of recoverable targets to their closest detected seed** (the D49 anchor question; 177 of 188 have a direct seed hit):
- ≥ 99%: 161;
- 97–99%: 10;
- **90–97%: 6 (3%)**.

So the provisional 0.97 anchor rule affects few targets in this sample.

**Shared sequence: most targets are not unique to one genome.**
- 153 of 188 recoverable targets have an identical gene copy elsewhere.
- 172 have a segment of ≥ 200 bp within 5 kb that occurs elsewhere at ≥ 99% identity:
  - 23 only in strains of the same species group (`ASVn.k`);
  - 40 only in other genomes;
  - 109 in both.
- The median shorter-side *unique* flank is 0 bp. Only 15 targets have 5 kb of unique flank on both sides.

These are labelled, never resolved to one genome (`identical_copies`, `unique_up/down_bp`, `shared_up/down` with genome and coordinates).

## Validation of the truth construction

| Check | Result |
|---|---|
| GSA coordinates against the genomes | **all 401,418 GSA contigs equal their source sequence at the header coordinates** (1-based, inclusive) |
| Annotation method on synthetic genomes with known ARG instances (`tests/test_cami_annotate.py`, the same code and minimap2 settings) | F1, F3, F4, F6: every instance found at its exact coordinates, strand and cluster. The 90% non-database homolog (F6) is found (identity 0.8995) and left unassigned. F2's repeat-shared flank is detected at exactly 300 bp from the gene, with the chromosome copy listed |
| minimap2 settings | the default secondary filter dropped the F6 homolog and the F2 repeat copies. Fixed with `-p 0.1 -N 1000` (genes) and `-p 0 -N 200` (flank windows), both covered by tests |
| Truth vs reads (GSA) | 187 of 188 recoverable targets lie inside one GSA interval. The exception, `ASV174.5` at 5.5×, spans a zero-coverage gap and is labelled |
| Truth vs upstream detection | consistent with the earlier exact-probe scan (87 seeds located, 60 in ≥ 5× genomes) and with 52 seeds having recoverable targets here. Seeds without targets are explained (above) |

**Not yet validated: the contig-scoring method itself (§ next steps).**

## Consequence for scoring

Because identical genes and contexts are common, scoring must work on **occurrence classes**, not single loci (spec §3.6.8):
- A scaffold's flank is correct if it continues colinearly with **any** occurrence in the class of loci sharing the gene and the flank sequence.
- It is credited once.
- It counts as a false join where it leaves every occurrence of the class.

Flank that is unique to one genome and flank shared across genomes are reported separately. The class and the ambiguity labels come from the frozen truth, never from the outputs.

## Remaining steps before the CAMI A/B/C comparison

1. **Contig scorer.** It places scaffolds on the 291 genomes with minimap2 (`-x asm5`, secondaries kept) and computes, per occurrence class and on genome coordinates:
   - correct flank per side (100 bp windows at ≥ 99%, 5 kb cap);
   - false joins;
   - context recovery;
   - GSA-represented flank as the upper bound.

   Ns are unscored. The fixture metrics (`evaluate_contigs`) are reused by feeding them the minimap2 placements.
2. **Scorer validation (before any A/B/C output is scored):**
   - Synthetic contigs cut from the truth with known answers: exact flanks of chosen lengths at unique and at shared loci; both orientations; contigs with substitutions and indels; truncated contigs; chimeras joining a flank to another genome at a known breakpoint; N-gaps.
   - The GSA contigs themselves, whose correct flank must equal min(GSA flank, 5 kb).
   - The scorer must reproduce every expected value exactly.
3. **Recruited-read evaluation.** Genome-level on/off-target from `reads_mapping.tsv.gz`. Positions (frontier, distance to the ARG) from minimap2 `-x sr` of the recruited reads only. Validated on a subset against the CAMI genome labels.
4. Then the approved-in-principle resource probe and the 4-arm pilot (both still need approval to submit).
