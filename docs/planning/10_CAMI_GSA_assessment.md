# Can the CAMI gold-standard assemblies (GSA) score ARGextender's contigs?

2026-10-26 · Read-only inspection of `/hpc/projects/2026/unseenbio/CAMI_benchmark/toy_human_gut/raw`. Only archive listings, FASTA headers, small metadata tables and in-memory scans streamed from the archives were used. Nothing was extracted, written or modified there. Sample_4 in detail; the other four samples by listing.

## 1. GSA files available

`sample_{0,2,3,4,6}_gsa.tar.gz` (119–153 MB each) hold **one gzipped FASTA per genome in the sample** and **no mapping table**.

| Sample | GSA files | = genomes in `coverage_S.tsv` |
|---|---|---|
| sample_0 | 311 | 311 |
| sample_2 | 324 | 324 |
| sample_3 | 331 | 331 |
| sample_4 | 296 | 296 |
| sample_6 | 383 | 383 |

Files are named by CAMI genome ID (`sample4_ASV213.6`, …). Prefixes: `ASV` (bacterial genomes; `.k` = strain k of an ASV), `pASV` (plasmids), `vASV`/`hvASV` (likely viral), `fASV` (likely fungal), and one `hASV` (likely human). The pooled `gsa_pooled_mapping.tsv.gz` was not downloaded (`cami_download.list` lists it; `selected_downloads.list` does not).

## 2. GSA contigs link to source genomes and coordinates — yes

- **Coordinates are in the headers.** Every GSA contig header carries its source sequence and interval, e.g. `NZ_AP027639.1_from_103_to_4359_total_4257` (plasmids prefixed with a copy digit, `0NZ_CP173062.2_…`).
- **The GSA is the set of read-covered intervals** of each source sequence. Contigs break where read coverage is zero (e.g. `…to_4359` then `from_4369…`).
- **The accessions resolve to genomes.** They match FASTA headers in `source_genomes.tar.gz`: 2,078 genome files, 65,571 sequences, 10.25 Gbp (all CAMI toy genomes).
  - For sample_4, **292 of 296 GSA files link to exactly one genome file**, with no ambiguous or unlinked contig, and all 292 are in `coverage_4.tsv`. The other 4 GSA files are probably empty (≈ 45 bytes).
  - This gives genome ↔ GSA ↔ coverage without the pooled mapping.

**Completeness vs coverage** (sample_4, GSA bp / genome bp):

| Genome coverage | Genomes | Median | Range |
|---|---|---|---|
| ≥ 20× | 24 | 1.000 | 0.997–1.000 |
| 5–20× | 55 | 0.998 | 0.959–1.000 |
| 1–5× | 74 | 0.870 | 0.588–0.985 |
| < 1× | 143 | 0.076 | 0.000–0.589 |

For the genomes that can hold scorable targets (≥ 5×, spec §3.5) the GSA is almost the whole genome. Below 5× it is fragmentary: 654 k contigs in total, median contig length ~260 bp in low-coverage files.

## 3. Can the detected ARGs be located in the GSA? — mostly; an aligner is still needed

This was an in-memory check with exact 31-mer probes: 5 per gene, both strands, over all 654 k GSA contigs of sample_4. Exact probes find only near-identical copies, so these are lower bounds.

| Sample_4's 104 detected references | |
|---|---|
| any probe found | 103 |
| located (≥ 3 colinear probes on one GSA contig) | 87 |
| … in a genome at ≥ 5× / 1–5× / < 1× | 60 / 25 / 2 |
| … whole gene inside one GSA contig (all 5 probes) | 49 |
| … of those, GSA flank ≥ 500 / 1,000 / 5,000 bp on **both** sides | 45 / 41 / 33 (median shorter side 28.8 kb) |
| located in more than one genome | 22 (2–5 genomes) |

The 38 located genes with only 3–4 probes are either split across GSA contigs or diverged from the PanRes reference. Exact probes cannot tell which. The 16 found but not located are diverged copies or fragments. **Accurate placement, with identity, coverage, indels and boundaries, needs a real aligner** (minimap2, as approved for evaluation, D46). The pinned KMA 1.6.18 is a possible stand-in for locating genes, but it is not designed for long-template coordinates.

## 4. Does fragmentation or ambiguity limit flank scoring?

- **Fragmentation: small for scorable targets, large otherwise.** At ≥ 5× the GSA covers ≥ 96% of the genome, and most located genes have kilobases of GSA flank. Below 5× the GSA (and any assembler) breaks every few hundred bp, but those targets are not recoverable by the spec (< 5×) and are reported separately.
- **The GSA's own breaks are not a limit if coordinates are used.** A GSA break is a zero-coverage gap in the source. An ARGextender contig cannot truly span it, except as a SPAdes scaffold with an N-gap or as a false join. Scoring therefore places contigs on **source-genome coordinates**. A scaffold continuing past a GSA break is correct only if it resumes colinearly at the next interval of the same accession. Ns are unscored.
- **Scoring against GSA contigs alone would cut correct flanks at every GSA break.** That is why the source sequence, not the individual GSA contig, should be the alignment reference.
- **Ambiguity is real and must use the spec's rules.**
  - 22 of 87 located references occur in 2–5 genomes (strains `ASVn.k` of one ASV, or shared mobile elements).
  - A contig matching several genomes is credited once, with a fixed tie rule (§3.6.8).
  - Loci whose best two PanRes clusters are within 1 percentage point are ambiguous (§3.6.7).
  - Identical contexts across strains make "which strain" unresolvable, but the flank is still correct for any of them, and the scorer credits it once.
  - Repeats within one genome are not collapsed in the GSA (it is per genome), so in-genome ambiguity only arises when a contig aligns equally well to two loci. Such a contig is flagged.

## 5. Are source genomes or read mappings needed?

| Use | GSA alone | Also needed | Why |
|---|---|---|---|
| Final contigs: correct flank, false joins, context recovery | almost: covered intervals with coordinates | **source genome sequences (sample's genomes only)**, already present in `source_genomes.tar.gz` | continuous truth across GSA breaks; locus annotation on whole sequences; join detection against the real neighbours |
| Recoverable flank (upper bound per locus) | **yes** | — | GSA intervals = what reads cover |
| Genome ↔ coverage ↔ GSA link | yes, via accessions in `source_genomes` headers | — | done read-only above |
| Recruited reads: on/off-target **genome** | — | **`reads_mapping.tsv.gz`** inside `sample_4_reads.tar.gz` (259 MB). Columns `anonymous_read_id`, `genome_id` (ASV ID), `tax_id`, `read_id` (`<accession>-<n>`, no position) | read IDs are kept by the upstream processing (`@S4R400/1`), so recruited reads join directly |
| Recruited reads: **position**, frontier, distance to ARG | — | map **only the recruited reads** to the sample's genomes (minimap2 `-x sr`) | CAMI gives no read coordinates; the per-sample BAMs are not downloaded and not needed |

**No further downloads are needed.** Everything required is in the read-only CAMI directory, plus minimap2 for alignment.

## 6. Proposed working directory (not created; needs approval)

`/hpc/projects/2026/unseenbio/ARGprofiler2/runs/cami/truth/sample_4/` (git-ignored, project-owned). It would be written by one SLURM job that **reads** the CAMI archives and writes only here:

| Output | Content | Size (est.) |
|---|---|---|
| `genomes/` | the 292 source genome FASTAs listed for sample_4 (selected members of `source_genomes.tar.gz`); the human `hASV` genome kept separate or excluded from ARG annotation (decision) | ≈ 1–4 GB (≈ 3 GB more if the human genome is included) |
| `gsa/` | sample_4's 296 GSA FASTAs, uncompressed | ≈ 0.4 GB |
| `genome_map.tsv` | ASV ID ↔ genome file ↔ accessions ↔ length ↔ coverage (from `coverage_4.tsv`) | small |
| `gsa_intervals.tsv` | accession, start, end, length, ASV, from GSA headers | ≈ 30 MB |
| `reads_mapping.tsv.gz` | copy of the member from `sample_4_reads.tar.gz` | 259 MB |
| `MANIFEST.sha256`, `README.md` | source archive checksums, member names, the commands used | small |

Resources: 1 CPU, 8 GB, 2 h. The streaming scans above took 1–10 min and 8 GB.

**Later steps (separate approvals):**
- minimap2 in a project environment;
- PanRes v2.1.0 → genomes annotation and the frozen truth (spec §3.6);
- contig scoring;
- recruited-read placement.
