# CAMI readiness and the first A/B/C pilot on CAMI (proposal)

2026-10-26 · Status: **read-only inventory done; no CAMI computation has run.** Jobs below await approval. Data: CAMI 3 toy human-gut, samples 0, 2, 3, 4 and 6 only. The upstream ARGprofiler results and the CAMI raw data are treated as strictly read-only.

## 1. What exists upstream (read-only inspection: names, sizes, logs, headers)

`/hpc/projects/2026/unseenbio/ARGprofiler_human_microbiome/results/` holds exactly the five selected samples.

| Item | Path (per sample `S`) | State |
|---|---|---|
| Raw reads | `raw_reads/paired_end/S/S_{1,2}.fastq.gz` → symlinks to `CAMI_benchmark/toy_human_gut/raw/ARGprofiler/local_reads/` (2.5 GB each, gz) | 16.6 M read pairs per sample (split log) |
| **Processed reads for ARGextender** | `trimmed_dedup/paired_end/S/S_1.dedup.fastq`, `S_2.dedup.fastq` (≈ 5.2 + 5.0 GB, uncompressed), `S_singleton.dedup.fastq` (2–31 KB) | BBDuk trimming → fastp deduplication; the same files the pipeline's ARGextender rule uses |
| Upstream ARG detection | `kma_panres/paired_end/S/S.{res,mapstat,mapstat.filtered,bam,vcf.gz,...}` | **finished**: exit status 0, check files present (25 Oct). KMA **1.4.9** (`kma -ipe … -t_db prerequisites/db_panres/panres -ef -1t1 -nf -vcf -sam -matrix -t 2`), then `mapstatFilters.R -r prerequisites/db_panres/panres_lengths.tsv` |
| `mapstat.filtered` | as above | 104 (sample_4) to 219 (sample_3) detected references. Columns: the 15 KMA mapstat columns + 9 filter metrics. **Read correctly by ARGextender's seed parser**; every detected reference is in PanRes v2.1.0 |
| PanRes | `prerequisites/manual_panres/v2.1.0/panres_genes.fa` (11,717 genes, 10.8 Mbp) and `PanGenes.tsv`, symlinked as `prerequisites/db_panres/panres_genes.fa` / `panres_annotations.tsv`; KMA index `prerequisites/db_panres/panres` (24 Oct) | **v2.1.0** |
| ARGextender outputs | none (`results/ARG_extender/` does not exist) | the pipeline's ARGextender step has not run for these samples |

| Sample | Detected references | Seed bp | Source genomes | ≥ 5× | ≥ 20× |
|---|---|---|---|---|---|
| sample_0 | 133 | 129 kb | 311 | 93 | 31 |
| sample_2 | 204 | 197 kb | 324 | 80 | 32 |
| sample_3 | 219 | 211 kb | 331 | 85 | 35 |
| **sample_4** | **104** | **85 kb** | **296** | 79 | 24 |
| sample_6 | 105 | 99 kb | 383 | 93 | 33 |

**Points to note:**
- **Seed definition differs from the pipeline's current ARGextender rule.** That rule runs an external `targetAsm_multirecruit.pl` (`special_course_f26/ARGextender_debug/`) with the *whole* PanRes FASTA as targets, and uses `mapstat.filtered` only to decide whether to run. ARGextender 2.0 seeds from the *detected references* (D2). The pilot follows D2. This is noted because it is not the pipeline's present behaviour.
- **KMA versions.** Detection used KMA 1.4.9. The pilot's recruitment uses KMA 1.6.18 (D7); the detected references are a fixed input.
- **Lengths table edited after indexing.** `prerequisites/db_panres/panres_lengths.tsv` was modified on 25 Oct 09:35 (a `.backup` exists), after indexing and shortly before the filtering step (09:40). It is recorded here only; nothing upstream is changed.

## 2. Missing inputs

**To run** Python ARGextender 2.0: **nothing is missing.** Reads, `mapstat.filtered` and PanRes v2.1.0 are present, and the configuration of all four arms validates against these paths.

**To score** the results against the truth:
1. **The source genomes are not extracted.** `source_genomes.tar.gz` (3.0 GB) is still packed, and its member names are unknown.
2. **The read origins are unknown.** The split script extracted only `anonymous_reads.fq.gz` from each reads archive. Whether the archive also holds CAMI's `reads_mapping.tsv.gz` is unknown; that file maps a read to a genome but not to a position. The per-sample BAMs (`sample_X_bam.tar.gz`) were not downloaded.
3. **The `gsa` archives are not unpacked** (gold-standard assemblies, 119–153 MB each). Their contents are unknown.
4. **minimap2 is not installed** in any project environment. It is the approved evaluation aligner (D46; spec §3.6, §7; proposal `05_minimap2_validation.md`).
5. **The reference-mode scoring code is not implemented.** That covers the truth builder from genomes and the minimap2 backend for contig and read placement.

## 3. Ground truth: how to score correct flank, false joins and context recovery

Following evaluation spec §3.6/§7, built from the source genomes only, before any A/B/C output is scored, and frozen with checksums:
1. **Genomes.** Extract into a project-owned directory (`runs/cami/truth/`) only the genomes listed in the sample's coverage table. Record each genome's coverage (`coverage_S.tsv`, fold coverage). Replicons and contigs come from the FASTA records; topology is unknown and is treated as linear. Flanks running off a genome contig end are *unscored*, not wrong.
2. **ARG loci.** Align the **complete** PanRes v2.1.0 to the genomes (minimap2) and merge overlapping hits into loci:
   - a locus is *assigned* only by a hit with ≥ 90% identity over ≥ 90% of the gene length;
   - the locus takes its best hit's gene and cluster;
   - partial hits give *unassigned* loci, reported separately.
3. **Targets.** A locus is a target when its cluster is the cluster of a detected seed (`PanGenes.tsv` clusters) and its genome is at ≥ 5× coverage. *Non-target homologs* are loci in other clusters. *Ambiguous* loci are those whose best two clusters lie within 1 percentage point, or that sit in collapsed repeats; they are excluded from the primary metric and a sensitivity analysis is reported.
4. **Correct flank, false joins, contexts.** Align each final (and per-assembly) selected scaffold to the sample's genomes (minimap2 `-x asm5`, secondary alignments kept):
   - **Correct flank:** bases that continue colinearly past the ARG on the alignment that contains both the scaffold's ARG hit and the assigned locus, in 100 bp windows at ≥ 99% identity, capped at 5 kb per side.
   - **False join:** the alignment ends on the scaffold while the scaffold continues; the bases beyond are incorrect even if they align elsewhere.
   - **Multimapping:** a scaffold compatible with several occurrences (strains, mobile elements) is credited once, by a fixed tie rule that does not depend on the strategy.
   - **Context recovery:** loci grouped into distinct contexts (sequences differing within 1 kb of the gene); a context is recovered with ≥ 500 correct bp on one side.
   - The scoring code is the same as for the fixtures (`evaluate_contigs`); only the alignment step changes.
5. **Recoverable flank (upper bound).** Where the `gsa` mapping gives gold-standard contig extents around a locus, it bounds how much flank any assembler could recover at that coverage. It is reported alongside, never as the score.
6. **Recruitment progression.** Per-read truth needs positions. Rather than downloading the BAMs, map **only the recruited reads** (each round's pool: thousands to a few million reads, not the 33 M input reads) to the sample's genomes with minimap2 (`-x sr`). Multi-mapping reads are flagged. This gives on/off-target reads, precision and recall, and the frontier per round with the same definitions as for the fixtures.

## 4. Do the anchor rule and the ARG alignment need validation first?

- **Graph anchors** (superseded by D50 on 2026-10-28: the pilot uses `legacy-match`; the text below describes the D49 rule, now the comparison arm). The seeds are the PanRes references that KMA detected, which are usually the closest PanRes genes to the sample's ARGs. A real ARG 90–97% identical to its seed would be a candidate but not an anchor:
  - if a graph has no anchor, A-graph and B fall back to scaffolds;
  - if another anchor exists, the variant's context is not extended through the graph.

  **Check before or alongside the pilot (cheap, from the truth build):** the distribution of identity between each target locus and its seed. It is not blocking. A-graph already records candidate-only segments and fallbacks per round, so the pilot itself shows how often this happens. If many target loci fall in 90–97%, the divergent-variant remedy (`06_Msg_plan.md` §11) should be decided before the full CAMI comparison.
- **ARG alignment for scoring.** The gapless test aligner is not suitable for real contigs (indels, multiple copies). minimap2 must be installed, validated (`05_minimap2_validation.md` cases) and used for truth and scoring. **This blocks scoring, not running.** The pilot runs can proceed while the evaluation is built, as long as the truth is frozen before any output is scored (spec §3.6 point 1).
- **Scale (engineering, not biology).** The Python workflow holds all input reads in memory (≈ 33 M records, est. 20–30 GB) and writes a renamed copy (≈ 10 GB per run). This is measured by the probe (§5, step 2) before the 4-arm pilot.

## 5. Recommended sample and SLURM job plan (not submitted)

**Sample: `sample_4`.** It has the fewest detected references (104; 85 kb of seeds) and the fewest genomes (296; 79 at ≥ 5×), so it is the cheapest and most interpretable first comparison. The second choice is sample_6 (105 references, 383 genomes).

**Fixed for every arm:**
- 15 recruitment rounds (`fixed-rounds`);
- seeds = sample_4's 104 detected references from PanRes v2.1.0 (D2);
- final annotation against the complete PanRes v2.1.0 (D34);
- the deduplicated reads from upstream;
- KMA 1.6.18 and SPAdes 3.15.5 (`argextender-dev`), 16 threads.

Arms as in the fixture pilot: A-graph, A-scaffold, B(3)-graph, C. The graph arms use `--graph-anchor-rule legacy-match` (D50). Optional comparison arms with the D49 rule: tasks 4 (A-graph-d49) and 5 (B3-graph-d49), `--array=4-5`, only after approval.

| Step | Command | Resources | Purpose / acceptance |
|---|---|---|---|
| 1. Inventory (read-only) | `sbatch slurm/cami_inventory.sbatch sample_4` | 1 CPU, 2 GB, 2 h | Lists members of `source_genomes.tar.gz`, `sample_4_gsa.tar.gz` and `sample_4_reads.tar.gz` (is `reads_mapping.tsv.gz` there?). SHA-256 of sample_4's inputs and PanRes. Nothing extracted |
| 2. Resource probe | `sbatch --array=1 --time=06:00:00 slurm/cami_pilot.sbatch 2 sample_4` | 16 CPU, 96 GB, 6 h | A-scaffold, 2 rounds: measures read loading (memory, time), one KMA recruitment pass, one SPAdes assembly, pool size and storage per round. Acceptance: completes; peak memory and per-round time recorded; the pilot's requests then set from it |
| 3. Pilot | `j=$(sbatch --parsable --array=0-3 slurm/cami_pilot.sbatch 15 sample_4)` | 4 × (16 CPU, 96 GB, 24 h) — revised after step 2 | All four arms, 15 rounds. Acceptance: 15 rounds each with identical settings and seeds; assemblies at the scheduled rounds; fallbacks and candidate-only segments recorded |
| 4. Tooling (separate approval) | a project-owned environment `argextender-eval` with a pinned minimap2 (installed by conda into `ARGprofiler2-envs/`; KMA and SPAdes environments untouched) | — | Needed for steps 5–6 |
| 5. Truth build | after 1 and 4: extract sample_4's genomes, annotate with PanRes (§3.2–3.3), freeze | ≈ 8 CPU, 16 GB, 2 h; ≈ 1–2 GB of genomes | frozen `instances.tsv`/`replicons.tsv` with checksums; identity distribution of target loci to seeds (§4) |
| 6. Pilot scoring | after 3 and 5 | ≈ 8 CPU, 32 GB, 4 h | the A/B/C metrics of plan 08 §3, against the frozen truth |

**Storage estimate per pilot run:**
- 10 GB of renamed reads;
- per round, the pool FASTQs and SPAdes output (unknown until step 2; estimated 0.5–3 GB per assembly);
- A keeps 15 assemblies and C keeps 1.

Expected total 20–60 GB per run and ≤ 250 GB for the pilot, in `runs/cami/` (35 TB free on `/hpc/projects/2026`). The renamed read copies can be removed after scoring.

**Runtime estimate (to be replaced by step 2):**
- One KMA pass over all reads took ≈ 1.5 min at 2 threads upstream.
- SPAdes `--meta` on the round pool is the unknown (minutes to an hour).
- A: 15 assemblies; B: 5; C: 1, but its templates include the whole pool every round.

## 6. Synthetic scenarios

The synthetic scenarios are kept for targeted checks, not as a gate:
- F3: two contexts at a branch;
- F4: near-identical alleles and the bubble;
- F6: homolog and paralog off-target recruitment.

The unit and workflow tests on their strain graphs and anchor cases run with every change (`tests/test_msg_graph.py`, `test_abc_*`). Real-tool F3/F4/F6 runs (`abc_pilot.sbatch` tasks 8–15 and 20–23) can be run on demand. The full 24-run synthetic pilot is not required before CAMI.
