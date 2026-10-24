# ARGextender 2.0: initial investigation and plan

Session 1 · 2026-10-09 · Status: **planning only, no implementation**

> **Superseded for decisions and roadmap by [`02_development_plan.md`](02_development_plan.md).** This file remains the evidence record (code analysis, bugs, literature).
>
> **2026-10-21:** the plan is now at version 3 (narrowed scope). Proposals in §3–10 of this file that v3 postpones or leaves pending (k-mer recruitment, strict pair policies, standalone detection, strain-graph work) are kept here unchanged as the record of earlier proposals; their current status is in 02 §13 and §16. New evidence from session 3 is in §12 (frag files, KMA) and §13 (SPAdes 4.3.0 compatibility).
>
> **Read §9 first.** It holds the current status: §9.1 confirmed findings, §9.2 provisional decisions, §9.3 unresolved questions. §10 contains the refined architecture, the A/B/C feasibility assessment, the dataset evaluation and the proposed first milestones. §1–8 are the original investigation, annotated where superseded.

## Evidence labels

| Label | Meaning |
|---|---|
| **[CODE]** | Confirmed by reading source code (targetAsm.pl, Snakemake rules, fqgrep source, KMA 1.4.12a source) |
| **[PAPER]** | Stated in Martiny et al. 2024, *Bioinformatics* 40(3) btae086 |
| **[UNVERIFIED]** | My inference or general knowledge. Must be checked by running tools or reading more sources |
| **[REC]** | My recommendation for 2.0 |

## 0. Sources inspected and caveats

- **`references/` does not exist** in `/home/mathilde-due/claude_project` (the directory is empty). To proceed, I downloaded public read-only copies into my session scratchpad (outside the project):
  - `genomicepidemiology/ARGprofiler` @ `main` (last push 2025-11-09)
  - `genomicepidemiology/fqgrep` @ HEAD (used by ARGextender to extract reads)
  - KMA **1.4.12a** source from Bitbucket (the version cited in the paper)
- **`ARGprofiler_human_microbiome`** is at `github.com/MathildeDue/ARGprofiler_human_microbiome` (link provided by the user, session 1). It contains a modified `targetAsm.pl`. **§1–2 describe the original public version; §1.6 lists what differs in the human-microbiome version.** Per the user, the human-microbiome version is the one in current use, because fqgrep no longer behaves as it did when the pipeline was written.
- **Which version is used:** the pipeline contains one implementation, `prerequisites/ARGextender/targetAsm.pl` (266 lines of Perl). Its last change was 2023-12-07 ("Add possibility to provide number of threads"). It is invoked by rules `ARG_extender_paired_reads` and `ARG_extender_single_reads`.
- **Subtlety [CODE]:** the ARGextender outputs are commented out in `rule all` (since 2023-12-13). The rule still runs, because the cleanup rules (`cleanup_paired_end_reads` and the single-end equivalent) require `*_check_file_ARG.txt`. Cleanup then **deletes the raw and trimmed reads**, so ARGextender cannot be re-run on pipeline outputs. This matters for baselining.
- **Version inconsistency [CODE/PAPER]:** the conda env pins `kma=1.4.9`, the HPC envmodules load `kma/1.4.12a`, and the paper cites 1.4.12a. Other pins: SPAdes 3.15.5, fqgrep 0.0.3.

---

## 1. The existing algorithm, step by step

### 1.1 Invocation and inputs [CODE]

```
perl targetAsm.pl <iter> <threads> <out_prefix> <target.fa> <reads...>
pipeline: iter = -1, threads = 20,
          target = prerequisites/db_panres/panres_genes.fa,
          reads  = R1.trimmed.fastq R2.trimmed.fastq singleton.trimmed.fastq   (fastp output)
```

- **Gate (Snakemake):** ARGextender runs only if `*.mapstat.filtered` contains at least one data row. A row survives the filter when the gene has proportion covered > 0.9, read identity > 0.9, consensus identity > 0.9, spurious-coverage ratio < 0.9 and mean depth > 6 (`mapstatFilters.R`).
- **Key finding:** the target is the **whole PanRes database (14,078 sequences)**, not the genes that passed the filter. The filtered mapstat is only used as an on/off switch.
- PanRes is broader than acquired ARGs. It includes wild-type housekeeping genes that need SNP confirmation (e.g. *rpoB* entries from CARD/MEGARes; 438 such entries are on the repo's exclusion list), metal/biocide resistance genes and virulence factors. The exclusion list `exclusion_seqs.tsv` is not referenced by any pipeline code.

### 1.2 Setup [CODE]
1. `mkdir <out>.tmp/`
2. `kma index -i target -o $db -m 14`. This index of the **original target** is kept for the whole run and used to decide which contigs "contain a target". (`-m 14` = minimizer indexing with minimizer length 14 over the default k = 16.)

### 1.3 One iteration (`runIteration`) [CODE]

| Step | Command and effect |
|---|---|
| 1. Index current target | `kma index -i <target> -o $db.target -m 14`. Iteration 1: PanRes (indexed a second time). Later iterations: contigs from the previous round |
| 2. Recruit reads | `kma -i R1 R2 S -t_db $db.target -mem_mode -1t1 -mrc 0.25 -ID 50 -na -nc -ef`. All files are given with `-i`, so **mates are treated as independent single-end reads**. `-mrc 0.25`: at least 25% of the read (or of the template) must align (`mrcheck` macro, `alnfrags.c`), so reads overhanging a target end by up to 75% are recruited. This is the extension mechanism. `-ID 50` is a template-level consensus-identity threshold for `.res`/`.mapstat` output. **No read-level identity threshold is set** [CODE: option parsing; that `-ID` does not filter `.frag` is UNVERIFIED but implied by the code structure] |
| 3. Collect read names | `.frag.gz` column 7 → first whitespace token → `sort \| uniq` |
| 4. Extract reads | `fqgrep -f names -p R1 R2 -i S`. In paired mode fqgrep **writes both mates if either mate's name matches** (`pegrep`, `fqgrep.c:253`). The original therefore **always does mate rescue**. Names match exactly on the first whitespace token |
| 5. No reads? | Write an empty target file and return |
| 6. Assemble | `spades.py --only-assembler -k 21,33,55,87 -t N -o <same dir every iteration>`. Paired reads present → `--meta -1 -2 [-s singletons]`. Only single reads → `--sc -s` (**single-cell mode**). The assembly is built **from scratch from all recruited reads**; earlier contigs are not used as seeds |
| 7. Select contigs | `kma -i scaffolds.fasta -t_db $db (original PanRes) -ID 50 -a -proxi -0.7`. `-proxi -0.7` = soft proximity scoring that reports templates scoring within 70% of the best, which matches the paper's "within 70% of the best-scoring" |
| 8. New target | `matchAsm`: each scaffold with **any** KMA hit to an original target is written once (sequence taken from `.frag` column 1) as the next target |

### 1.4 Main loop and stopping [CODE]

```
target = runIteration(PanRes)                 # iteration 0; its read count is never recorded
reAsm  = (iter < 0) ? 1 : iter                # pipeline: iter = -1  →  "unlimited"
if target empty: reAsm = 0
prev = 0
while reAsm:
    target  = runIteration(target)            # contigs → recruit → assemble → filter
    matches = Σ column 14 of .mapstat         # = readCountAln: reads aligned in THIS round's recruitment
    if matches <= prev: reAsm = 0  else prev = matches
    if iter > 0: reAsm -= 1
    if target empty: reAsm = 0
move last target → out.fasta; last SPAdes GFA → out.gfa; last .frag/.frag_raw (contig→ARG table)
rm -rf out.tmp/
```

The mapstat column order was checked in KMA's `ef.c`: column 14 is `readCountAln`.

- **Stopping rule:** stop when the number of reads recruited by the current contigs no longer **strictly increases**. Also stop on an empty target, or after `iter` loop iterations when `iter > 0`.
- **Outputs:** `out.fasta` (ARG-hit scaffolds from the **last** iteration), `out.gfa` (the **whole** last SPAdes graph), `out.frag.gz` (contig ↔ ARG hits). All intermediates are deleted.

### 1.5 Comparison with the paper

| Topic | Paper [PAPER] | Code [CODE] |
|---|---|---|
| Target | "KMA is used to identify the target sequences in the sample" | The whole PanRes is the recruitment target. Filtering only gates the run |
| Stopping | "until no more reads are included in the de novo assembly, or the user-defined maximum number of recursions" (default unlimited) | Compares aligned-read counts between consecutive rounds (strict increase). The maximum is hard-coded to −1 in the pipeline |
| Contig selection | "scaffolds containing target sequences" | Any KMA hit counts, including partial ones. No identity or coverage threshold on the ARG within the contig |
| KMA version | 1.4.12a | conda env: 1.4.9 |
| Validation | Compared with full metaSPAdes on 951 sewage samples: 101 vs 95 ARG scaffolds on average; ≈57 vs 58 distinct ARGs; "SPAdes produced longer flanks for some samples"; "many had no flanking regions". **No simulated ground truth and no assessment of chimeras or accuracy** | — |
| Cost | Mean 2.06 CPU h (SD 5.20), peak 540 MB. **Two samples did not finish within 48 h** | Consistent with the unbounded loop (§2) |

### 1.6 Human-microbiome version (`MathildeDue/ARGprofiler_human_microbiome`) [CODE]

**Changes to `targetAsm.pl`** (commit `d1b6a152`, 2026-05-06, "Changed the fqgrep command to a perl function"):

1. **fqgrep is replaced by `extractFastqById()`**, a pure-Perl filter applied **separately to each file** (R1, R2, singletons):
   - Matching uses the header's first whitespace token without the leading `@`.
   - IDs are also compared after removing a trailing `/1` or `/2`, on both the ID list and the read.
   - **Mate rescue is still effectively there:** mates usually share a name after normalisation, so a hit on either mate pulls both out of R1 and R2. This is equivalent to fqgrep's OR behaviour *when names are consistent*.
   - **New risk: R1 and R2 can get out of sync.** If mate names differ in a way other than `/1`/`/2` (e.g. `.1`/`.2` or `_1`/`_2` suffixes), R1 and R2 are filtered independently, and the output files can end up with different reads. SPAdes would then fail or mis-pair them. The output is not checked for pair consistency.
   - It reads plain 4-line FASTQ only (no gzip, no multi-line records). That is fine for the pipeline's uncompressed `*.dedup.fastq`.
   - It is slower than the C fqgrep (a full Perl scan of 3 files per round). Not measured.
   - `targetAsm_og.pl` is an intermediate attempt that used a newer `fqgrep -N` interface for single-end input only.
   - [UNVERIFIED] Why fqgrep broke: `env/argextender.yaml` lists an **unpinned `fqgrep` without the `genomicepidemiology` channel**. Bioconda's `fqgrep` is probably a different tool with the same name (a sequence-pattern grep), not the DTU ID extractor. The original env pinned `fqgrep=0.0.3` from the `genomicepidemiology` channel.
2. **`rm -rf $SPAdes_out` before each SPAdes run.** This fixes B6 (stale assemblies) for rounds that reach assembly. It does not cover rounds that return early with no recruited reads: a stale GFA from the previous round can still be reported next to an empty FASTA.

**Pipeline changes that affect ARGextender:**

| Aspect | Original | Human-microbiome |
|---|---|---|
| Active Snakefile | `Snakefile` | `Snakefile_initial.smk` (`Snakefile` is fully commented out) |
| `iter` (paired-end) | `-1` (unlimited) | **`25`**: at most 1 + 25 rounds, still stops early on non-increase. Single-end rule still uses `-1` |
| Reads | fastp-trimmed | **BBDuk-trimmed + fastp-deduplicated** (`*.dedup.fastq`). Deduplication changes read counts, and so the stopping metric |
| Target DB | PanRes 1 (14,078 genes) from Zenodo | **`panres2_filtered_gene_sequences.fasta` (11,478 genes)**, symlinked as `panres_genes.fa`. The metadata shows only antimicrobial classes and `E._coli_homolog = no` for all entries, so housekeeping homologs appear to be removed. 4,062 gene clusters |
| Target used by ARGextender | whole DB | **whole DB** (unchanged; the filtered mapstat still only gates the run) |
| Mapstat filter | — | identical script and thresholds |
| KMA | conda 1.4.9 / module 1.4.12a | same mismatch |
| Cleanup | deletes raw + trimmed reads | deletes **raw reads only**. Deduplicated reads are kept, so ARGextender can be re-run (good for baselining) |

**Consequence:** B1 is *partly* mitigated, because the database no longer contains housekeeping homologs. But recruitment is still against every gene in the database, not just those detected. B2–B5 and B7–B12 apply unchanged.

**[REC] Baseline:** use the human-microbiome version as the primary baseline (it is what is in use), with the original as a secondary reference. Phase 1 must check R1/R2 synchronisation on the actual read-naming scheme of your data.

---

## 2. Bugs, limitations and implicit assumptions

### 2.1 Correctness issues [CODE]

| # | Issue | Consequence |
|---|---|---|
| B1 | **The target is the whole PanRes**, including housekeeping, virulence and metal genes | Reads from conserved chromosomal genes (e.g. *rpoB*) of every taxon in the sample can be recruited, assembled, retained (they hit PanRes) and extended. This costs runtime, adds noise, and is inconsistent with the paper. *Size of the effect: [UNVERIFIED], to be measured in Phase 1* |
| B2 | **The final output is the last iteration, not the best one** | If the last round yields no ARG-containing contigs, the run outputs an **empty FASTA** and discards earlier successful rounds. The stopping round, which is by definition non-improving, is the one reported |
| B3 | **The stopping metric is the recruited read count**, not extension | Noise of ±1 read can stop or continue the run. Growth into high-coverage repeats or plasmids keeps the count rising, so the run is unbounded in practice and has a heavy-tailed runtime (paper: 48 h timeouts) |
| B4 | **Contigs are kept only if they contain an ARG hit** | When an ARG occurs in more than one context (the epidemiologically interesting mobile case), the ARG becomes a repeat in the graph. SPAdes then breaks contigs at the ARG boundaries, and the flank contigs **do not contain the ARG and are discarded**. Extension stops exactly where it matters most. This likely explains much of "many had no flanking regions" [UNVERIFIED hypothesis, testable] |
| B5 | Partial ARG hits are accepted as "containing a target" | Contigs with fragments of an ARG count as hits. No completeness or identity criteria |
| B6 | The SPAdes output dir is reused across iterations without cleaning | If SPAdes is skipped in a round (edge case), stale `scaffolds.fasta` or GFA from the previous round is used or reported. The output GFA can disagree with the output FASTA |
| B7 | `out.gfa` is the whole last SPAdes graph, not the ARG neighbourhood | It is hard to interpret and has no link to the selected contigs |
| B8 | `trimAsm()` (length > 512 and coverage > 1 filter) is defined but **never called** | Dead code; an intended contig filter is silently missing |
| B9 | Any tool failure (`runCmDie`) kills the whole sample | SPAdes failing on tiny or odd read sets means no output at all |
| B10 | Argument check accepts 4 args (no reads) | Builds an fqgrep command with undefined filenames. Thread count is printed to stdout; commands are built by string interpolation (unsafe paths) |
| B11 | SPAdes mode switches on read layout: `--sc` for single-end, `--meta` for paired | The two modes behave differently, so results are not comparable between layouts. *Update (F8):* `--meta -1 -2 -s` is valid in 3.15.5 (`-s` joins the `pe1` library). `--meta` with single-end reads only is untested |
| B12 | The first round re-does PanRes mapping already done upstream (with different parameters) | Redundant full pass over all reads |

### 2.2 Design limitations

- **Cost scales with iterations × dataset size [CODE].** Each iteration makes **two full passes over all reads** (KMA, then fqgrep), re-indexes, and runs a full SPAdes on the recruited pool. Recruitment, not assembly, is probably the dominant cost for large samples [UNVERIFIED; profile in Phase 1].
- **Per-iteration reach [CODE + inference].** One round extends by at most about 0.75 × read length from read overhang (`-mrc 0.25`) plus roughly one insert size from mate rescue. So 10 kb of flank needs on the order of 10–30 rounds.
- **All ARGs are pooled into one assembly [CODE].** This is efficient, but similar ARG alleles and shared MGEs (IS26, Tn3, integrons) assemble together. Chimeric joins between contexts are possible and nothing checks for them. Scaffolds (with N-gap joins from read pairs) are used rather than contigs, which adds scaffolding risk.
- **No provenance, checkpoints or per-round metrics [CODE].** Everything is deleted at the end, so runs cannot be debugged or resumed.
- **Implicit assumptions:** short-read Illumina data; read names identical across mates up to the first whitespace; KMA `.frag` column 1 holds the full contig sequence [UNVERIFIED]; PanRes is the right target; strict increase of recruited reads means real extension.

### 2.3 Strengths worth keeping
- Alignment-based recruitment (KMA) tolerates sequence divergence well and is fast. KMA is already a k-mer-seeded aligner, so it is not "k-mer vs. alignment" in a pure sense.
- Assembling every round and keeping only contigs with ARG hits **prunes** off-target reads every round. This is the main safeguard against runaway recruitment (see §3).
- The concept is simple, and the empirical results are comparable to full metaSPAdes [PAPER].
- Note: **the original does not pick the longest or highest-coverage contig.** It keeps every scaffold with an ARG hit. Your concern in goal 8 is therefore about a different failure mode: discarding flank contigs (B4) and the absence of validation (B5).

---

## 3. Critical evaluation of the proposed changes

### 3.1 Iterative k-mer recruitment without intermediate assembly (Strategies B and C)

**Mechanism [REC].** Keep a seed k-mer set *S₀* = canonical k-mers of the ARG(s). In round *i*, scan reads and recruit a read if it has enough support against *S₍ᵢ₋₁₎*. Then add the k-mers of the newly recruited reads to get *Sᵢ*. This computes a **transitive closure over read overlaps**: the "assembly" is implicit in the growing k-mer set. Established tools do the same:
- **GetOrganelle** (organelle genomes): word-based iterative baiting/extension, then SPAdes once. This is essentially Strategy C.
- **Kollector**: Bloom-filter progressive recruitment of read pairs, then one assembly.
- **MITObim, aTRAM**: iterative baiting.
- **MetaCherchant**: local de Bruijn graph around ARGs in metagenomes.

[UNVERIFIED in detail: do a literature review in Phase 0.] So the idea is feasible and not new. The open question is how well it behaves in **metagenomes with ARG-adjacent mobile elements**.

**Expected growth per round [inference].** A read qualifies once it overlaps the frontier by about k + m − 1 bases (k-mer length k, m required k-mers). That gives roughly L − k − m bp of frontier advance per round per side, plus about one insert size per round with mate rescue. For 150 bp reads, k = 31 and no mates, expect about 100 bp per round, so 25 rounds ≈ 2.5 kb. At adequate coverage, mates take this to roughly 5–10 kb. **Rounds and flank length are therefore linked, but only loosely,** because growth depends on local coverage.

**Main risk: explosion through repeats.** When the frontier reaches a sequence that occurs elsewhere (an IS element, rRNA operon, transposase or conserved gene), *S* gains repeat k-mers. The next round recruits **every copy genome-wide and across organisms**, and the round after that recruits each copy's flanks. Growth becomes multiplicative. Intermediate assembly (Strategy A) checks this, because reads that do not assemble contiguously with an ARG contig are dropped. **Strategy C has no such pruning.** Mitigations, which should be configurable and compared:

1. **Abundance cap:** exclude seed k-mers whose sample-wide count far exceeds the local ARG-region coverage (e.g. > 3× the median). This needs one k-mer-counting pass over the sample (KMC or Jellyfish) or a count-min sketch.
2. **Growth monitor:** if new reads or new k-mers per round grow super-linearly, stop or flag the locus.
3. **Frontier-only propagation:** only k-mers from newly recruited reads extend *S*.
4. **Solid k-mers:** only k-mers seen at least twice among recruited reads propagate. This suppresses error k-mers.
5. **Per-locus bookkeeping:** tag k-mers with the ARG locus or loci they derive from, so one exploding locus can be frozen without stopping the others.
6. **Lightweight local graph:** build unitigs from *S* every N rounds to detect branching. This is assembly-lite, and it is effectively what Strategy B approximates.

**Other limitations:**
- **Divergence sensitivity.** At k = 31, ARG alleles at about 95% identity share few 31-mers (expected spacing between mismatches is about 20 bp). The k-mer approach is therefore **less tolerant of allelic divergence** than KMA at a 50% ID template threshold. Smaller k (21–25) gains sensitivity but loses specificity. The seed could instead be the sample-specific KMA consensus of each detected ARG (`.fsa` from upstream), which removes the divergence problem for round 0.
- **Multiple organisms and contexts.** k-mer recruitment pools all contexts of an ARG. This is correct for recovering all contexts, but **separating** them requires an assembly or graph step. KMA recruitment has the same limitation. Neither recruitment method fixes B4; only graph-aware contig selection does (§3.4).
- **Cost.** Strategy C with 25 rounds means 25 full passes over the reads. That is no cheaper than the original unless scanning is very fast or reads are pre-indexed. **Pure-Python scanning of about 10⁸ reads per round is too slow** [inference]. Compiled code or an external tool is needed (e.g. BBDuk with `mkh`/`mkf` options for minimum k-mer hits or fraction [UNVERIFIED flags]), or a one-time read store or index.
- **Flank-length stopping is not measurable without assembly.** In pure Strategy C you can only estimate distance (round × expected step) or build a graph. **Strategy C plus a flank-length stop is fundamentally incompatible** unless you accept an approximation or a periodic graph build.

**Applicability matrix [REC]:**

| | Strategy A (assemble every round) | Strategy B (assemble every N rounds) | Strategy C (assemble once) |
|---|---|---|---|
| **KMA recruitment** | ✅ original | ⚠️ needs "reads-as-target": index the recruited reads themselves as KMA templates. *Revised in §10.4:* feasible and worth including as an experimental variant, because it completes the recruiter × schedule factorial | ⚠️ same as B |
| **k-mer recruitment** | ✅ contig k-mers replace read k-mers each round (error-cleaned, pruned) | ✅ natural fit | ✅ natural fit; highest risk of runaway |
| **Saturation stop** | ✅ | ✅ | ✅ (new reads or new k-mers < ε) |
| **Flank-length stop** | ✅ | ✅ checked at assembly rounds | ❌ only approximate, or needs a graph |
| **Fixed rounds** | ✅ | ✅ | ✅ |

**Hypothesis to test (not assume):** Strategy B with a moderate N, abundance capping and graph-aware selection gives the best accuracy-to-cost ratio. A is the most robust but slowest. C is fastest per round but fragile in repeat-rich metagenomes.

### 3.2 k-mer matching thresholds (goal 10)

**Overlapping k-mers are not independent evidence.** m consecutive shared k-mers equal a single exact match of k + m − 1 bp. "≥ 3 shared 31-mers" can therefore mean one 33 bp exact match, which is barely stronger than one 31-mer. The support definition should be explicit, and the four options should be compared:

| Definition | Meaning | Note |
|---|---|---|
| (a) shared k-mer count ≥ m | simplest | inflated by overlaps |
| (b) **non-overlapping (disjoint) k-mers ≥ m** | m independent seeds at different positions | closest to "independent support" |
| (c) longest exact match ≥ ℓ | equivalent to (a) on contiguous runs | intuitive in bp |
| (d) fraction of the read's k-mers shared ≥ f | Kollector-style, length-normalised | robust to variable trimmed read lengths |

Parameters to sweep: k ∈ {21, 25, 31}, m or f, canonical k-mers (always), solid-k-mer threshold and abundance cap. **Do not fix defaults before the benchmark exists.**

### 3.3 Paired-end policy (goal 9)

Mate rescue carries a **unique-anchored** mate into a repeat. That is the main way to *cross* a repeat, and it extends reach by about one insert size per round. In a k-mer scheme, however, a rescued mate that lies inside a repeat **injects repeat k-mers into S**, which triggers the explosion described in §3.1. So "recruit the mate" and "propagate the mate's k-mers" should be **separate decisions**:

1. **strict:** a read is recruited only if it matches itself.
2. **rescue-for-assembly:** the mate joins the assembly pool, but its k-mers do not join *S* (or join only after the abundance filter).
3. **rescue-and-propagate:** the mate's k-mers join *S*. This is the original's effective behaviour, since its contigs become the target.

Note that the original **cannot** do strict recruitment, because fqgrep `-p` uses OR.

### 3.4 Retaining and validating all ARG-containing contigs (goal 8)

[REC] Replace "scaffold has any KMA hit" with an explicit, configurable validation and reporting layer:
- **ARG call on the contig:** identity and coverage thresholds (e.g. ≥ 90% / ≥ 90% as starting points to *evaluate*, not decide). Report complete and partial calls separately, with strand, so that upstream and downstream are defined relative to the ARG's orientation.
- **Graph-aware retention:** keep contigs connected to ARG-containing contigs in the assembly graph within a distance D, not just contigs that contain the ARG. This directly addresses B4. Report the **ARG neighbourhood subgraph (GFA)**, because when an ARG has multiple contexts, a linear contig cannot represent them all honestly.
- **Read support / chimera flags:** map the recruited reads back to the final contigs. Flag junctions with coverage collapse, abrupt coverage-ratio changes, a lack of spanning read pairs, or clusters of soft clips.
- **Multiple copies:** report all; collapse identical or contained contigs (e.g. ≥ 99% containment) and keep counts; group contexts per ARG.
- **Use contigs, not only scaffolds, by default.** Scaffold joins add chimera risk. Make this configurable.

### 3.5 Challenges to the overall premise

1. **Is targeted assembly still cheaper than full assembly?** MEGAHIT assembles many metagenomes in a few CPU hours, while the original's mean is 2.06 CPU h with a heavy tail. **MEGAHIT and metaSPAdes full assemblies must be in the benchmark** as comparators. If MEGAHIT plus graph extraction is comparable in cost and better in accuracy, the project's emphasis should shift.
2. **Graph-first alternative.** Build a compacted de Bruijn graph once per sample (e.g. BCALM2 or Cuttlefish; much cheaper than assembly [UNVERIFIED for metagenome scale]), or reuse an assembly graph. Then *traverse* from the ARG nodes. This is the approach of MetaCherchant, Sarand and ARGContextProfiler, and it handles multiple contexts natively. I recommend **benchmarking these tools as external comparators** rather than building one ourselves now.
3. **Better seeding is cheap and high-value.** Seed with the ARGs that passed the filter (deduplicated by clustering at about 90–95% identity), or with their sample-specific KMA consensus. Reuse the upstream KMA alignment for round 0. These fixes alone (B1 + B12) may cut cost substantially.
4. **"Longer is better" is not assumed:** the metrics below (§6) count only *correctly* recovered flank length.

---

## 4. Proposed Python architecture

### 4.1 Core idea: one loop with pluggable components and declared capabilities

```
                    ┌────────────── Orchestrator (Extender.run) ───────────────┐
 Seeds (ARGs) ─►    │ round r:                                                 │
                    │   1. Recruiter.recruit(ReadStore, Query, PairPolicy)     │
                    │   2. QueryUpdater.update(Query, new reads)  [no assembly]│
                    │   3. if Schedule.assemble_now(r):                        │
                    │        Assembler.assemble(pool) → contigs + graph        │
                    │        Selector/Validator → ARG loci, flanks, flags      │
                    │        Query ← from validated contigs                    │
                    │   4. Metrics.record(r);  Checkpoint.save(r)              │
                    │   5. StopPolicy.evaluate(history) → continue / stop      │
                    └──────────────────────────────────────────────────────────┘
                                   final: assemble (if needed) → validate → report
```

- **Strategies A, B and C are one parameter:** `assemble_every ∈ {1, N, None}`. They are not three code paths.
- **Capabilities instead of forced compatibility.** Each component declares what it accepts or needs:
  - `KmaRecruiter.accepts = {SequenceQuery}`
  - `KmerRecruiter.accepts = {KmerQuery, SequenceQuery}`
  - `FlankLengthStop.requires = {contigs}`

  The config validator **rejects incompatible combinations up front** with a clear explanation, e.g. KMA + Strategy C, or Strategy C + a flank-length stop without a graph builder.

### 4.2 Interfaces (Python `Protocol`s)

| Component | Implementations, first and later |
|---|---|
| `ReadStore` | streaming FASTQ(.gz), then a compact pre-encoded store if profiling shows I/O dominates. Owns the read-ID ↔ mate mapping |
| `Recruiter` | `KmaRecruiter` (original parameters exposed); `KmerRecruiter` (backend: external tool or compiled extension, decided later) |
| `QueryUpdater` | `FromContigs` (original); `FromReads` (k-mer union with solid, abundance and frontier filters) |
| `PairPolicy` | `Strict`, `RescueForAssembly`, `RescueAndPropagate` |
| `Assembler` | `SpadesAssembler` (mode: meta / default / sc, k list, contigs vs scaffolds); maybe MEGAHIT later |
| `Selector/Validator` | `OriginalSelector` (any KMA hit, for parity); `ValidatedSelector` (identity/coverage, graph neighbourhood, read support) |
| `StopPolicy` | composable `Any(...)` / `All(...)`: `Saturation(metric, ε, patience)`, `FlankLength(L, per_locus)`, `MaxRounds(n)`. **Always on:** `SafetyLimits(max_rounds, max_reads, max_walltime, growth_explosion)` |
| `ToolRunner` | subprocess with argument lists (no shell), captured logs, timeouts, recorded tool versions |

### 4.3 Data model and state
- **Locus-aware bookkeeping:** every recruited read and every seed k-mer carries the ARG locus or loci that recruited it, the round, and the reason (direct / mate / contig). Scanning stays pooled, so one pass serves all loci, but stopping and explosion control can act **per locus**.
- **Run directory:** `run/config.yaml` (fully resolved), `run/round_NNN/` containing `manifest.json` (input hashes, commands, versions, timings, metrics), `recruited.ids`, optional contigs and GFA. `--keep-intermediates {none,last,all}`. **Resume** from the last complete round.
- **Outputs:**
  - `contigs.fasta`
  - `arg_neighbourhoods.gfa`
  - `arg_hits.tsv`: contig, ARG, identity, coverage, strand, upstream/downstream flank bp, validation flags
  - `rounds.tsv`: per-round metrics, the benchmarking substrate
  - `run.log` (human-readable) + `events.jsonl` (structured)
- **Profiles:**
  - `compat`: reproduces targetAsm.pl, bugs included, for parity testing
  - `fixed`: the same algorithm with bug fixes, each one switchable so its effect can be measured (ablation)
  - experimental profiles

### 4.4 Repository layout (proposal)
```
argextender/        core package (typed, pytest)
  config.py  orchestrator.py  readstore/  recruit/  assemble/  select/  stop/  tools/  report/
baseline/           pinned env + wrapper for the unmodified targetAsm.pl, plus an "instrumented" copy
                    (only change: keep per-iteration intermediates; diff documented)
bench/              simulation, truth sets, metrics, experiment configs, analysis notebooks
tests/              unit (pure functions), integration (tiny data with real KMA/SPAdes), regression vs baseline
docs/planning/      this document and decision records
```

---

## 5. Unresolved scientific questions (prioritised)

*Superseded by §9.3, which holds the current list. Kept for history.*

1. **What is the target set?** *Provisional answer: D2 (`detected-reference` default, `whole-db` baseline); to be compared experimentally.*
2. **What flank length is needed?** *Provisional answer: D3 (configurable, no default).*
3. **How much does B4 (dropping flank contigs at multi-context ARGs) cost in recovered flank,** and does graph-aware selection recover it without chimeras?
4. **Does iterative k-mer recruitment stay bounded in real, repeat-rich metagenomes?** With which safeguards (abundance cap, per-locus freezing)?
5. **Strategy A vs B vs C:** accuracy and cost trade-off, and the best N for B.
6. **k-mer support definition and parameters** (k, m or f, disjoint vs overlapping, solid threshold).
7. **Pair policy:** strict vs rescue-for-assembly vs rescue-and-propagate.
8. **Saturation definition:** recruited reads vs new k-mers vs flank gain (bp), with ε and patience.
9. **Assembler mode for targeted pools:** metaSPAdes vs default SPAdes vs MEGAHIT; contigs vs scaffolds.
10. **Contig validation thresholds and chimera detection** that are sensitive enough on simulated truth.
11. **Is targeted extension worth it vs full assembly (MEGAHIT) plus graph extraction?**

## 6. Benchmark design (proposal)

**Truth data, in tiers:**
- **T1, synthetic and controlled:** a handful of genomes and plasmids with known ARGs, with reads simulated by ART or InSilicoSeq at varied coverage. Designed scenarios:
  - an ARG in a single context
  - the **same ARG in 2–3 contexts** (chromosome + plasmid; two species)
  - an ARG flanked by IS26 or ISEcp1 or inside Tn3-family elements
  - integron cassette arrays
  - near-identical alleles in different contexts
  - a low-coverage host
- **T2, complex simulated:** simulated communities from known genomes with ARG positions annotated, or known genomes spiked into real metagenome background reads.
- **T3, real:** samples with matched long-read (Nanopore or HiFi) data as a reference; a subset of the paper's sewage samples; mock communities.

**Metrics, per true ARG instance:**
- recovered (y/n)
- **correct flank length** up- and downstream: contiguous aligned bp at ≥ 99% identity until the first misjoin
- misassembly/chimera count (metaQUAST-style)
- read recruitment precision and recall (the simulator knows each read's origin; positives = reads within X kb of the ARG)
- contexts recovered vs contexts present
- redundancy
- runtime, peak RSS, I/O and number of rounds

**Comparators:** the original Perl, compat, fixed, the k-mer variants, MEGAHIT and metaSPAdes full assembly, and (optionally) MetaCherchant, Sarand and ARGContextProfiler.

## 7. Phased plan

*Superseded in detail by §10.5 (milestones M0–M6). The phases below remain the overall roadmap.*

| Phase | Content | Milestone and acceptance |
|---|---|---|
| **0. Decisions and literature** | Answer the §8 questions. Get `ARGprofiler_human_microbiome`. Do a short literature review (GetOrganelle, Kollector, MetaCherchant, Sarand, ARGContextProfiler, PathRacer). Pin the baseline tool versions | Decision record written |
| **1. Baseline** | Containerised/conda env with exact versions; unmodified targetAsm.pl plus an instrumented copy that keeps intermediates. Tiny synthetic test set and a few real samples. Measure iterations, reads per round, time, memory, and the effect of B1 (PanRes vs detected ARGs) | Reproducible baseline numbers; per-iteration traces |
| **2. Benchmark harness** | Simulation (T1, later T2); truth annotation; metrics module | Baseline scored on T1 |
| **3. Python core + compat** | Orchestrator, config validation, ToolRunner, run dir and checkpoints, logging, KMA/SPAdes components | **Parity:** the same recruited read sets per round as Perl on test data. Contigs should be equal or near-equal (SPAdes multithreading may not be bit-identical [UNVERIFIED]) |
| **4. Fixes (ablation)** | Seed with detected ARGs, keep best round, validated + graph-aware selection, safety limits | Each fix measured individually on T1 and T2 |
| **5. k-mer recruitment** | Backend choice by profiling; strategies A/B/C; pair policies; abundance cap; parameter sweeps | Accuracy vs cost curves; recommended defaults with evidence |
| **6. Stopping modes and validation** | Saturation variants, flank length, fixed rounds; chimera flags | Stopping-rule comparison |
| **7. Real data and integration** | T3 evaluation, scaling, a drop-in Snakemake rule for ARGprofiler, docs and release | Paper-ready comparison |

**Testing throughout:**
- **unit:** flank computation, k-mer support counting, stop logic, config validation, with property-based tests for k-mer code
- **integration:** tiny data in CI with real KMA and SPAdes
- **regression:** against the frozen baseline outputs

## 8. Decide now vs keep open

*Most "decide now" items have provisional answers in §9.2. The "keep open" list stands.*

**Decide now (architecture-shaping):**
- the target-set semantics (Q1)
- Python version and packaging; whether compiled helpers or external k-mer tools are allowed
- the run-directory, manifest and checkpoint format
- the component interfaces with capability checks
- per-locus bookkeeping in the data model
- output formats (FASTA + GFA + TSV + per-round metrics)
- the baseline KMA version
- the benchmark truth-data strategy

**Keep open until evidence exists:**
- the default recruiter
- k and the support definition and thresholds
- the A/B/C default and N
- the pair policy
- saturation metric and ε
- assembler mode
- validation thresholds
- whether an abundance cap is needed
- the ReadStore implementation
- graph-first vs read-recruitment emphasis

## 9. Status after session 1 (2026-10-09)

The three categories below are kept strictly separate. Nothing in 9.2 is a scientific conclusion. Every provisional choice can be revised by benchmark evidence.

### 9.1 Confirmed findings (code inspection)

| # | Finding | Where |
|---|---|---|
| F1 | Both versions recruit against the **whole database**: PanRes 1 (14,078 genes) in the original, PanRes2-filtered (11,478) in human-microbiome. `mapstat.filtered` only gates whether the run happens | Snakemake rules; `targetAsm.pl` args |
| F2 | Mate rescue happens in both versions: fqgrep `-p` uses OR; the Perl `extractFastqById` normalises names and filters every file with the same ID set | `fqgrep.c:253`; human-microbiome `targetAsm.pl` |
| F3 | The human-microbiome extractor filters R1 and R2 independently. It can desynchronise pairs if mate names differ by anything other than `/1` `/2`. Nothing checks this | human-microbiome `targetAsm.pl` |
| F4 | Stopping metric = Σ `readCountAln` (mapstat column 14) of the recruitment round; the run stops on a non-strict increase | `countMatches`; KMA `ef.c` |
| F5 | The output is the **last** round, even when it is empty (B2) | `main` loop |
| F6 | Contigs are kept if they have any KMA hit to the original targets (B4, B5) | `matchAsm` |
| F7 | `.frag` column 1 holds the full contig sequence and column 7 the SPAdes name. KMA *appears* to store sequences in template orientation (needs a test) | KMA `assembly.c:updateFrags` |
| F8 | SPAdes 3.15.5: `-s` adds unpaired reads to the `pe1` library, so `--meta -1 -2 -s` is valid. Whether `--meta` works with single-end reads only is untested | SPAdes `options_parser.py`, `support.py` |
| F9 | KMA 1.4.9 and 1.4.12a are equivalent for the flags used (D7 evidence below) | KMA source diff |
| F10 | The SPAdes dir is reset each round in human-microbiome, but not on early-return rounds | human-microbiome `targetAsm.pl` |
| F11 | **VM resources:** 8 vCPU (1 thread/core), **7.7 GiB RAM** (≈6.3 GiB available), 4 GiB swap, **80 GB free disk**, Ubuntu 24.04, Python 3.12.3, Perl present. **Not installed:** conda/mamba, git, Java, KMA, SPAdes, BBTools, containers | `nproc`, `free`, `df` (2026-10-09) |

### 9.2 Provisional decisions

| # | Decision | Status |
|---|---|---|
| D1 | The human-microbiome `targetAsm.pl` is the primary baseline; the original is secondary | provisional |
| D2 | Target mode is configurable: `whole-db` (baseline), **`detected-reference` (provisional 2.0 default)**: PanRes reference sequences of the genes that pass the upstream filter, and later `detected-consensus`. **To be compared experimentally; restricting the DB is not assumed to be better** | provisional |
| D3 | Flank-length stop: implemented as an option (L up/downstream) with no default; tested later | provisional |
| D4 | Same four output files (`.fasta`, `.gfa`, `.frag.gz`, `.frag_raw.gz`) with the same names, formats and meaning. Everything else is additive | provisional |
| D5 | Short reads: paired-end (R1/R2 + optional singletons) primary, single-end supported | provisional |
| D6 | Benchmark data: 5 datasets × 5 samples, **not yet selected**. **No downloads without approval** | provisional |
| D7 | KMA 1.4.9, SPAdes 3.15.5 (bioconda) | provisional |
| D8 | **Reads arrive preprocessed** (trimming, QC and dedup are out of scope). ARGextender does input validation, pair consistency and singleton handling, and records preprocessing provenance (a user-supplied provenance file + checksums in the run manifest) | provisional |
| D9 | k-mer recruitment: BBDuk is the **first candidate backend**, not yet committed; adopted only after its behaviour is verified against a **pure-Python reference recruiter** on small data. k, matching k-mers and thresholds stay configurable | provisional |
| D10 | Modern Python CLI with named arguments. No exact `targetAsm.pl` compatibility; ARGprofiler integration via an edited Snakemake rule (a positional shim only if needed) | provisional |
| D11 | Keep all validated ARG-containing sequences and contigs; no merging of alleles by cluster; keep context and ambiguity information. Clustering is for downstream reporting | provisional |
| D12 | All thresholds configurable with documented defaults = the original values; baseline comparisons use the original values | provisional |
| D13 | Keep the complete final GFA. ARG-subgraph extraction is a possible later option if storage requires it | provisional |
| D14 | Development on the local VM; portable to the Dune server later. Threads, memory, tmp and output dirs are configurable. No hard-coded paths, scheduler assumptions or Dune-specific code. No fixed runtime budget; resource recommendations come from benchmarks | provisional |

D7 evidence [CODE: diff of the 1.4.9 vs 1.4.12a source]:
- **The flag semantics used by ARGextender are identical:** `-mrc` (`mrcheck`), `-1t1`, `-mem_mode`, `-ID`, the mapstat columns (`readCountAln` = column 14) and `kma index -m`.
- **`-proxi -0.7` (soft, negative value) takes the same branch** in `update_Scores` in both versions. 1.4.12a fixes only the *positive* (hard) `-proxi` branch.
- **1.4.12a also records template counts from `update_Scores*`** in `matched_templates`. The effect on multi-hit counts is [UNVERIFIED]; `.frag` column 2 is identical.
- **Empty input files** are handled differently, so the baseline must test an empty singleton file under 1.4.9.

D4 compatibility contract:

| File | Original meaning | 2.0 obligation |
|---|---|---|
| `<prefix>.fasta(.gz)` | scaffolds with ≥ 1 KMA hit to a target | same: only ARG-containing contigs, SPAdes-style headers, the same orientation convention (F7) |
| `<prefix>.gfa(.gz)` | whole last SPAdes graph | whole final graph (D13) |
| `<prefix>.frag.gz` / `.frag_raw.gz` | KMA output for final contigs vs targets (`-a -proxi -0.7`) | the same KMA call, so the format is identical by construction |
| empty-result case | empty or touched files | same |

Graph-neighbour contigs without an ARG hit, validation flags, flank lengths and per-round metrics go into **additional** files only.

D5 consequences:
- **Input layouts** `paired` and `single` are validated at start-up: files exist and are valid FASTQ, R1/R2 have equal counts and consistent mate names, an empty singleton file is allowed.
- **The pair policy applies only to paired data.**
- **Single-end assembler mode is open:** `--sc` (parity), SPAdes default mode, `--meta` (F8, untested) and MEGAHIT are candidates.
- **Single-end extends more slowly** (no mates), so caps and thresholds may need per-layout defaults. Benchmark single-end = R1 of the paired-end data.

### 9.3 Unresolved questions

**Before implementation** (they shape code or the first experiment):

| # | Question | My recommendation |
|---|---|---|
| U1 | **Round and pool semantics:** is the read pool *reset* to "reads matching the current target" every round (the original), or *cumulative*? | Reset on assembly rounds (the original's pruning). Pools between assemblies are monotone by construction. Cumulative as an option |
| U2 | **Output policy** when later rounds get worse or empty (B2) | `compat` = last round. `fixed` = last non-empty round (minimal fix). "Best round by validated flank length" as an experimental option |
| U3 | **What counts as a "validated ARG-containing contig"?** | Compat = any KMA hit. Always report ARG identity, coverage and strand per hit, then evaluate thresholds on truth |
| U4 | **Benchmark truth definitions:** positive-read window X kb, correct-flank identity (e.g. ≥ 99%) and stop-at-first-misjoin, multi-copy counting, circular replicons | Fix these in the evaluation spec before any baseline run |
| U5 | **Who generates the simulated reads** for a designed dataset, and with which simulator and preprocessing | You provide the reads (D8). I propose a simulation spec (§10.2) |
| U6 | **Software environment:** the VM lacks conda, git and Java | Approve a user-space micromamba + git install at the start of M0 (§10.5) |
| U7 | **Reproducibility tolerance:** SPAdes multithreading may not be bit-identical | Parity = identical recruited read sets per round; contigs compared by alignment |
| U8 | **Flank measurement conventions:** orientation, partial ARGs, contigs with several ARGs, circularity | Define in the evaluation spec together with U4 |

**Scientific questions answered by experiments, not before implementation:**
1. `whole-db` vs `detected-reference`: cost, specificity and flank recovery.
2. The cost of B4 at multi-context ARGs, and whether graph-aware selection recovers it without chimeras.
3. Whether expansion without assembly stays bounded in real metagenomes, and with which safeguards.
4. Strategy A vs B vs C, and the best N.
5. The k-mer support definition, k and thresholds.
6. Pair policy.
7. Saturation metric, ε and patience.
8. Assembler mode (paired-end and single-end); contigs vs scaffolds.
9. Validation thresholds and chimera detection.
10. Whether targeted extension is worth it vs full assembly + graph extraction.

---

## 10. Session 1 refinements

### 10.1 VM resources: implications
- **RAM (7.7 GiB) is the binding constraint.**
  - SPAdes gets `-m 6` at most (SPAdes `-m` is in GB).
  - Runaway pools (the `whole-db` baseline on large samples, or Strategy C without safeguards) could exceed it.
  - KMA in `-mem_mode` and BBDuk (Java `-Xmx`) fit.
  - Sample-wide k-mer counting (KMC) needs a bounded-memory mode.
- **Disk (80 GB):** a full 5 Gbp sample needs about 35–45 GB working space with today's pipeline. With preprocessed reads supplied (D8) it is about 11–15 GB uncompressed plus run intermediates, so **one full sample at a time**.
- **CPU (8):** parameter sweeps belong on mini datasets locally. Full-sample sweeps go to Dune later.
- Every resource is a CLI/config parameter (D14); nothing assumes these values.

### 10.2 Dataset suitability criteria (nothing selected or downloaded)

Benchmark datasets are not yet selected (D6 in 02). Criteria for judging candidates:
1. Acquired ARGs present, including plasmid-borne and multi-context copies.
2. **Complete** reference genomes, so true flanks are not cut at draft boundaries.
3. Read-origin truth.
4. Fits the VM.
5. Realistic background.
6. Relevance to the human microbiome.

**Synthetic development fixtures** (not benchmark data; see D15 in 02). Scenarios to cover:

| # | Scenario | Example (to confirm) |
|---|---|---|
| S1 | Single-copy ARG in one context | an acquired ARG on a chromosome |
| S2 | Plasmid ARG flanked by an IS element | e.g. *bla*CTX-M-15 + ISEcp1 on an IncF plasmid in *E. coli* |
| S3 | **The same ARG in two hosts or contexts** | e.g. a *bla*CTX-M on a plasmid in one host and on the chromosome in another |
| S4 | Class 1 integron cassettes (*sul1*, *aadA*) on several plasmids | — |
| S5 | Gram-positive Tn916-like *tet*(M)/*erm*(B) shared across species | *Enterococcus* + *Streptococcus* |
| S6 | Near-identical alleles in different contexts | e.g. *bla*TEM variants |
| S7 | Decoy genomes without ARGs, including relatives that share conserved genes | — |
| S8 | Coverage levels | e.g. ~5×, 15×, 50× per host |

### 10.3 Refined architecture: separating recruitment, scheduling and stopping

**Definitions:**
- **Round** = one recruitment pass over the full read set. This is the unit of cost and of "fixed iterations".
- **Target** = what reads are matched against:
  - `SequenceTarget`: sequences tagged by origin (seed ARG, contig, read)
  - `KmerTarget`: a k-mer set with origin and locus tags
- **Pool** = the read IDs (pairs kept together) recruited in the current round, with provenance: direct hit or mate, round, locus.

**The loop** (strategies A/B/C differ only in `schedule`):
```
T ← seeds (detected-reference | whole-db | consensus)
for r = 0, 1, 2, …:
    P ← Recruiter.recruit(reads, T, pair_policy)                # every round
    if Schedule.assemble_now(r):                                 # A: always; B: every N; C: never
        G ← Assembler.assemble(P)                                # contigs + GFA
        C ← Selector.select(G, seeds)                            # validated ARG contigs (+ graph neighbours, additive)
        T ← Recruiter.target_from_contigs(C)                     # resets T → pruning
    else:
        T ← Expander.expand(T, P, pair_policy)                   # grow T without assembly
    obs[r] ← Observer.observe(r, P, T, C if assembled)
    if StopPolicy.should_stop(obs) or SafetyLimits.exceeded(obs): break
if last round was not an assembly round: assemble + select once more
write outputs per OutputPolicy (U2); write per-round metrics and manifests
```

| Concern | Interface | Implementations (first → later) |
|---|---|---|
| Recruitment | `Recruiter` | `KmaRecruiter` (original flags); `KmerRecruiter[backend = python-ref \| bbduk]` |
| Expansion without assembly | `Expander` (recruiter-specific) | KMA: `ReadsAsTemplates` (recruited reads become the next KMA index). k-mer: `KmerUnion` with solid, abundance-cap and frontier filters |
| Pair handling | `PairPolicy` | `strict`, `rescue-for-assembly`, `rescue-and-propagate` (original); paired data only |
| Scheduling | `Schedule` | `EveryRound` (A), `EveryN(n)` (B), `AtEnd` (C) |
| Assembly | `Assembler` | `Spades(mode, k list, contigs\|scaffolds, threads, mem, tmp)` |
| Selection | `Selector` | `AnyKmaHit` (compat), `Validated(identity, coverage)`, `+GraphNeighbours` (additive output) |
| Stopping | `StopPolicy` (composable any/all) | `MaxRounds`, `Saturation(metric, ε, patience)`, `FlankLength(L)`; always-on `SafetyLimits` |
| Output | `OutputPolicy` | `last` (compat), `last-non-empty`, `best(metric)` |

**Observations by round type.** Stop criteria declare the observations they need, and the config validator rejects impossible combinations.

| Observation | Every round | Assembly rounds only |
|---|---|---|
| new reads, pool size, target size (bp or k-mers), growth ratio, time | ✓ | |
| contigs, validated ARG hits, flank lengths per hit, read-count metric of the original | | ✓ |

So `FlankLength` and flank-based `Saturation` are evaluated only on assembly rounds. **`FlankLength` + `AtEnd` (C) is rejected with an explanation.** Compat stopping (Σ `readCountAln`, strict increase) is reproduced exactly as one `Saturation` variant.

**Where the separation is not clean (by design, documented):**
1. **Assembly changes recruitment.** In A and B, assembly resets the target (pruning), so a "recruitment method" is always evaluated *together with* a schedule. Hence the factorial design in §10.4.
2. **Expansion depends on the recruiter:** k-mer sets vs sequences.
3. **The pair policy interacts with expansion:** whether rescued mates propagate.
4. **The output policy `best` needs a metric** that exists only on assembly rounds.

**Parameter calibration for fair comparisons.** KMA with `-mrc 0.25` on 150 bp reads needs ≥ ~38 aligned bp to recruit a read overhanging a contig end. A k-mer recruiter needs ≥ k + m − 1 bp of exact overlap. Comparing KMA vs k-mer recruitment at *matched reach* (e.g. k = 31, m ≈ 8) and at *default* settings separates "method" from "parameter" effects.

### 10.4 Feasibility of strategies A, B and C

| | A: assemble every round | B: assemble every N rounds | C: assemble once at the end |
|---|---|---|---|
| **Technically feasible?** | Yes; it is the original | Yes | Yes. Implemented as B with N = ∞, so no extra code path |
| **With KMA** | yes (baseline) | yes, via `ReadsAsTemplates`: index the pool reads as templates. Practical up to ~10⁶ templates [UNVERIFIED cost; measure] | same as B; the index grows every round |
| **With k-mers** | yes (`target_from_contigs` = contig k-mers) | yes (natural) | yes (natural) |
| **Pruning of off-target reads** | every round | every N rounds | **none until the end** |
| **Main scientific risk** | Assembly breaks at repeats lose flanks (B4); cost of many assemblies | Off-target growth between assemblies; choice of N | **Runaway growth through repeats; no flank-based stopping; one large final assembly (RAM on this VM)** |
| **Flank-length stop** | yes | yes (at assembly rounds) | **no** (proxy only) |
| **Expected role** | reference / robust | likely sweet spot (a hypothesis) | measures "pure recruitment" behaviour; requires SafetyLimits |

**Conclusion:** all three are feasible to *run*, with two firm caveats:
- **C cannot use the flank-length stop.**
- **C must always run with safety limits** (max pool reads, max target size, growth ratio, max rounds), or it can exhaust RAM on this VM.

Making B/C available for KMA (`ReadsAsTemplates`) completes a **recruiter × schedule factorial**. That is what lets us attribute effects to the recruiter vs to the schedule. The KMA B/C variant should be treated as experimental; it has not been tried before as far as I know.

### 10.5 Recommended first milestones (no 2.0 code yet)

**M0, setup and specs** (approval needed for installs and genome downloads):
- user-space **micromamba** env with KMA 1.4.9, SPAdes 3.15.5, Perl, Python 3.12; **git** for version control; Java + BBTools 39.01 only when M2 starts (~2–3 GB disk)
- evaluation spec answering U4/U8
- designed mini-community: genome list + simulation spec (S1–S8)
- choice of evaluation tools (e.g. minimap2/QUAST for flank correctness)

**M1, baseline characterisation on the designed mini-community** (reads provided by you):
- **Runs:** `targetAsm.pl` (human-microbiome version) × target {`whole-db`, `detected-reference`} × layout {PE, SE}, i.e. 4 runs; minutes to < 1 h each on the VM.
  - `detected-reference` needs **no script change**: pass a FASTA of the detected genes as the target argument.
- **Instrumented copy** (in this project, not `references/`): the only change is to keep the per-iteration intermediates. Diff documented.
- **Small evaluation scripts:** true ARG positions and flanks, read-origin labels, then:
  - per-round recruitment precision and recall
  - ARGs recovered
  - correct flank length
  - misjoins
  - runtime and peak memory
- **Questions M1 answers:**
  - Does B2 (output from the last round, possibly empty) actually occur?
  - How large is B4 (flank loss at multi-context ARGs, S3)?
  - What is the cost and specificity of `whole-db` vs `detected-reference`?
  - Does R1/R2 stay in sync (F3)?
  - Does an empty singleton file work under 1.4.9?
  - Contig orientation (F7)
  - Single-end behaviour under `--sc`
- **Acceptance:** every result reproducible from one command with pinned tools; metrics computed against truth.

**M2, k-mer recruitment verification:**
- pure-Python reference recruiter
- BBDuk behaviour checks on the mini data: `mm`, `mkh`/`mkf`/`mcf`, pair handling (`rieb`), determinism (`ordered`), throughput
- BBDuk adopted only if it matches the reference

**M3, 2.0 skeleton + `compat` profile:**
- orchestrator, config validation, run dir and checkpoints, logging, KMA/SPAdes components
- **parity with M1** (identical recruited read sets per round)

Then fixes as ablations (M4), then strategies A/B/C, pair policies and stopping modes (M5) on the mini-community, then the benchmark samples (M6, after dataset selection and your approval).

---

## 11. Session 2 evidence (2026-10-16, supervisor feedback)

Decisions based on this evidence are in `02_development_plan.md` (D19–D24, §7.5–7.6). Nothing was downloaded except public metadata, READMEs and small source files into a scratch folder.

### 11.1 PanRes releases [CONFIRMED: Zenodo API metadata and READMEs]

All versions belong to one Zenodo concept (DOI 10.5281/zenodo.8055115).

| Version | Record | Released | Nucleotide genes | Notes |
|---|---|---|---|---|
| 1.0.0 | [8055116](https://zenodo.org/records/8055116) | 2023-08-24 | 14,078 | `PanRes_genes_v1.0.0.fa`, `PanRes_data_v1.0.0.tsv` |
| 1.0.1 | [10091602](https://zenodo.org/records/10091602) | 2023-11-27 | 14,078 | Used by the original ARGprofiler config |
| 1.0.2 | 13885013 | 2024-10-05 | 14,078 | |
| 1.1.0 | [18606078](https://zenodo.org/records/18606078) | 2026-02-11 | 11,717 | Prodigal re-filtering: only single complete coding sequences kept; removed genes listed in `panres_v1.1.0_removed_genes.txt`; clusters recomputed |
| 2.0.0 | 20595257 | 2026-06-22 | (not checked) | Structure-informed release |
| 2.1.0 | [22876216](https://zenodo.org/records/22876216) | 2026-10-05 | 11,717 | Changes listed are structural only (low-confidence structures and HMMs removed). CC BY 4.0. Web: https://panres.rambio.dk/ |

- **Metadata format changed in v2.x:** `PanGenes.tsv` (`PanGene`, `has_length`, `member_of_PanGeneCluster`, `is_from_database`, `same_as_OriginalGene`, `is_discarded`, resistance mechanism/class/phenotype, `ResistanceType`) and `PanProteins.tsv` (`is_ecoli_homolog`). v1.x used `panres_annotations.tsv`, from which ARGprofiler builds its gene-length table (`grep gene_length … | cut -f1,3`).
- **`panres2_filtered`** (human-microbiome pipeline, 11,478 genes) is PanRes v2.0 without E. coli homologs (user, 2026-10-16), consistent with 11,717 − 239.
- **Unverified:** identity of the v2.0.0 and v2.1.0 gene FASTAs; stability of `pan_N` names across versions; whether `is_discarded` genes are in the FASTA.

### 11.2 KMA read counts [CONFIRMED: KMA 1.4.9 source]

- `readCountAln` is incremented in KMA's assembly step (`assembly.c`), for each read that realigns to the template and passes the minimum length, coverage (`mrcheck`) and score checks.
- Mapstat rows (`-ef`) are printed only for templates passing `ID_t` (`-ID`) and the depth threshold, the same condition as `.res` rows (`runkma.c`). The original's Σ `readCountAln` therefore ignores reads on templates below 50% consensus identity.
- `.res` has no read-count column (header: Template, Score, Expected, Template_length, Template_Identity, Template_Coverage, Query_Identity, Query_Coverage, Depth, q_value, p_value).
- `-tsv <mask>` can output `Read_Count_Aln` (and `Read_Count_Map`) per template without the extended mapstat (`tsv.c`).
- **Unique IDs in `.frag.gz` differ from Σ `readCountAln`:**
  1. Mates share a name after the first-word cut, so unique IDs count fragments with ≥ 1 matching mate.
  2. `.frag` includes reads on templates that fail `-ID 50`.
  3. `.frag` is written at the mapping stage, before the assembly-stage realignment.
- **`-ef` cost [inference]:** the counts are computed during assembly regardless, so `-ef` mainly adds one output row per passing template; the saving from dropping it is expected to be negligible. To be timed in M2.

### 11.3 SPAdes strain graph [CONFIRMED: SPAdes 3.15.5 source]

- `strain_graph.gfa` is produced by `GetPreliminaryStageOutput()` (`projects/spades/pipeline.cpp`), which is added only when `two_step_rr && rr_enable` and `use_intermediate_contigs` hold. `meta_mode.info` sets `two_step_rr true` and `use_intermediate_contigs true`; `config.info` sets both false; `mda_mode.info` (`--sc`) does not enable them. **So only `--meta` runs write a strain graph.**
- Stage order: raw simplification → preliminary simplification → preliminary pair-info count, distance estimation and repeat resolution → output (`strain_graph` + preliminary contigs) → second-phase setup → full simplification → … → repeat resolution → final outputs.
- `spades.py` copies `strain_graph.gfa` from the final k iteration's directory (`spades_stage.py` output list).
- `spades.py --stop-after` (hidden) accepts only `ec`, `as`, `k<int>`, `mc` (`options_parser.py`), i.e. it stops after a whole k iteration. There is no option to stop right after the strain graph is written.

### 11.4 sylph [docs]

- Documented default subsampling rate `c = 200`; minimum coverage for bacterial genomes > 0.01–0.05×; `sylph query` reports genomes above 90% ANI by default ([what sylph can and cannot do](https://sylph-docs.github.io/sylph-can-cannot/)).
- The documentation pages read do not cover short reference sequences, minimum k-mer thresholds or k-mer size; these are to be checked if E15 starts.

## 12. Session 3 evidence (2026-10-21, scope narrowing)

Decisions based on this evidence are in `02_development_plan.md` v3 (D34, D36, §3, §7). Sources were re-downloaded read-only into a scratch folder: both ARGprofiler repositories (HEAD) and KMA from Bitbucket at tag `1.4.9` (the pinned version) and `master` (1.6.19). Nothing was run.

### 12.1 Origin of the final `.frag.gz` and `.frag_raw.gz` [CODE: human-microbiome `targetAsm.pl`; KMA 1.4.9 `runkma.c`]

- Each iteration runs KMA twice with the **same output prefix** (`$kma_out`): recruitment (`-i reads -t_db $db.target … -ef`) and then selection (`-i scaffolds.fasta -t_db $db -ID 50 -na -nc -a -proxi -0.7`).
- `$db` is the index of the **initial target FASTA** built once at start-up (in the pipeline: all of `panres_genes.fa` = `panres2_filtered`); `$db.target` is the per-iteration index of the current target. Selection therefore always maps contigs against the initial database.
- The selection run overwrites the recruitment run's `.frag.gz`. KMA opens `.frag_raw.gz` only when `-a` is given (`if(print_all)` in `runkma.c`), and only the selection run uses `-a`.
- The selection run has no `-ef`, so `.mapstat` still comes from the recruitment run; this is what `countMatches` reads for the stop rule.
- **Therefore the final `<prefix>.frag.gz` and `<prefix>.frag_raw.gz` describe mappings between the output contigs (queries) and ARG reference genes (templates), not the recruited reads.** `.frag.gz` holds each contig's assigned hit; `.frag_raw.gz` all hits reported under `-a`. `matchAsm` takes column 1 (contig sequence) and column 7 (contig name) of `.frag.gz` to write the next target, consistent with §1.3 step 8.
- This corrects the interpretation proposed in session 3's first proposal ("reads that map to the output contigs"), which was not in this file.

### 12.2 B13: final outputs from different iterations [CODE, behaviour UNVERIFIED by running]

| Situation in the last iteration | `.fasta` | `.gfa` | `.frag.gz` | `.frag_raw.gz` |
|---|---|---|---|---|
| Normal | this iteration's selected scaffolds | this iteration | this iteration's selection | this iteration's selection |
| No reads recruited (early return before `rm -rf $SPAdes_out`) | **empty** | **previous** iteration's graph | **this** iteration's recruitment run (reads vs contig target) | **previous** iteration's selection |
| Reads recruited but no scaffolds | **empty** | this iteration (if SPAdes wrote a graph) or none | **this** iteration's recruitment run | **previous** iteration's selection |

In the abnormal cases, `.frag.gz` changes meaning (reads instead of contigs) and the files no longer belong to one assembly. Related to B2 and B6. To be confirmed on fixtures in M2.

### 12.3 Downstream use of the four outputs [CODE]

- No rule in `genomicepidemiology/ARGprofiler` or `MathildeDue/ARGprofiler_human_microbiome` reads `.fasta`, `.gfa`, `.frag.gz` or `.frag_raw.gz` from ARGextender. They are final outputs, listed in `rule all` of `Snakefile_initial.smk` (human-microbiome) and commented out in `Snakefile`.
- The rule `ARG_extender_paired_reads` (human-microbiome) passes `iter = 25`, 20 threads, `prerequisites/db_panres/panres_genes.fa`, and the uncompressed `*_1.dedup.fastq`, `*_2.dedup.fastq`, `*_singleton.dedup.fastq`; it gzips `.fasta` and `.gfa` afterwards and touches `_check_file_ARG.txt`. If `mapstat.filtered` has no data row, it touches empty outputs instead.
- `env/argextender.yaml` (human-microbiome) pins `kma=1.4.9` and `spades=3.15.5`, plus an unpinned `fqgrep` that the current script no longer uses.
- `panres2_filtered_gene_sequences.fasta` and `panres2_filtered_metadata.tsv` are committed in `prerequisites/manual_panres/` of the human-microbiome repository.

### 12.4 KMA with short read templates (for V1) [CODE: KMA 1.4.9 and 1.6.19; behaviour UNVERIFIED by running]

- **`-ID` does not filter `.frag.gz`.** Frag lines are written by `updateFrags` inside the per-template assembly functions (`assembly.c`); the `ID_t <= id && Depth_t <= depth` check in `runkma.c` comes afterwards and gates only `.res`, `.mapstat` (`-ef`), consensus, matrix and VCF output. Consistent with §11.2 point 2.
- **A significance test gates `.frag.gz`.** A template is assembled (and its reads written to `.frag`) only if `p_value <= evalue && read_score > expected` (or `read_score >= scoreT * t_len`, depending on the comparison mode). `expected` scales with template length relative to total database length. Whether a 150 bp read template supported by one or two reads passes this test is the main open risk for read-to-read recruitment.
- **`-1t1`:** each query is assigned to one template. A pool read that is also a template maps to its own copy.
- **Names:** the recruitment step uses query names (`.frag` column 7, first whitespace token); template names are only provenance.
- **Not determined from source:** index time and memory as a function of the number of templates.


## 13. SPAdes 4.3.0 compatibility check (2026-10-21)

A limited compatibility investigation requested by the user, not an assembler benchmark. Decisions are in `02_development_plan.md` (D38, D43). Sources: SPAdes 3.15.5 and 4.3.0 release tarballs (source reading); SPAdes 4.3.0 from bioconda (linux-aarch64) in a separate probe environment, run on synthetic data only.

### 13.1 Releases [CONFIRMED: git tags, bioconda, changelog]
- Latest stable release: **4.3.0** (15 June 2026). Releases since 3.15.5: 4.0.0 (2024-06-03), 4.1.0 (2025-02-21), 4.2.0 (2025-05-02), 4.3.0.
- bioconda has linux-64 **and linux-aarch64** builds of every 4.x release; 3.15.5 only linux-64.
- Changelog items relevant here: native aarch64 support and "faster graph simplification" (4.0.0); GFA v1.2 as the default graph format (4.0.0); reduced RAM in distance estimation and repeat resolution (4.1.0); a `--frugal` memory-saving mode, new exit codes, "fixed GFA reading for ARM" (4.3.0).

### 13.2 Strain graph [CONFIRMED: source; probe run]
- `strain_graph.gfa` is still produced by `GetPreliminaryStageOutput()` in `projects/spades/pipeline.cpp`, in the same stage order as 3.15.5: raw simplification → preliminary simplification → preliminary pair-info, distance estimation and repeat resolution → output (strain graph + preliminary contigs) → second-phase setup → full simplification → final repeat resolution. The only code differences in that function are stage-registration style, a new wastewater stage, and mismatch correction being skipped in `--frugal` mode.
- `meta_mode.info` and `simplification.info` are **byte-identical** between 3.15.5 and 4.3.0. `config.info` only adds new switches (`sewage`, `gfa11`, `frugal`) and comments out PacBio constants. The simplification *parameters* are therefore unchanged; the *implementation* changed ("faster graph simplification"), so identical graphs are not guaranteed.
- `spades.py` still copies `strain_graph.gfa` from the last k iteration. The probe log shows two-step repeat resolution enabled only in the last iteration (K87), as in 3.15.5.
- The strain graph contains only `S` and `L` records in both versions (no paths), so the GFA v1.2 change does not affect it apart from the new `H` header line.

### 13.3 Output and CLI compatibility [CONFIRMED: source; probe run]
- Every option of the legacy SPAdes command (`--only-assembler`, `-k 21,33,55,87`, `-t`, `-o`, `--meta`, `-1`, `-2`, `-s`, `--sc`) exists in 4.3.0. `--meta` with a singletons file runs. Output names (`scaffolds.fasta`, `contigs.fasta`, `assembly_graph_with_scaffolds.gfa`, `strain_graph.gfa`, `spades.log`) are unchanged. `--stop-after` still accepts only `ec`, `as`, `k<int>`, `mc`.
- **Final graph format changes by default.** 4.3.0 writes GFA v1.2: an `H VN:Z:1.2` header, jump links for scaffold gaps, and `P` lines with `;` between gapped steps. 3.15.5 writes no `H` line and splits gapped paths into segments (v1.1 behaviour). `--gfa11` restores v1.1 path writing, but with an added `H VN:Z:1.1` line. On the probe case, scaffolds were identical with and without `--gfa11`.
- Python ≥ 3.8 is required; the pipeline env is unaffected unless its SPAdes pin changes.

### 13.4 Probe runs (synthetic, SPAdes 4.3.0, aarch64, 1 thread) [CONFIRMED: run]
- Fixture #1 (one ARG context, 3,000 pairs): runs in about a second; strain graph, simplified graph and final graph are each one 29,998 bp segment. A single error-free context cannot show differences between graph stages.
- Scratch two-context case (the same `pan_27` in two random 17 kb replicons, 30×, error-free; not committed): all three graphs have **5 segments and 4 links**: the 876 bp ARG segment linked to four flank segments (6.1–9.1 kb). The final scaffolds are **5 separate sequences**, and only the 876 bp ARG scaffold contains the ARG.
  - **This reproduces B4 on synthetic data:** the legacy rule (keep scaffolds with a hit to an ARG) would keep only the ARG scaffold and drop both contexts' flanks, so the next round recruits against the bare ARG.
  - A one-link graph neighbourhood recovers both contexts. In this error-free case the strain graph equals the final graph, so the benefit here comes from **using the graph neighbourhood at all**, not from the strain graph specifically. Differences between the strain graph and the final graph should appear only with sequencing errors, variants or repeats; that is for M-sg.
- No runtime or memory comparison with 3.15.5 was possible: 3.15.5 does not run on this VM, and toy assemblies are too small to measure.

## 14. KMA 1.4.9 vs newer releases (2026-10-21)

Basis for D7/D44 (KMA 1.6.18 for ARGextender 2.0, 1.4.9 for the baseline). Sources: bioconda file listing, Bitbucket tags and commits, KMA source at 1.4.9 and 1.6.19 (`master`).

- **Releases:** 1.6.19 tagged 2026-10-20 ("Fixed error in overlapping hits"), not yet on bioconda; 1.6.18 (2026-10-02, "Fixed inconsistent results with soft proxi and mem_mode") on bioconda for linux-64 and linux-aarch64 since 2026-10-04. Eight releases between May and October 2026.
- **Changes since 1.4.9 that may affect legacy commands** (commit messages): soft `-proxi` together with `-mem_mode` (2026-06-26 and 2026-10-02; the legacy selection uses `-proxi -0.7`), separating multiple hits from one query (2026-09-18), overlapping hits (1.6.19), empty input sequences (2026-09-01), `bpTotal` added to the mapstat (2025-11-25).
- **Interface [CODE, 1.4.9 vs 1.6.19]:** every flag of the legacy commands exists in both (`-i -o -tmp -t_db -mem_mode -1t1 -mrc -ID -na -nc -ef -a -proxi -t`, `kma index -m`). The `.frag.gz` record (`updateFrags` in `assembly.c`) and the `-ef` mapstat header and row format (`ef.c`) are identical; column 14 is still `readCountAln`, so the Perl stop rule works unchanged.
- **Smoke test [RUN, aarch64, synthetic]:** the legacy recruitment command on fixture #1 against the 20-gene subset gave the same 218 recruited read IDs and the same Σ `readCountAln` (218) with 1.4.9 and 1.6.19. A single-context, error-free fixture cannot show the changed behaviours; an ambiguous/overlapping-hit fixture is planned for the KMA-version control (02 §10.5 control 5).

## 15. Legacy stopping bug (M2 pilot, 2026-10-23) [CONFIRMED: code and runs]

- **Code** (both vendored scripts, main loop): `if($prev_matches < $matches) { … } else { $reAsm = 0; }` followed by `if(0 < $iter) { --$reAsm; }`. After a plateau `$reAsm` becomes −1, which is true in Perl; it only decreases further, so `while($reAsm)` never ends unless the target becomes empty. With `iter < 0` there is no decrement and the plateau stop works. §1.4's description of the stop rule (and plan §3 point 6 before v3.11) assumed the intended behaviour.
- **Runs** (jobs 179902, 179903; synthetic F2–F4): the first iteration without improvement came at loop iteration 3 (F2) or 2 (F3, F4); the runs then repeated one identical iteration 916–1,052 times until the 1-hour Slurm limit, writing no final outputs (they are written after the loop). Runs whose `readCountAln` rose in every iteration (F5; F3/F4 with KMA 1.6.18) stopped at the cap (1 + 25 iterations).
- **Mechanism of the plateaus (B4):** in F3 (two contexts) and F4 (near-identical alleles) SPAdes breaks the assembly at the ARG (the ARG segment has two links at each end). KMA 1.4.9's contig selection keeps only the bare ARG scaffold, so recruitment repeats itself; KMA 1.6.18 also selects the flank scaffolds that overlap the ARG by ~87 bp, so recruitment grows, but the flanks stay on separate scaffolds (correct ARG flank 0–3 bp). F2 stops growing at the IS repeat (2,076 bp).
- **Correction** (comparator only): `if(0 < $iter && 0 < $reAsm)`; `legacy/corrected/README.md`.

