# ARGextender 2.0: consolidated development plan

> **ARCHIVED.** This is version 2 of the plan (2026-10-16), kept unchanged for the record. It is superseded by version 3 in [`../02_development_plan.md`](../02_development_plan.md) (2026-10-21).

Version 2 · 2026-10-16 (supervisor feedback incorporated; see §15 change log) · Status: **approved plan; no code written**

This document is the **single source of truth** for decisions and the roadmap. `01_initial_investigation.md` is the evidence record: the code analysis, bug list and literature notes. Where the two differ, this document wins.

**Labels used throughout:**

| Label | Meaning |
|---|---|
| **[CONFIRMED]** | Verified by inspecting code or the environment (evidence in 01) |
| **[DECIDED]** | Provisional decision agreed with the user. Revisable on evidence |
| **[DEFAULT]** | Recommended provisional default, pending user approval (§5) |
| **[EXPERIMENT]** | Deliberately left open, to be decided by benchmarking (§6) |

---

## 1. Objective and scope

**Objective [DECIDED].** Redesign ARGextender in Python as a modular framework for recovering the genomic flanks of ARGs from short-read metagenomes. Not a line-by-line translation of the Perl script. The legacy Perl ARGextender is the **baseline**. The redesign must let us compare recruitment methods, assembly schedules, pair policies and stopping rules **without presupposing which is best**.

**Priorities [DECIDED, 2026-10-16], in order:**
1. Establish and benchmark the original Perl ARGextender baseline.
2. Develop a Python implementation that reproduces the original behaviour.
3. Investigate detected-reference vs whole-database recruitment.
4. A proof of concept for strain-graph-based intermediate recruitment (§7.5).
5. Compare alternative recruitment and stopping strategies.
6. sylph-based ARG containment as a possible additional experiment (§7.6).
7. Further optimisations only when earlier results justify them.

**The Perl implementation remains the scientific baseline.** Every proposed improvement is evaluated against it under comparable conditions: the same reads, the same database file and the same thresholds.

**In scope:**
- target selection
- iterative read recruitment
- targeted assembly
- contig selection and validation
- stopping
- outputs compatible with ARGprofiler
- evaluation framework
- benchmark harness

**Out of scope:**
- read download, trimming, QC and deduplication (reads arrive preprocessed)
- the rest of ARGprofiler
- long reads
- Dune-specific deployment or scheduling

---

## 2. Terminology (fixed for all code and docs)

| Term | Definition |
|---|---|
| **Recruitment round** | One pass over the full input read set that selects reads matching the current target. The unit of recruitment cost and of "fixed number of rounds" |
| **Assembly cycle** | One assembly of the current read pool, followed by contig selection/validation and (usually) a target update. A cycle happens *after* a round when the schedule says so |
| **Schedule** | The rule deciding after which rounds a cycle runs: **A** = after every round; **B** = after every *N* rounds; **C** = only after the final round |
| **Seeds** | The initial ARG sequences (from the target mode) |
| **Target** | What reads are matched against in a round: sequences (seeds, contigs, strain-graph segments or reads) or a k-mer set |
| **Pool** | The read pairs/singletons recruited in the current round, with provenance (direct match / mate, round) |
| **ARG hit** | An alignment of a seed ARG to an assembled contig, with identity, coverage, coordinates and strand |
| **Valid assembly** | A cycle result with ≥ 1 contig selected as ARG-containing (§9) |
| **Profile** | A named, frozen parameter set: `legacy` (Perl run as-is), `compat` (Python re-implementation of the legacy behaviour, bugs included), `v2` (redesign defaults) |

**Legacy mapping [CONFIRMED]:**
- In the Perl script every round is followed by a cycle (schedule A), so its `iter` argument counts cycles, which equal rounds.
- `iter = N > 0` allows **1 + N** cycles in total.
- `iter = -1` means unlimited.

---

## 3. The baseline

**What the baseline is [DECIDED]:** `prerequisites/ARGextender/targetAsm.pl` from `MathildeDue/ARGprofiler_human_microbiome` (commit `d1b6a152`). The original `genomicepidemiology/ARGprofiler` script is a secondary reference.

**Legacy behaviour that matters for comparisons [CONFIRMED], details in 01 §1–2:**
1. **Recruits against the whole database it is given.** In the pipeline that is all of PanRes2-filtered; `mapstat.filtered` only gates the run.
2. **KMA recruitment:** `-mem_mode -1t1 -mrc 0.25 -ID 50`; mates are treated as independent reads.
3. **Mate rescue** via name-based extraction. The human-microbiome version can desynchronise R1/R2 when mate names differ by anything other than `/1` `/2`.
4. **SPAdes 3.15.5:** `--only-assembler -k 21,33,55,87`; `--meta` for paired-end (with `-s` singletons), `--sc` for single-end. Assembly is from scratch each cycle.
5. **Selection:** every scaffold with any KMA hit (`-ID 50 -a -proxi -0.7`) to the original targets becomes the next target and the output.
6. **Stop:** Σ `readCountAln` of the recruitment round is not strictly greater than the previous round, **or** the target is empty, **or** the `iter` cap is reached.
7. **Output = last cycle, even if empty**, plus the whole last SPAdes GFA, `.frag.gz` and `.frag_raw.gz`. Intermediates are deleted.

**Databases for the baseline [DECIDED]:** see D19. Comparisons with the original behaviour use `panres2_filtered`. The baseline is also run on the new database wherever a new analysis is compared with it.

**How it is run [DEFAULT]:** a **legacy harness** executes an unmodified, vendored copy of the script. The copy is Apache-2.0, kept with its LICENSE and a checksum. The harness runs it in an isolated work directory with pinned tools and captures logs, runtime, memory and tool versions. An **instrumented variant** that keeps per-round intermediates is produced at run time from a documented patch, so the vendored file stays pristine. The `references/` copies are never modified.

---

## 4. Consolidated decisions

### 4.1 Decided (provisional; revisable on evidence)

| ID | Decision |
|---|---|
| D1 | Baseline = the human-microbiome `targetAsm.pl` (§3) |
| D2 | **Target modes:** `whole-db` (legacy/baseline), **`detected-reference`** (v2 default: PanRes reference sequences of the genes passing the upstream filter), `detected-consensus` (later). **Compared experimentally (E1); restriction is not assumed better.** Detected targets can come from three inputs: ARGprofiler's upstream `mapstat.filtered` (reused, not recomputed), a user-supplied gene-ID list or FASTA, or the built-in `detect` step (standalone use). Every detected ID must exist in the database FASTA, otherwise the run stops with a clear error |
| D3 | Flank-length stopping is implemented as an option with **no scientific default** |
| D4 | **Output contract:** the same four files as legacy (`<prefix>.fasta`, `.gfa`, `.frag.gz`, `.frag_raw.gz`) with the same formats and meaning. New information goes in additional files |
| D5 | Short reads; paired-end (R1, R2, optional singletons) primary; single-end supported |
| D6 | **Benchmark design: 5 datasets × 5 samples = 25 samples. Datasets not yet selected** (supersedes the earlier dataset-specific decision) |
| D7 | KMA 1.4.9 and SPAdes 3.15.5 (bioconda) |
| D8 | **Reads arrive preprocessed.** ARGextender validates inputs and pair consistency, handles singletons, and records preprocessing provenance |
| D9 | **k-mer recruitment:** comes **after** the strain-graph proof of concept (D21), narrowed to what those results leave open. A pure-Python reference recruiter is built first. BBDuk is a candidate fast backend, adopted only after its behaviour matches the reference. k, matching thresholds and support definition are configurable |
| D10 | Modern Python CLI with named arguments; no `targetAsm.pl` CLI compatibility. ARGprofiler integration via an edited Snakemake rule (a positional shim only if needed) |
| D11 | Keep all valid ARG-containing contigs; no allele merging by cluster. Keep context and ambiguity information |
| D12 | All thresholds configurable, documented defaults = legacy values. Baseline comparisons use legacy values |
| D13 | Keep the complete final GFA. ARG-subgraph extraction is a possible later option |
| D14 | Develop on the VM (8 vCPU, 7.7 GiB RAM, 80 GB disk). Portable Linux. Threads, memory, tmp and output dirs configurable. No hard-coded paths or scheduler assumptions |
| D15 | **Small synthetic test fixtures** are used for correctness during development. They are separate from benchmark datasets and **never used for scientific claims** |
| D16 | The **baseline keeps legacy KMA-based selection**. v2 additionally records ARG identity and coverage per contig, distinguishes complete and partial matches, and keeps all valid ARG contigs |
| D17 | v2 **preserves the last valid assembly** (never replaces results with an empty or failed cycle) |
| D18 | Incremental development with acceptance criteria per milestone. User approval before each milestone starts |
| D19 | **Databases (two roles):** (1) **`panres2_filtered`**: PanRes v2.0 without E. coli homologs, 11,478 genes (the file used by the human-microbiome pipeline), for comparisons with the original Perl behaviour; (2) **PanRes v2.1.0** nucleotide genes (`panres_genes.fa`, 11,717 genes), filtered the same way (E. coli homologs removed; **all resistance types kept**: antimicrobial, biocide, metal), for new analyses. If the v2.1.0 gene sequences turn out identical to v2.0.0 (checksum check at download), one database serves both roles. Every run records the database version and SHA-256. Detection and recruitment always use the same database file. Cross-version comparisons match genes by sequence, not by name |
| D20 | **Read counters and stopping:** compat mode keeps the original Σ `readCountAln` (KMA `-ef` mapstat) stopping rule. Every round records: matched reads (unique IDs in `.frag.gz`), newly recruited reads, mate-rescued reads, pool size, plus the `readCountAln` sum in compat mode. Unique `.frag` IDs and newly-recruited counts are added as alternative stopping metrics and compared experimentally (E6). The cost of `-ef` is a timing check in M2, not an experiment |
| D21 | **Strain-graph-based intermediate recruitment** is the next research priority after the compat core. It starts as a small proof of concept on existing `strain_graph.gfa` files (segment extraction, no contigger), before any larger graph module (§7.5). It is not assumed to make assembly faster |
| D22 | **MEGAHIT** stays a possible alternative and a full-assembly comparator (E13), not a development priority |
| D23 | **sylph** is investigated only as a possible method for initial ARG screening/selection, not as a replacement for KMA recruitment (sylph returns no read IDs). A small proof-of-concept comparison with KMA detection is a low-priority optional experiment (E15) |
| D24 | **Geneious** is an optional tool for manual inspection and validation (ARGs, flanks, alignments, coverage). It is not a dependency of ARGextender and not part of the automated evaluation |

### 4.2 Contradictions and gaps resolved by this consolidation

| # | Issue | Resolution |
|---|---|---|
| C1 | 01 recorded a specific benchmark data source (old D6); now datasets are unselected (5 × 5) | Old D6 superseded by new D6 |
| C2 | 01 §10.5 planned M1 on a "designed mini-community" with user-provided reads | The designed community is reclassified as **development fixtures we generate** (D15). User-provided reads are reserved for the 25 benchmark samples |
| C3 | Legacy outputs the *last* (possibly empty) cycle, but D17 requires the last *valid* one | Output policy is a parameter: `legacy` and `compat` = `last` (for parity); `v2` = `last-valid` |
| C4 | "Fixed iterations" was ambiguous (legacy `iter` counts cycles) | Separate parameters `max_rounds` and `max_cycles`. Legacy `iter = N` maps to `max_cycles = 1 + N` under schedule A |
| C5 | "Strict paired-end recruitment" was not defined | Two strict variants are defined (§7.3); both implemented |
| C6 | `detected-reference` needs the upstream detection result, but inputs are "preprocessed reads" | **Gap.** See P3: either accept a precomputed `mapstat.filtered`, or run a built-in detection step |
| C7 | Selection: legacy "any KMA hit" vs v2 complete/partial classes | Selection membership stays legacy (D4 meaning of `.fasta`). Classification is added (§9) |
| C8 | Which reference database? | **Resolved by D19** (two roles; P4 retired) |
| C9 | 01 §6 truth tiers T1–T3 assumed specific data | Replaced by truth-availability tiers (§10) |
| C10 | 01 §7 phases and 01 §10.5 milestones | Replaced by the roadmap (§12) |
| C11 | Version 1 put k-mer recruitment (old M5) next after the compat core | The strain-graph proof of concept now comes first (D21); k-mer work is conditional on its results |
| C12 | D5 requires single-end support, but SPAdes writes `strain_graph.gfa` only in `--meta` mode (two-step repeat resolution); the original assembles single-end reads with `--sc` | Strain-graph mode is **paired-end only** at first. Whether single-end reads can be assembled with `--meta` is a small test (E10) |
| C13 | Strain-graph recruitment could be mistaken for a replacement of schedules B/C | It still assembles every cycle: it is schedule A with a different target source (graph segments instead of selected scaffolds). B/C remain separate options |
| C14 | Unique `.frag` read IDs were suggested as a replacement for `readCountAln` | They measure a different quantity (01 §11.2), so they are an alternative metric, not a drop-in replacement; compat keeps `readCountAln` (D20) |

---

## 5. Decisions needed before implementation (with recommended defaults)

Grouped by the milestone they block. **P1, P2 and P5 block the first milestone (M1).** The rest can wait until the listed milestone.

| ID | Question | Recommended default | Blocks |
|---|---|---|---|
| **P1** | Environment and tooling | User-space **micromamba** env with pinned KMA 1.4.9, SPAdes 3.15.5, Perl, Python 3.12, pytest. **git** from conda-forge (no sudo). Java + BBTools 39.01 only if the k-mer milestone starts | M1 |
| **P2** | Python dependencies and conventions | Python ≥ 3.11; `click` (CLI), `pydantic` v2 (config validation), `PyYAML`; dev: `pytest`, `hypothesis`, `ruff`, `mypy`. Packaging with `pyproject.toml`; `src/` layout. Package `argextender`, command `argextender` | M1 |
| **P3** | How v2 gets detected targets | The three inputs of D2. The built-in `argextender detect` step = the same KMA command as ARGprofiler + a Python port of `mapstatFilters.R`, tested against R on fixtures; it ensures all 25 samples are processed identically. For PanRes v2.x the gene-length table is built from `PanGenes.tsv` (`has_length`) | M5 (inputs), M5b (built-in) |
| ~~P4~~ | ~~Reference database~~ | **Retired: decided as D19** | — |
| **P5** | Vendoring the baseline | Vendor both scripts unmodified under `legacy/` with LICENSE (Apache-2.0) and checksums. Apply the instrumentation patch at run time in the work dir | M1 |
| P6 | Pool semantics across cycles | **Reset on cycles:** after a cycle, the next round recruits against the new contig target only, so reads not matching it drop out (legacy pruning). Between cycles the target only grows. `cumulative` as an option for experiments | M3 |
| P7 | Determinism and parity | Parity = **identical recruited read-ID sets per round**, plus contig sets equal after alignment (≥ 99.9% identity, same ARG hits). SPAdes runs with fixed threads. Integration tests use `threads = 1` for bit-reproducibility | M3 |
| P8 | Contig-annotation aligner (identity, coverage, coordinates) | **BLASTn** (`-task megablast`, then `blastn` for divergent hits) of seeds vs contigs: exact identity, coverage and coordinates on ~1 kb genes. KMA remains the *selection* tool (compat). Alternatives (minimap2, parasail) are not needed initially | M5 |
| P9 | Truth definitions for evaluation | Defined in the evaluation spec before M2 (§10.3 lists the proposals) | M2 |
| P10 | Safety-limit defaults (always on) | `max_rounds = 50`, `max_cycles = 26` (= human-microbiome `iter = 25`), `max_pool_reads = 2,000,000`, `max_target_bp = 20 Mb`, `max_walltime = 12 h`, growth-ratio alarm ×3 per round. **Recorded when they trigger**; values revisited after the first benchmark | M3 |
| P11 | Flank-length stop aggregation | Stop when **every seed with ≥ 1 valid contig** has some contig with both flanks ≥ L. Alternative `fraction ≥ q`. Seeds with no valid contig do not block stopping | M6 |
| P12 | Strain-graph proof-of-concept inputs | Existing `strain_graph.gfa`, `scaffolds.fasta` and `spades.log` files from previous ARGextender runs, copied into the project with the user's approval (Q3 in §14) | M4 |

---

## 6. Open for experiments (do not decide before evidence)

| ID | Question | Minimum experiment |
|---|---|---|
| E1 | `whole-db` vs `detected-reference` (vs `detected-consensus`) | All 25 samples, same database file for both modes; recruitment specificity, flank correctness (where truth exists), cost |
| E2 | KMA vs k-mer recruitment | Paired comparison at **default** settings *and* at **matched reach** (§7.1) |
| E3 | k, support definition (overlapping count / disjoint seeds / fraction), thresholds | Sweep on fixtures, then a subset of benchmark samples |
| E4 | Schedule A vs B (N ∈ {2, 3, 5}) vs C | Full recruiter × schedule factorial where feasible (§7.2) |
| E5 | Pair policy: `either` vs `both` vs `read-only` | Across recruiters; repeat-flanked ARGs in particular |
| E6 | Saturation metric, ε, patience: original Σ `readCountAln` vs unique `.frag` read IDs vs newly recruited reads | All counters are logged every round, so the rules are compared on the same runs: stop round vs the round where truth-flank gain plateaus |
| E7 | Flank-length L values | After E1–E6 |
| E8 | Validation thresholds (complete/partial cut-offs) | Against truth: does the class predict correct context? |
| E9 | Graph-aware retention of flank contigs (additive outputs) | Gain in correct flank vs chimera rate |
| E10 | Assembler mode, especially single-end (`--sc` vs default vs `--meta`; `--meta` would also give single-end a strain graph) and contigs vs scaffolds | Same pools assembled several ways |
| E11 | Output policy `last-valid` vs `best(metric)` | Truth-based comparison |
| E12 | Expansion safeguards (abundance cap, solid k-mers, frontier-only) | Runaway frequency and cost vs recall |
| E13 | Targeted extension vs full assembly (e.g. MEGAHIT) as a comparator | Cost and correct flank on the same samples |
| E14 | Strain-graph segment targets vs the original's selected-scaffold targets | Proof of concept first (§7.5); then recruited-read overlap, pool size, off-target share (where truth exists), flank correctness, runtime |
| E15 | *(optional, low priority)* sylph containment vs KMA detection for initial ARG screening | Fixtures + 1–2 samples: detected ARG sets, sensitivity at low coverage, runtime (§7.6) |

---

## 7. Recruitment and assembly: critical evaluation

### 7.1 Recruitment methods

| | KMA (legacy) | k-mer (new) |
|---|---|---|
| Match criterion | Gapped alignment; ≥ 25% of the read aligned (`-mrc 0.25`); no read-level identity threshold | ≥ m shared k-mers / covered fraction / disjoint seeds (configurable) |
| Strengths | Tolerates divergence; proven; fast C code | Can expand **without assembly**; simple, transparent criterion; fast backends possible |
| Weaknesses | Needs a sequence target; one pass over all reads per round | Exact matching loses sensitivity on divergent alleles (k = 31 at 95% identity shares few k-mers); repeat k-mers cause runaway; error k-mers |
| Reach per round (150 bp reads) | ≥ ~38 bp overlap with the target end | ≥ k + m − 1 bp exact overlap |
| Expected failure mode | Over-recruitment of homologs (low identity allowed) | Runaway through repeats (IS, rRNA, transposases) when expanding without pruning |

**A fair comparison needs two settings:** each method at its defaults, and both at **matched reach**, e.g. k-mer with k = 31 and m ≈ 8 ≈ 38 bp. This separates method effects from parameter effects.

### 7.2 Assembly schedules

| | A: every round | B: every N rounds | C: once at the end |
|---|---|---|---|
| Feasible with KMA | yes (legacy) | **experimental**: expand by indexing pool reads as KMA templates (`ReadsAsTemplates`) | same as B |
| Feasible with k-mers | yes (contig k-mers as target) | yes | yes |
| Pruning of off-target reads | every round | every N rounds | none until the end |
| Flank-length stop | yes | at cycles only | **not possible** (no contigs until the end) → config error |
| Main risk | Flank loss where assembly breaks at repeats; many SPAdes runs | Off-target growth between cycles; choosing N | **Runaway pools**, a large final assembly (RAM on the VM), no flank-based stopping |
| Expected role | Robust reference | Plausible accuracy/cost sweet spot (**hypothesis**) | Measures pure recruitment behaviour; needs safety limits |

**Critical points:**
- **These are not neutral variants.** Assembly *is* the pruning step, so moving from A to C removes the main safeguard of the original design. **C is expected to perform worst in repeat-rich communities** unless the expansion safeguards (E12) work.
- **The experiment must be able to show this rather than assume it.** Strategies are therefore compared under identical safety limits, and every safety-limit trigger is reported as an outcome, not hidden.

### 7.3 Paired-end policies

| Policy | Definition | Notes |
|---|---|---|
| `either` (mate rescue; **legacy**) | The pair is recruited if either mate matches; both mates go to the pool and (in A) into the next contigs | Crosses repeats via anchored mates; ~1 insert of extra reach per round; can import repeat sequence |
| `both` (strict pair) | The pair is recruited only if both mates match independently | Highest specificity, slowest extension |
| `read-only` (strict read) | Only matching reads are recruited; the unmatched mate is not. Recruited reads whose mate is absent are assembled as singletons | Specific; loses pair information for assembly |
| *(k-mer only)* `rescue-no-propagate` | Like `either`, but the rescued mate's k-mers are not added to the target | Decouples assembly benefit from target pollution |

### 7.4 The "simpler alternative" check
Full assembly (e.g. MEGAHIT) + ARG flank extraction is included as a comparator (E13) so that targeted extension is shown, not assumed, to be worth it.

### 7.5 Strain-graph-based intermediate recruitment (D21)

**Idea.** The next round's target is built from SPAdes' `strain_graph.gfa` instead of the selected scaffolds:
1. Recruit reads against the current ARG targets.
2. Run SPAdes to obtain `strain_graph.gfa`.
3. Identify graph segments associated with the ARGs being extended.
4. Extract those segments, possibly with connected neighbours, into FASTA.
5. Use them as the next round's recruitment target.
6. Run a final full SPAdes assembly for the final contigs and the D4 outputs.

**What is known [CONFIRMED, evidence in 01 §11.3]:**
- `strain_graph.gfa` is written only when two-step repeat resolution is on, which is the case in `--meta` mode and not in the default or `--sc` modes.
- It is written after raw simplification, preliminary simplification and a preliminary repeat resolution, and before the second-phase simplification, final repeat resolution and final outputs. It is therefore partly simplified, not raw.
- `spades.py` copies it from the final k iteration.
- `spades.py --stop-after` only stops after a whole k iteration (`ec`, `as`, `k<int>`, `mc`), so SPAdes cannot stop right after writing the strain graph without code changes. The most that could be saved is the second phase of the last k iteration.

**Motivation, stated carefully.** The expected benefit is that the strain graph keeps alternative contexts that later simplification collapses, which addresses the multi-context flank loss of the original. **Faster assembly is not assumed**; it is measured separately.

**Proof of concept, stage A (offline, existing files, Python only):**
1. Parse the GFA segment and link records, with per-segment coverage where present.
2. Find the segments containing each ARG by aligning the ARG references to segment sequences.
3. Define the ARG neighbourhood: ARG segments plus neighbours within *d* links or *L* bp.
4. Write it to FASTA.
5. Report: segments per ARG and ARGs spanning several segments, branching at ARG ends, neighbourhood size, and repeat flags (segments with coverage far above the ARG segment's).
6. Compare with the scaffolds the original selects from the same run.
7. Estimate the possible runtime saving from existing `spades.log` stage timestamps (no new runs).

**Stage B (needs the compat core):** one recruitment round with segment targets vs scaffold targets on a small paired-end case. Full iteration with a final complete SPAdes run follows only if stage B looks promising.

**Risks to design for:**
- **Short segments make KMA recruitment permissive.** KMA's coverage check passes when 25% of the read **or of the template** aligns, so a 100 bp segment recruits reads with about 25 bp of alignment. Mitigations to test: a minimum segment length, or joining non-branching chains of segments (a simple merge, not a contigger).
- **ARGs spanning several segments:** the ARG is represented by all segments it touches.
- **Branches and repeats:** include all branches (to keep alternative contexts), cap the depth, exclude high-coverage segments, and measure off-target recruitment.
- **Single-end data:** no strain graph under `--sc` (C12).

### 7.6 sylph for initial ARG screening (D23, optional)

**What is known:** sylph estimates containment ANI and coverage from FracMinHash k-mer sketches; its documented default subsampling rate is `c = 200` [docs]. The paper (Shaw and Yu, *Nat. Biotechnol.*, [doi:10.1038/s41587-024-02412-y](https://doi.org/10.1038/s41587-024-02412-y)) evaluates it mainly on whole genomes.

**Concerns for ARGs [inference]:**
- At `c = 200` a ~1 kb ARG yields about 5 sampled k-mers, far too few for a containment estimate. The sketch density must be raised (lower `c`), which makes the *read* sketches larger, even though the ARG database is small (~12 Mb).
- Closely related alleles share k-mers, which blurs containment between them.
- sylph returns no read IDs, so it can only replace the initial screening step, never recruitment.

**Proof of concept (E15):** compare sylph and KMA detection on fixtures and 1–2 samples. Parameter names beyond `-c` are checked in the sylph documentation at that time.

---

## 8. Stopping conditions

**Rounds and cycles are separate counters.** Each stop rule declares what it observes:

| Rule | Parameter(s) | Observed on | Notes |
|---|---|---|---|
| `fixed-rounds` | `max_rounds` | every round | "Fixed number of recruitment rounds" |
| `fixed-cycles` | `max_cycles` | cycles | Legacy `iter` mapping (C4) |
| `saturation:legacy-readcount` | — | cycles (A only) | Exactly the legacy rule: Σ `readCountAln` not strictly increasing. Needs KMA `-ef` (or `-tsv` with the `Read_Count_Aln` field) |
| `saturation:frag-ids` | ε, P | every round | Unique read IDs in the round's `.frag.gz` (no `-ef` needed). A different quantity from `readCountAln` (C14) |
| `saturation:new-reads` | ε (absolute or fraction), patience P | every round | Works for all schedules; recommended v2 default (**[DEFAULT]** ε = 1% of the pool, P = 2) |
| `saturation:target-growth` | ε, P | every round | k-mer/bp growth of the target |
| `saturation:flank-gain` | δ bp, P | cycles | Gain in validated flank length |
| `flank-length` | L (up/down), aggregation (P11) | cycles | No default L (D3); invalid with schedule C |
| Safety limits (always) | P10 | every round | A trigger is logged as `stopped_by = safety:<limit>` |

Several rules can be combined with any/all. The config validator rejects combinations whose observations can never occur.

**Per-round counters (D20), written to `rounds.tsv` in every profile:**

| Counter | Definition |
|---|---|
| `matched` | unique read IDs in the round's `.frag.gz` (mates share an ID, so this counts fragments with ≥ 1 matching mate) |
| `new` | matched or rescued reads not in the previous round's pool |
| `mate_rescued` | reads in the pool only because their mate matched |
| `pool` | reads passed to assembly |
| `readcount_aln` | Σ `readCountAln` from the mapstat (compat; when `-ef` is on) |

**Profile defaults [DEFAULT]:**
- `legacy` and `compat`: `saturation:legacy-readcount` + `fixed-cycles` from `iter`
- `v2`: schedule A, KMA, `saturation:new-reads` + `max_cycles = 26` + safety limits. *A provisional engineering default, not a scientific recommendation.*

---

## 9. ARG-containing contig validation

**Selection (unchanged, D16):** a contig is **ARG-containing** if KMA reports any hit to a seed (legacy flags). These contigs form `<prefix>.fasta` in every profile.

**Annotation (v2, additive file `arg_hits.tsv`).** One row per (contig, seed) hit, computed with BLASTn (P8):

| Field | Meaning |
|---|---|
| `contig_id`, `contig_len`, `contig_cov` | SPAdes name, length, k-mer coverage |
| `seed_id`, `seed_len` | ARG reference |
| `pident`, `aln_len`, `seed_cov` | identity; aligned length; fraction of the seed covered |
| `seed_start/end`, `contig_start/end`, `strand` | coordinates |
| `truncated` | the hit lies within 10 bp of a contig end |
| `upstream_bp`, `downstream_bp` | flank lengths relative to the ARG's own strand |
| `n_seed_hits`, `alt_seeds` | other seeds hitting the same region (alleles, ambiguity) |
| `graph_ambiguous` | the ARG-containing GFA segment branches at either end (several possible contexts) |
| `class` | see below |
| `legacy_selected` | selected by the KMA rule (always true for rows in `.fasta`) |

**Classes.** Thresholds are **[DEFAULT]**, aligned with the upstream detection filter (0.9/0.9); their predictive value is tested in E8.
- `complete`: `seed_cov ≥ 0.90` and `pident ≥ 0.90`
- `partial-truncated`: `seed_cov < 0.90` and `truncated`. The assembly ended inside the ARG.
- `partial-internal`: `seed_cov < 0.90`, not truncated. Possible misassembly, fragment or divergent homolog.
- `low-identity`: `pident < 0.90`. A homolog rather than the same gene variant.

All classes are kept (D11). Nothing is discarded by class. Downstream analysis decides.

**"Valid assembly" (D17):** a cycle with ≥ 1 ARG-containing contig. With `last-valid`, an empty or failed cycle never replaces the previous valid result. The reason the run ended is recorded.

---

## 10. Evaluation framework

### 10.1 Truth tiers (each benchmark dataset is labelled with one)

| Tier | Available | Typical source |
|---|---|---|
| **T-full** | reference genomes (incl. plasmids) **and** per-read origin | simulated communities |
| **T-ref** | reference genomes, no read origin | mock communities; samples with long-read / hybrid references |
| **T-none** | reads only | real metagenomes |

### 10.2 Metrics

**With references (T-full, T-ref)**, per true ARG instance (an ARG copy in a reference replicon):

| Metric | Definition | Limitation |
|---|---|---|
| ARG instance recall | Fraction of instances (in genomes above a coverage floor) recovered in a `complete` hit | Depends on the coverage floor and on how alleles are matched |
| **Correct flank length** (up/down) | Contig bp adjacent to the ARG that align colinearly to that instance's true context at ≥ 99% identity, up to the first breakpoint (circular replicons wrap) | Identical multi-copy contexts cannot be told apart, so any matching copy is credited. Limited by assemblability (repeats, coverage) |
| **Incorrect flank length / flank precision** | bp beyond the first breakpoint; precision = correct / (correct + incorrect) | Breakpoint detection depends on aligner settings |
| Context recall | For ARGs present in k contexts: number of distinct true contexts recovered / k | Needs a definition of "distinct context" (e.g. differing within 1 kb) |
| Misassemblies | Relocations, inversions and inter-genome joins per ARG contig (QUAST-style) | Small misjoins below aligner resolution are missed |
| Assemblability ceiling | Per instance, the max flank achievable given repeats and coverage (e.g. from a gold-standard assembly) | Approximate. Used to normalise, not as a target |

**With read origin (T-full only):**
- **recruitment precision and recall** per round. A positive is a read originating within W kb of an ARG instance; reported for W ∈ {1, 5, 10, 20} kb, because there is no single right W.
- **useful-recruitment fraction:** recruited reads that end up in final ARG contigs.

**Without truth (T-none)** (also reported for every tier). These are descriptive and consistency metrics, **never read as correctness**:
- **Recruitment:** reads per round, growth ratio, saturation round, final pool size, useful-recruitment fraction.
- **Assembly:** number of ARG contigs by class, flank-length distribution, contig coverage.
- **Internal support:**
  - read-pair spanning of each ARG–flank junction
  - coverage continuity along contigs (abrupt changes flag chimeras)
  - `graph_ambiguous` rate
- **Agreement:**
  - between strategies on the same sample (shared flank sequence)
  - with an independent full assembly (MEGAHIT) of the same reads

  Agreement ≠ correctness: methods can share errors.

**Rule:** a longer flank counts as an improvement only when the support metrics hold, or when truth confirms it.

**Benchmark scale [DECIDED]:** 5 datasets × 5 samples (D6), alongside smaller development cases and the synthetic fixtures (D15).

**Resources** (every run): wall and CPU time per stage and per round, peak RSS, peak disk, bytes read, rounds and cycles, sizes of the GFA and intermediates.

### 10.3 Truth definitions to fix in the evaluation spec (P9)
- coverage floor for "recoverable" instances (proposal: ≥ 5× host coverage)
- the identity threshold for correct flank (99%) and the breakpoint rule
- the W windows
- context-distinctness rule
- handling of ARGs at replicon ends and on circular plasmids
- allele matching (an instance counts as recovered by any seed of the same ARG gene at ≥ 90% identity?)

### 10.4 Manual inspection (optional)
Geneious (D24) can be used to inspect assembled ARGs, flanks, alignments and coverage by eye, e.g. on baseline outputs and existing runs. Findings are recorded by hand in the milestone reports; Geneious is not part of the automated evaluation or a dependency.

### 10.5 Statistical design (25 samples)
- **Comparisons are paired per sample** (same reads, different method). Effect sizes come with bootstrap CIs over samples.
- **Per-dataset tests with n = 5 are underpowered.** The smallest possible two-sided Wilcoxon p-value at n = 5 is 0.0625. Use all 25 samples with **dataset as a blocking factor** (e.g. a Friedman test or a mixed model), and report per-dataset results descriptively.
- **Fix the primary metrics in advance** (proposal: correct flank length and flank precision on truth tiers; recruitment cost on all) to avoid post-hoc selection. Correct for multiple comparisons on secondary metrics.

---

## 11. Software engineering specification

| Concern | Design |
|---|---|
| **Package layout** | `src/argextender/`: `cli.py`, `config/`, `orchestrator.py`, `targets/`, `recruit/` (`kma.py`, `kmer_ref.py`, `bbduk.py`), `expand/`, `assemble/`, `select/` (`kma_select.py`, `annotate.py`), `graph/` (GFA parsing, strain-graph neighbourhoods), `stop/`, `outputs/`, `runio/` (run dir, manifest, checkpoint), `tools/` (subprocess runner, version capture), `validate_inputs.py`. Plus `legacy/` (vendored baseline + harness), `eval/` (truth building and metrics), `tests/fixtures/` |
| **Interfaces** | Typed `Protocol`s per concern (01 §10.3). Components declare capabilities and required observations, and the config validator checks combinations up front |
| **Configuration** | YAML file plus named CLI overrides. Profiles `legacy`, `compat`, `v2`. Fully resolved config written to the run dir. Unknown keys are errors |
| **CLI (sketch)** | `argextender run --reads-1 R1 --reads-2 R2 [--singletons S] \| --reads R --db panres.fa [--mapstat-filtered F \| --target-ids IDS \| --targets FASTA] --target-mode detected-reference --profile v2 --out-prefix P --threads 8 --memory-gb 6 --tmp-dir T [--config c.yaml]`. Also `argextender validate-inputs`, `argextender detect` (M5b), `argextender legacy run` (harness), `argextender resume RUN_DIR`, `argextender eval …` |
| **Input validation** | File existence and FASTQ format; gzip allowed; R1/R2 equal counts and matching mate names (normalising `/1`/`/2`, Illumina comments); empty singleton file allowed; read-length summary; the preprocessing **provenance file** (free-form YAML from the user) is copied into the manifest with input checksums |
| **Logging** | A human-readable log plus structured JSON-lines events (`round_started`, `tool_finished`, `stop_triggered`…). `--log-level`. Every external command with its exit code, duration and stderr tail |
| **Error handling** | Typed exceptions (`InputError`, `ToolError`, `ConfigError`, `ResourceLimit`) mapped to distinct exit codes. Tool failures keep the work dir. With `last-valid`, the last valid outputs are still written and the failure is recorded |
| **Debugging** | `--keep-intermediates {none,last,all}`, `--stop-after-round N`, `--dry-run` (print resolved config and commands), per-round directories, `--debug` (full tool logs) |
| **Checkpointing** | After each round/cycle, an atomic write of `round_NNN/` (recruited read IDs, target, metrics, manifest) and `state.json`. `resume` restarts from the last complete round, verifying config and input checksums. A half-finished round is discarded |
| **Reproducibility** | Pinned env (lock file); tool versions captured at run time; seeds for any randomness; deterministic ordering of read IDs/targets; manifest with config, versions and checksums. Parity rules as in P7 |
| **Outputs** | The four legacy files (D4) plus `arg_hits.tsv`, `rounds.tsv`, `run_manifest.json`, `run.log`, `events.jsonl` |
| **Resources** | `--threads`, `--memory-gb` (→ SPAdes `-m`, Java `-Xmx`), `--tmp-dir` (→ SPAdes `--tmp-dir`, KMA `-tmp`). Disk-usage checks before SPAdes |
| **Testing** | Unit tests (pure logic: stop rules, flank computation, classification, config validation, name normalisation); property-based tests (k-mer support); integration tests on synthetic fixtures with real KMA/SPAdes (`threads = 1`); regression/parity tests against legacy outputs; evaluation-metric tests on hand-built contigs with known answers |
| **Version control** | git from M1. Conventional commits. Decision log kept in `docs/planning/` |

---

## 12. Roadmap

Every milestone needs user approval before it starts. Each one ends with a short report: what was done, the test results, and deviations.

| # | Milestone | Deliverables | Tests / acceptance criteria |
|---|---|---|---|
| **M1** | **Foundation + legacy baseline harness** (detail in §13) | repo, env, package skeleton, vendored legacy, harness, first synthetic fixture | §13 |
| M2 | **Fixture suite + evaluation framework v1 + baseline characterisation** | Deterministic fixture generator (single context; IS-flanked plasmid ARG; same ARG in two contexts; near-identical alleles; decoy; paired-end/single-end; coverage levels). Truth files. Evaluation spec (P9). Metrics (§10.2). Baseline on `panres2_filtered`, and on PanRes v2.1.0 once downloaded and checked (D19). `-ef` timing check. Confirm `strain_graph.gfa` is written in fixture runs | Metric unit tests with hand-built contigs (perfect, chimeric, truncated, reverse strand, circular wrap). Baseline scored on every fixture. The report confirms or refutes the legacy bug hypotheses (empty output, multi-context flank loss, R1/R2 sync, orientation, single-end `--sc`) |
| M3 | **v2 core in `compat` profile** | Config/CLI, input validation, run dir, logging, checkpoints, `KmaRecruiter`, `SpadesAssembler`, KMA selection, schedule A, legacy stop rule, output policy `last`, the four output files, the per-round counters (D20), strain-graph files kept as intermediates | **Parity with legacy** on all fixtures (P7). Kill/resume test gives the same final result. Config-error and input-validation tests (desynced pairs, empty singletons, gzip) |
| **M4** | **Strain-graph proof of concept** (§7.5) | Stage A: GFA parser, ARG-segment mapping, neighbourhood extraction, report on existing files (P12), runtime estimate from `spades.log`. Stage B: one recruitment round with segment vs scaffold targets on a small paired-end case | Stage A: parser unit tests on hand-made GFA; a written report with the measurements of §7.5. Stage B: read-set comparison reported; go/no-go decision on a full strain-graph mode |
| M5 | **Detected-reference vs whole-database + v2 improvements** (each a switchable ablation) | Detection inputs and ID check (D2), `last-valid` output, BLASTn annotation and classes (`arg_hits.tsv`), stale-file fixes, safety limits, alternative stop rules (D20) | Unit tests per feature. Each switch evaluated on fixtures vs `compat`. No regression in parity when all switches are off |
| M5b | Built-in `detect` | KMA detection + Python port of `mapstatFilters.R` (PanRes v2.x length table from `PanGenes.tsv`) | Identical filtered gene lists to the R script on fixtures |
| M6 | **Alternative recruitment and stopping comparisons** | Depending on M4/M5 results: k-mer recruitment (Python reference, then possibly BBDuk), pair policies (§7.3), schedules B/C, flank-length stop (P11), combination validator | Combination-rule tests (e.g. `flank-length` + C rejected). BBDuk ≡ reference on fixtures, or documented differences. Fixture runs within safety limits |
| M7 | *(optional)* **sylph proof of concept** (E15) | sylph vs KMA detection on fixtures and 1–2 samples | Short report; no integration unless justified |
| M8 | **Benchmark harness** | Experiment matrix configs, batch runner (local, sequential), tidy result tables, resource capture, statistics notebook (§10.5) | The experiment set on fixtures reruns with identical tables, apart from timings |
| M9 | **Benchmark on the 25 samples** (after dataset selection; reads from the user) | Legacy baseline + experiment matrix, staged by cost; truth tiers per dataset | Pre-registered primary metrics reported. Resource-requirement recommendations |
| M10 | **Integration + release** | ARGprofiler Snakemake rule using the new CLI (reusing upstream detection), docs, versioned release; Dune portability check | Rule runs on a fixture inside a pipeline checkout; outputs satisfy D4 |
| — | Optimisations | BBDuk, MEGAHIT, dropping `-ef`, SPAdes early stopping | Only when earlier results justify them (priority 7) |

**Dependencies:**
- M1 → M2 → M3.
- M4 stage A can start right after M1 (it needs only existing GFA files); stage B needs M3.
- M5 needs M3; it can run alongside M4.
- M6 needs M4 + M5.
- M7 is independent and optional.
- M8 needs M6; M9 needs M8 + the datasets.

---

## 13. Proposed first implementation milestone (M1), for approval

**Goal:** create the project foundation and a **reproducible, instrumented runner for the legacy baseline**, verified on one tiny synthetic fixture. This is the smallest unit that is useful by itself. Every later comparison depends on it, and it contains no algorithm design that could prematurely commit us.

**Deliverables:**
1. **Repository:** git init; `pyproject.toml` (`src/argextender`, CLI entry point `argextender`); `README.md`; `.gitignore`; ruff/mypy/pytest config.
2. **Environment:** `envs/argextender-dev.yml` pinning `kma=1.4.9`, `spades=3.15.5`, `perl`, `python=3.12`, `pytest`, `git` (conda-forge/bioconda), plus an exported lock file. Installed with user-space micromamba (~2–3 GB disk).
3. **Vendored baseline:** `legacy/human_microbiome/targetAsm.pl` and `legacy/original/targetAsm.pl`, both unmodified, with `LICENSE` (Apache-2.0), `SOURCE.md` (repo URL, commit, SHA-256).
4. **Instrumentation patch:** `legacy/patches/keep_intermediates.patch`. Its only effect: copy each iteration's KMA/SPAdes intermediates to `iter_NNN/` and do not delete the tmp dir. Applied at run time into the work dir.
5. **Harness:** `argextender legacy run --script {human_microbiome,original} [--instrumented] --iter N --threads T --db DB --reads … --out-prefix P`.
   - Runs in an isolated work dir.
   - Records `run_manifest.json`: command, tool versions, input/script checksums, wall/CPU time, peak RSS (via `/usr/bin/time -v` or Python `resource`).
   - Parses the instrumented traces into `rounds.tsv`: per round, recruited read count, Σ `readCountAln`, contig count, total contig bp.
6. **Fixture #1:** a deterministic generator (`tests/fixtures/make_fixture.py`, seeded). It produces:
   - a ~30 kb synthetic replicon containing one ARG sequence from `panres2_filtered` (recorded by ID)
   - a 20-gene subset DB, including that ARG and some decoys
   - error-free paired-end 2 × 150 reads (insert 270 ± 20) at ~30×, plus a singletons file (one empty variant)
   - `truth.tsv` (ARG coordinates and strand)

   Total size < 5 MB, committed to the repo.

**Tests and acceptance criteria:**
- [ ] `pytest` passes: fixture determinism (same seed → identical files); truth coordinates correct; harness command construction; a missing-tool error gives a clear message.
- [ ] **Integration:** the legacy (human-microbiome) script on fixture #1 produces the four output files; the ARG appears in ≥ 1 output contig.
- [ ] **The instrumented run's final outputs are identical** to the unmodified run's (`threads = 1`), proving the patch only adds observation.
- [ ] The manifest contains tool versions, checksums, runtime and peak memory. `rounds.tsv` has one row per legacy iteration.
- [ ] An empty-singleton-file run completes (or its failure is documented as a confirmed legacy behaviour).
- [ ] The whole test suite runs in < 5 minutes on the VM.
- [ ] A short M1 report: results, any confirmed or refuted legacy behaviours, deviations from plan.

**Out of scope for M1:** any v2 algorithm, k-mer code, benchmark datasets, BBTools/Java, and the original-script run (vendored only; its run is optional).

**Approvals requested for M1:**
1. Install micromamba in user space and create the pinned env (network download of conda packages, ~2–3 GB disk). No `sudo`.
2. Copy the two `targetAsm.pl` files and a 20-gene subset of `panres2_filtered` from the downloaded public repositories into the project (Apache-2.0, attributed). The reference repositories themselves stay untouched. PanRes v2.1.0 is **not** downloaded in M1.
3. Initialise a git repository in `/home/mathilde-due/claude_project`.
4. Defaults P1, P2 and P5 as listed in §5 (P4 is now decision D19).

---

## 14. Open questions

**For the user:**
- **Q3.** Which existing ARGextender runs have `strain_graph.gfa` files (how many runs and samples), and may their `strain_graph.gfa`, `scaffolds.fasta` and `spades.log` be copied into the project for the M4 proof of concept (P12)?

**To check when the relevant step is approved (no action yet):**
- Whether the PanRes v2.1.0 gene FASTA is identical to v2.0.0 (SHA-256), which decides whether D19 needs one database or two.
- Whether `pan_N` gene names are stable between PanRes versions (compare by sequence hash).
- Whether genes flagged `is_discarded` in `PanGenes.tsv` are absent from `panres_genes.fa`.
- Whether earlier SPAdes k iterations also write a strain graph.
- How much runtime the second SPAdes phase takes in the last k iteration (from existing `spades.log` files).
- Whether single-end reads can be assembled with `--meta` (E10).

---

## 15. Change log

| Date | Version | Change |
|---|---|---|
| 2026-10-09 | 1 | First consolidated plan |
| 2026-10-12 | 1 | Dataset-specific benchmark source removed (datasets not yet selected) |
| 2026-10-16 | 2 | Supervisor feedback: priorities (§1); databases (D19, P4 retired); detection inputs and ID check (D2); read counters and alternative stop metrics (D20, §8); strain-graph proof of concept (D21, §7.5, E14, M4); MEGAHIT deferred (D22); sylph optional (D23, §7.6, E15, M7); Geneious optional (D24, §10.4); k-mer recruitment after the strain graph (D9, C11); roadmap renumbered (M1–M10) |
