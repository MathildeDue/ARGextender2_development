# ARGextender 2.0: development plan

Version 3.29 · 2026-11-13 · Status: **approved plan; **M1 complete** (2026-10-23, Slurm job 179679; report `docs/reports/M1_report.md`); **M3 complete** (2026-10-25; report `docs/reports/M3_report.md`); **M-sg planning** (`06_Msg_plan.md`); remaining M2 benchmarking deferred; V1 done: qualified GO (read templates), GO (short segments); M2 partially complete: SPAdes-independent parts done (`docs/reports/M2_progress.md`), baseline runs prepared as Slurm jobs on the HPC (x86-64), awaiting approval; development moved to the HPC (`docs/hpc/README.md`); SPAdes (not MEGAHIT) with strain graphs; SPAdes 3.15.5 pinned, upgrade pending; KMA 1.6.18 for development, 1.4.9 for the baseline**

This document is the **single source of truth** for scope, decisions and the roadmap. `01_initial_investigation.md` is the evidence record (code analysis, bugs, source notes). Version 2 of this plan is archived unchanged in [`archive/02_development_plan_v2.md`](archive/02_development_plan_v2.md); §16 lists what v3 supersedes.

**Labels used throughout:**

| Label | Meaning |
|---|---|
| **[CONFIRMED]** | Verified by inspecting code or the environment (evidence in 01) |
| **[DECIDED]** | Decision agreed with the user. Revisable on evidence |
| **[DEFAULT]** | Recommended engineering default, approved or pending as stated |
| **[PROPOSAL]** | Proposed by Claude, **awaiting a decision** |
| **[LATER]** | Phase 2: planned, but only after the main strategy comparison |
| **[POSTPONED]** | Not part of the current project scope |

---

## 1. Objective and scope

**Main scientific objective [DECIDED, 2026-10-21].** Compare recruitment and assembly strategies to identify the most effective approach for extending ARGs, judged first by **correct genomic-context recovery** and second by **computational cost**. The three strategies:

- **A:** assembly after every recruitment round
- **B:** assembly after every *N* recruitment rounds (N ∈ {2, 3, 5}; N = 3 during development)
- **C:** assembly only at the end

In rounds without assembly, previously recruited reads are used (with KMA) to recruit further reads (§7).

**Secondary analysis [LATER].** After the strategy is selected: how ARG extension develops over successive rounds, and a comparison of stopping rules (§8.3).

**Scope [DECIDED].**
- ARGextender remains **part of ARGprofiler** and depends on KMA. It is **not** developed as a standalone tool at this stage.
- Initial targets are the **ARGs already detected by ARGprofiler's upstream KMA analysis** (`mapstat.filtered`); their reference sequences are taken from PanRes.
- The **original Perl implementation is the baseline** for every comparison.
- The **paired-end mate-rescue approach is preserved**, with robust handling of paired-read identifiers.
- **Paired-end data is the Phase 1 priority.** Single-end support is deferred unless the selected datasets or the existing ARGprofiler integration need it.
- The ARGprofiler pipeline will be updated and containerised; integration is planned with that in mind (§12, M6).

**Development priorities [DECIDED], in order:**
1. Reproduce and validate the original Perl baseline.
2. Implement the core Python ARGextender workflow.
3. Develop and compare strategies A, B and C.
4. Select the most suitable strategy (accuracy first, then cost).
5. Only then: extension behaviour and stopping rules.
6. Throughout: compatibility with ARGprofiler.

**Not now:** standalone functionality, sylph, additional recruitment backends, extensive parameter optimisation, and experiments not essential to the main analysis (§13).

**Assembler and graph targets [DECIDED, 2026-10-21, v3.1–3.2].** ARGextender 2.0 **continues with SPAdes** (`--meta`), as the original does, rather than switching to MEGAHIT. After an intermediate assembly, ARG-associated segments and their neighbouring sequences from SPAdes' `strain_graph.gfa` are the next recruitment targets. **MEGAHIT is not part of the primary implementation or benchmark**; it is a fallback only if the strain-graph approach proves unsuitable (§7.2). **SPAdes 3.15.5 stays pinned** for the Perl baseline and the initial Python implementation; a newer version is under consideration (D43) and is not adopted without explicit approval. Strain graphs are **intermediate targets only**; the final outputs come from the final SPAdes scaffolds (D4, D34). Strain graphs affect strategies A and B, not C, which has no intermediate assembly.

**Data [DECIDED].** All development and testing of graph processing uses **synthetic datasets and synthetic SPAdes assemblies**. Existing assembly graphs, scaffolds, logs and reads from confidential metagenomes stay on the authorised HPC; they are never accessed or copied from the development VM. Validation on real data happens later, inside the HPC environment.

---

## 2. Terminology

| Term | Definition |
|---|---|
| **Recruitment round** | One KMA pass over the full input read set against the current templates, followed by mate rescue. The unit of "number of rounds" |
| **Assembly cycle** | One assembly of the active pool, followed by contig selection and a target update. Runs after a round when the schedule says so |
| **Schedule** | A, B(N) or C (§1). Every schedule ends with an assembly after its final round |
| **Seeds** | The detected ARG reference sequences from PanRes |
| **Cycle-start targets** | The sequences recruitment starts from after a cycle: the seeds before the first cycle, afterwards the selected ARG-associated contigs/graph sequences |
| **Templates** | What KMA maps against in a round: cycle-start targets, plus the active pool's reads in rounds without assembly (§7) |
| **Active pool** | The reads (both mates) recruited since the last cycle; reset after each cycle |
| **Recruitment history** | Every read ever recruited, with provenance; never reset |
| **Direct / rescued read** | Direct: the read itself appears in KMA's `.frag.gz`. Rescued: added only because its mate was direct |
| **Profile** | `legacy` (Perl run as-is via the harness), `compat` (Python reproduction of legacy behaviour), `v2` (the redesign) |

**Legacy mapping [CONFIRMED]:** the Perl script assembles after every round (schedule A). Its `iter = N > 0` allows 1 + N cycles; the human-microbiome pipeline uses `iter = 25`.

---

## 3. The baseline

**Baseline [DECIDED]:** `prerequisites/ARGextender/targetAsm.pl` from `MathildeDue/ARGprofiler_human_microbiome` (commit `d1b6a152`). The original `genomicepidemiology/ARGprofiler` script is a secondary reference. Both are vendored **unmodified** (M1).

**Legacy behaviour that matters [CONFIRMED], details in 01 §1–2 and §12:**
1. Recruits against the whole database it is given (in the pipeline: all of `panres2_filtered`, as `panres_genes.fa`). `mapstat.filtered` only gates the run.
2. KMA recruitment `-mem_mode -1t1 -mrc 0.25 -ID 50 -na -nc -ef`; mates are mapped as independent reads.
3. Mate rescue by name-based extraction; the human-microbiome version filters R1 and R2 independently and can desynchronise them.
4. SPAdes 3.15.5 `--only-assembler -k 21,33,55,87`; `--meta` for paired-end, `--sc` for single-end; from scratch each cycle.
5. Selection: every scaffold with a KMA hit (`-ID 50 -a -proxi -0.7`) **against the initial database index** becomes the next target and the output.
6. Stop (intended): Σ `readCountAln` not strictly increasing, empty target, or the `iter` cap. **Actual behaviour [CONFIRMED, M2 pilot 2026-10-23; 01 §15]:** with a positive `iter` (the pipeline uses 25) the first iteration without improvement sets the loop counter to 0 and the unconditional decrement makes it −1, which Perl treats as true: the run then **never stops on saturation or on the cap**, only on an empty target. It stops at the cap only if `readCountAln` rises in every iteration. The upstream script has the same loop. A one-line **stopping-corrected comparator** (`legacy/corrected/`) is used alongside, never instead of, the baseline.
7. **Outputs (clarified 2026-10-21, 01 §12.1):**
   - `<prefix>.fasta`: the selected scaffolds of the last cycle.
   - `<prefix>.gfa`: the whole last SPAdes assembly graph.
   - **`<prefix>.frag.gz` and `<prefix>.frag_raw.gz` describe mappings between the output contigs and the ARG reference database, not the recruited reads.** Both come from the final selection run (contigs mapped against the database with `-a`): `.frag.gz` holds each contig's assigned best hit, `.frag_raw.gz` all of its hits. KMA writes `.frag_raw.gz` only with `-a`, which only the selection run uses.
   - Edge case: if the last round recruits nothing or SPAdes yields no scaffolds, the four files come from **different iterations** (B13 in 01 §12.2).
8. **No ARGprofiler rule consumes the four files** [CONFIRMED, 01 §12.3]. They are final outputs; the rule gzips `.fasta` and `.gfa` and touches a `_check_file_ARG.txt`.

**Databases [DECIDED, unchanged from v2 D19]:** `panres2_filtered` (PanRes v2.0 without E. coli homologs, 11,478 genes) for comparisons with the original behaviour; PanRes v2.1.0, filtered the same way and keeping all resistance types, for new analyses. Every run records database version and SHA-256.

**How it is run [DECIDED]:** a legacy harness runs an unmodified, vendored copy in an isolated work directory with pinned tools, capturing logs, runtime, memory and versions. An instrumented variant (keeping per-iteration intermediates) is produced at run time from a documented patch; the vendored file stays pristine.

---

## 4. Decisions

### 4.1 Decided

Decisions carried over from v2 keep their numbers. Changed ones are marked **(changed v3)**; new ones **(new v3)**.

| ID | Decision |
|---|---|
| D1 | Baseline = the human-microbiome `targetAsm.pl` (§3) |
| D2 | **(changed v3)** **Targets = detected references.** Production input: ARGprofiler's upstream `mapstat.filtered` plus the PanRes FASTA; the reference sequences of the listed genes are the seeds. Every listed ID must exist in the FASTA, or the run stops with a clear error. A plain `--targets FASTA` input remains for fixtures and for the parity test against Perl (where the target is the whole database). The built-in `detect` step, gene-ID-list input and `detected-consensus` are postponed |
| D4 | **Output contract:** the same four files as legacy with the same formats and meaning (§3 point 7, D34). New information goes in additional files |
| D5 | **(changed v3)** Short reads. **Paired-end (R1, R2, optional singletons) is the Phase 1 priority.** Single-end is deferred unless required by the selected datasets or by the ARGprofiler integration |
| D6 | Benchmark: 5 datasets × 5 samples = 25. Datasets not yet selected |
| D7 | **(changed v3.3)** **Tool versions:** the Perl baseline uses KMA 1.4.9 and SPAdes 3.15.5 (ARGprofiler's pins). ARGextender 2.0 (`compat`, `v2`, V1 and the A/B/C comparison) uses **KMA 1.6.18** (bioconda) and SPAdes 3.15.5 (D43). Exact pins; no automatic upgrades; KMA 1.6.19 only if a demonstrated reason appears. Pins are not changed to suit a development platform without discussion (D41) |
| D8 | Reads arrive preprocessed (trimmed, deduplicated). ARGextender validates inputs and pair consistency and records provenance |
| D10 | **(changed v3)** **Part of ARGprofiler, depends on KMA.** Not a standalone tool. The CLI exists to serve the Snakemake rule and the benchmark harness. No `targetAsm.pl`-compatible CLI |
| D11 | Keep all valid ARG-containing contigs; no allele merging |
| D12 | All thresholds configurable; documented defaults = legacy values. No parameter optimisation in Phase 1 |
| D13 | Keep the complete final assembly graph |
| D14 | **(changed v3.9)** Develop on the HPC (x86-64, Slurm; `docs/hpc/README.md`); until 2026-10-23 on the aarch64 VM (8 vCPU, 7.7 GiB RAM). **All computation through Slurm**: interactive allocations for setup, light development and unit tests; KMA, SPAdes, baseline and benchmark runs as batch jobs (`slurm/`), submitted only after approval. The package stays portable Linux: no hard-coded paths or scheduler assumptions in `src/`; HPC paths live only in `slurm/config.sh` |
| D15 | Synthetic fixtures are for development only, never for scientific claims |
| D16 | Selection stays the legacy KMA rule (any hit to a seed). v2 adds annotation (identity, coverage, complete/partial) in additional files |
| D17 | v2 preserves the last valid assembly |
| D18 | Incremental milestones; user approval before each one starts |
| D19 | Databases: two roles (§3) |
| D20 | Per-round counters are logged in every profile (§8.2). `compat` keeps the Σ `readCountAln` stop rule |
| D25 | **(new v3)** **KMA is the only recruitment tool** in the main analysis, including rounds without assembly |
| D26 | **(new v3)** **Pair policy fixed: mate rescue.** Robust pair handling in every profile: mate names normalised (`/1` `/2`, Illumina comments after whitespace), R1/R2 consistency checked at input, both mates extracted together. Parity fixtures use clean mate names; the Perl desync is documented by a separate test, not reproduced |
| D27 | **(new v3)** **The scheduler does not depend on the assembler.** It receives the next targets as FASTA from two pluggable slots, `Assembler` and `TargetExtractor` (§6) |
| D28 | **(new v3)** Integration includes the ARGprofiler pipeline update and containerisation. ARGextender ships as a package with a pinned lock file. **The container approach (Docker or Apptainer, one or several images) is open** until the target execution environment and the Snakemake setup are checked (§14) |
| D29 | **(new v3, T1–T3)** **Templates in a round without assembly** = cycle-start targets + the **whole active pool** (direct reads and rescued mates, R1 and R2). Frontier-only templates are a [LATER] experiment |
| D30 | **(new v3, T3–T4)** **After an assembly cycle** the active pool is reset, as in the original; the newly selected ARG-associated sequences become the cycle-start targets. Intermediate assembly thereby filters unrelated reads |
| D31 | **(new v3, T2, T4)** **Provenance and history.** Every recruited read is recorded with its normalised ID, the round and cycle it was first recruited in, and `direct`/`rescued`. History and statistics survive pool resets. Direct and rescued reads are counted separately in every round, so off-target recruitment through mate rescue can be measured (§8.2, §10) |
| D32 | **(new v3, T5)** **No sequence-level deduplication or clustering** (reads are already deduplicated upstream). Reads are tracked by normalised ID; a read enters the pool once. Original read IDs and pairing are preserved exactly |
| D33 | **(new v3, T7)** **Stopping in the main comparison:** the same fixed maximum number of recruitment rounds (R) for A, B and C, plus the same safety limits. R is informed by the Perl baseline's stopping rounds (M2), measured as the **first iteration without improvement** (the legacy loop does not stop there, 01 §15). The legacy stop rule stays available for reproducing the baseline (`compat`). Comparing stop rules is [LATER] |
| D34 | **(new v3, T8 + U2)** **Final `.frag.gz` and `.frag_raw.gz`:** for every schedule, they describe mappings between the **final selected contigs and ARG references**, not intermediate recruited reads. Seeds (detected references) are used for recruitment and selection; the selected contigs are then mapped against the **complete PanRes database** (legacy flags `-ID 50 -a -proxi -0.7`) to write these files, so further ARGs in the recovered context are annotated, as in the original. No frag files from read-to-read rounds. In `compat` (parity) the selection database is whatever FASTA was given, as in Perl |
| D35 | **(new v3, T9 + U3)** **Safety limits** apply identically to all strategies (§8.1). When one triggers, recruitment stops and the limit is recorded. A final assembly of the current pool runs only if it is judged safe; otherwise the last valid result is preserved. Such runs are **flagged in the benchmark results, never discarded** |
| D36 | **(new v3, T6)** **Read-to-read recruitment is not assumed to work.** It must pass the V1 feasibility milestone before M4 |
| D37 | **(new v3, U4)** No known external scripts depend on the four outputs. Compatibility with the ARGprofiler workflow is kept and checked by **downstream integration tests** (M6). The user will identify further scripts if needed |

### 4.2 Decided in v3.1 (2026-10-21, assembler instructions)

| ID | Decision |
|---|---|
| D38 | **Assembler and targets.** **SPAdes, not MEGAHIT** (confirmed by the user 2026-10-21, v3.2): `--meta --only-assembler -k 21,33,55,87` (the legacy paired-end command). In v2, after each intermediate assembly the `TargetExtractor` takes the ARG-associated segments of `strain_graph.gfa` and their neighbours as the next targets. **MEGAHIT is not implemented or benchmarked**; it is a fallback only if the strain-graph go/no-go (§7.2) fails. Resolves v2 D21/D22 |
| D39 | **Strain graphs are intermediate targets only.** The four final outputs keep their formats and meanings: `.fasta` = final selected SPAdes scaffolds, `.gfa` = final assembly graph, `.frag.gz`/`.frag_raw.gz` = final selected scaffolds mapped against the complete PanRes (D34) |
| D40 | **Reference arm A-scaffold.** Strategy A with legacy scaffold targets (the parity extractor, with detected-reference seeds) runs alongside A with strain-graph targets, to separate the effect of strain graphs from the effect of assembly frequency. The main analysis remains A vs B vs C (§10.5) |
| D41 | **Platform.** The development VM was linux-aarch64, where SPAdes 3.15.5 is unavailable. **Resolved 2026-10-23:** development and SPAdes-dependent tests moved to the authorised HPC (x86-64), with both pinned environments created there from bioconda (`envs/*.linux-64.lock.txt`). Pinned versions are not changed for a platform without discussion |
| D43 | **SPAdes version (v3.2).** 3.15.5 stays pinned for the Perl baseline, `compat` and the initial Python implementation. A newer version (candidate: 4.3.0, the latest stable release; findings in 01 §13 and §7.3) is **pending explicit user approval**. If adopted, one version is used consistently for A, B, C and the A-scaffold arm, and the Perl baseline remains reproducible with 3.15.5 |
| D44 | **(new v3.3) Two environments.** `argextender-baseline` (KMA 1.4.9, SPAdes 3.15.5, Perl) only for reproducing the original; `argextender-dev` (KMA 1.6.18, SPAdes 3.15.5) for the Python implementation and strategy comparison. The legacy harness takes its tools only from an explicitly named environment (`--env-prefix` / `ARGEXTENDER_LEGACY_ENV`), checks their versions before running (default 1.4.9 / 3.15.5) and records each executable's path, version and SHA-256 in the manifest. The same KMA version and settings are used for A, B, C and the A-scaffold arm |
| D45 | **(new v3.5) Mate identification for D31.** Internal, reversible, mate-specific read identifiers before KMA, so direct recruitment of R1 and R2 is distinguishable from mate rescue; original identifiers and mate relationships are preserved and restored in all outputs. Verified first (KMA preserves the identifiers in `.frag.gz`; exact mapping back); fallback: map R1 and R2 in separate KMA runs. Verified by V1 E7 (identifiers preserved and mapped back exactly for `/1 /2`, Illumina and SRA names; gz input); fallback not needed. Implemented in M3 |
| D46 | **(new v3.7) Evaluation aligner.** minimap2 aligns assembled sequences against real source genomes (and annotates them with PanRes); the pure-Python aligner stays for unit tests and simple synthetic fixtures. Both feed the same scoring code, so the rules are identical; multimapping is handled explicitly (spec §7). No broad aligner comparison. Synthetic fixtures use known truth (PanRes cluster, `in_database`) for the allele rule; reference datasets use a best-hit/ambiguity rule (spec §3.6) |
| D47 | **(new v3.13, approved 2026-10-25) Intentional improvements over targetAsm.pl in `compat`**, not parity differences: (1) R1/R2 are validated (equal record counts, consistent mate identifiers) and then paired by record position, so both mates of a recruited read are always extracted together (the Perl name-based extraction can desynchronise R1 and R2); (2) an empty singletons FASTQ is accepted (the Perl baseline fails on it with KMA 1.4.9); (3) the four final outputs always come from one selected assembly round, recorded in the manifest as `outputs_from_round` (Perl can mix iterations, B13). The Perl quirk of also extracting a singleton whose name equals a recruited pair's normalised name is not reproduced. Parity (P7) is assessed on inputs where these do not apply |
| D48 | **(new v3.15, decided 2026-10-26) Default graph target policy: the whole ARG-connected component.** After an assembly, every segment of every connected component of `strain_graph.gfa` that contains an ARG segment (all branches and orientations) becomes a separate, unchanged KMA recruitment target, so newly extended regions recruit reads further out in the next round (progressive extension). Segments are never joined and no connection between flanks is inferred; components without an ARG segment are excluded and counted (segments, bp). Applied after **every assembly in schedule A** and after **each periodic assembly in schedule B** (there it gives the next cycle-start targets; rounds without assembly add the active pool as templates, D29). **Schedule C** has no intermediate graph and keeps read-based recruitment from the seeds to the final assembly. The one-link policy and the scaffold-only rule stay as experimental controls; their historical results are unchanged. Recorded per round: target-set size and growth, components included/excluded, branching, link distance, repeat suspects, fallbacks; off-target recruitment, stopping and resources by the run and the analysis. Safeguards against runaway expansion through repeats: proposed (`06_Msg_plan.md` §10), monitoring only until approved |
| D49 | **(new v3.16, adopted provisionally 2026-10-26 after validation jobs 181041/181042; **superseded as the primary rule by D50 on 2026-10-28, kept unchanged as the comparison rule `seed-consistent`**; the 0.97 value is not a final biological threshold) Recruitment anchors for graph targets.** A graph segment starts the D48 traversal only if it is **seed-consistent**: its KMA alignment to a seed, trimmed only to the related part (best window at 80%), has substitution identity ≥ 0.97 over ≥ 100 bp and more than the link overlap (indels not counted). Candidate ARG hits that fail this (e.g. a 90% non-target homolog) are recorded, not targeted. The candidate criterion for `arg_hits.tsv` and the evaluation (spec §3.1) is unchanged. Evidence and validation plan: `06_Msg_plan.md` §11 |
| D50 | **(new v3.17, decided 2026-10-28) Primary graph-anchor rule: original-compatible `legacy-match`.** A strain-graph segment is an anchor exactly when targetAsm.pl's selection reports it: `kma -i SEGMENTS -tmp -t_db SELECTION_DB -ID 50 -na -nc -a -proxi -0.7` against the run's selection database (the initial targets indexed with `-m 14`), then `matchAsm` (every segment named in `.frag.gz`). No identity threshold and no `-mrs 0` (it re-admits ≥ 85% homologs and reproduced the F6 off-target recruitment of job 181007, read for read). Anchors start the D48 traversal (whole ARG-connected components, each segment a separate target). Used by A-graph and B(3) in every A/B/C experiment; the D49 rule (`seed-consistent`, ≥ 0.97) stays unchanged as a comparison arm. Evidence (`06_Msg_plan.md` §12–13): Python selection = the Perl `matchAsm` (extracted and run with perl); on F2/F3/F4/F6 the targets and recruited reads equal those of the D49 run 181041 in every round. On CAMI sample_4, 33 genuine target loci are 92–97% identical to their detected seed: legacy-match anchors them, D49 would not; no non-target locus lies in that band. Known limits: homologs ≥ 92% are anchored (none in sample_4), and a segment with a gene cut off at its end plus unrelated flank is not reported by KMA (as for the original scaffold selection) |
| D52 | **(new v3.18, decided 2026-10-28) Seeds = every gene of ARGprofiler's unfiltered `mapstat`.** ARGextender 2.0 reads the unfiltered KMA `<sample>.mapstat` of the upstream PanRes screening and takes the PanRes sequences of all listed genes as seeds (round-0 targets and selection database), with no identity, coverage or depth threshold. The upstream statistics of every seed are recorded (`<prefix>.seeds.tsv`, formulas of `mapstatFilters.R`) and the upstream KMA header is kept in the manifest. The final contigs are annotated against the complete PanRes (D34). `mapstat.filtered` is refused (recognised by its added columns). Filtered seeds are **not** a production option; the earlier filtered-seed results stay as historical benchmarks. Supersedes the seed source of D2. Details and the sample_4 verification: `13_seed_selection.md` |
| D53 | **(new v3.19, decided 2026-10-28) Streaming read handling is the default** (`--read-store stream`): only file paths and counts are held; each round's pool and the original names of new reads come from one sequential pass over the input files, by record position. Validated on CAMI sample_4 (519 seeds, A-scaffold, jobs 182096/182097): reads recruited, pool FASTQs (SPAdes inputs), SPAdes scaffolds and history byte-identical in all 15 rounds; peak memory 18.1 → 0.52 GB, runtime +12%. KMA stays multi-threaded as in targetAsm.pl; the resulting order-only differences of selections and outputs are accepted. The in-memory store is kept for comparison. `planning/12_streaming_reads.md` |
| D54 | **(new v3.20, decided 2026-10-30) Optional graph-anchor rule `bandage-reduce`** (supervisors' suggestion; the default stays `legacy-match`, D50). A segment is an anchor when a seed has a BLAST hit on it: `Bandage reduce GRAPH OUT --scope aroundblast --query SEEDS --distance 0` (blastn with Bandage's defaults, megablast), optionally with Bandage's hit filters (`--bandage-min-identity`, `-min-alignment`, `-min-query-coverage`, `-max-evalue`, `-min-bitscore`; off by default). Anchors start the D48 traversal unchanged. Bandage 0.9.0 and BLAST+ 2.17.0 come from the pinned `argextender-bandage` environment (`--bandage-prefix`), are version-checked and recorded in the manifest and checkpoint. Bandage crashes instead of writing an empty graph when no hit remains; that case (recognised by its message) gives no anchors and the usual scaffold fallback. Anchor-only comparison on the 15 strain graphs of CAMI sample_4 (job 182606): reduce shares 583 of KMA's 590 anchors in round 14 and gives +2% target bp; over all rounds it adds 104 target-ARG segments and ~900 segments that are not target ARG, and drops KMA's 123 no-ARG anchors; Bandage's own `--distance 100` neighbourhood equals our component traversal in every round; `querypaths` (defaults) misses 3.1 Mb of target-ARG segments and is not used. Whether to make it the default depends on whole benchmark runs and on tuning its filters |
| D55 | **(new v3.21, decided 2026-10-31) Default graph-anchor rule: `bandage-reduce` with identity ≥ 90% and alignment ≥ 100 bp** (supersedes the default of D50; `legacy-match` stays available, and as the rule of the existing KMA-anchored runs). Filters chosen on the 75 strain graphs of the five CAMI A-graph runs (job 182651, `slurm/bandage_tune.py`): our BLAST search equals Bandage's anchors unfiltered in 75/75 graphs; at the last round, summed over the samples, these filters anchor 1,629 target-ARG segments (KMA 1,612) and 106 segments on no ARG locus (KMA 242; unfiltered Bandage 467); higher identity loses genuine 92–97% targets. Whole A-graph runs with the rule on samples 0/2/3/4/6 (job 182681; evaluations 182682–182686, all arms re-scored identically): correct flank at recoverable targets 3.121 vs 3.122 Mb (< 0.1% per sample), incorrect flank 0.450 vs 0.448 Mb, contig bp without a target 0.64 vs 0.75 Mb (−15%; −17 to −22% on four samples), reads recruited −2% with slightly higher precision; the Bandage step costs ~1 min per 15-round run (larger slowdowns traced to a slower node). Bandage and BLAST+ come from `argextender-bandage` (`--bandage-prefix`); `--bandage-no-filters` or explicit filter options replace the defaults. Scaffold-target runs (compat, schedule C) need no Bandage. B(3) is rerun with the rule for a consistent comparison |
| D56 | **(new v3.22, decided 2026-11-04) Graph targets simplified: Bandage anchors + NetworkX connected components only** (supersedes the policies of D48 and the anchor rules of D49/D50/D54; D55's filters stay the defaults). After each assembly the strain graph (or final graph) becomes an undirected `networkx.Graph` (segments = nodes, links = edges, orientation ignored); `nx.connected_components()` gives the components, and every component holding at least one Bandage anchor (`Bandage reduce --scope aroundblast --distance 0`, identity ≥ 90%, alignment ≥ 100 bp) is kept whole, all segments regardless of length or distance; components without an anchor are excluded and counted. Each segment is written unchanged as its own target. The diagnostics (branching ends, bubbles, repeats, repeat suspects, link distances) are still recorded, never used to remove segments. Removed: the `one-link` policy and `--graph-policy`, `--graph-depth`, `--graph-min-length`; the KMA anchor rules `legacy-match` and `seed-consistent` and `--graph-anchor-rule`. New code `src/argextender/graph/graph_selection.py` (replaces `neighbourhood.py` and `targets.py`); `bandage.py` and `gfa.py` unchanged; the retired modules (with `kma_segments.py`) are kept in `src/argextender/graph/archive/` for the historical analyses. On every fixture graph, from every anchor set tested, the selection equals the retired D48 traversal (segments, order, distances, exclusions, flags). networkx 3.4.2 (conda-forge) added to `argextender-dev` (job 190239; nothing else changed). Checkpoints of earlier graph runs resume only if they used whole components with Bandage anchors; earlier KMA-anchored runs need commit 920a47c or earlier |
| D57 | **(new v3.23, decided 2026-11-07) Experimental schedule T: recruitment to the contig ends, the previous contigs as SPAdes trusted contigs** (A, B and C unchanged). T assembles after every round, as A. From round 1, KMA recruits only to the 400 bp ends of the previous round's selected scaffolds (`<name>_left`, `<name>_right`; contigs ≤ 800 bp whole), and SPAdes receives that round's complete `selected.fasta` with `--trusted-contigs`. Round 0 is A's: the seeds, no trusted contigs (PanRes references are not contigs of the same genome, which the SPAdes manual requires). The SPAdes mode stays the legacy choice (`--meta` for paired reads, `--sc` for singletons only). Profile compat with scaffold targets only; fixed-rounds required, because the ends keep the targets' size flat, so Σ readCountAln no longer measures growth. SPAdes 3.15.5 test outside the pipeline (job 199356; sample_6 of A-scaffold, rounds 1 and 14, `runs/dev/trusted_contigs_test/`): `--meta`, standard and `--isolate` all accept `--trusted-contigs` (metaSPAdes' library check allows it although its message says otherwise; the manual calls hybrid metagenome assembly experimental). In round 14, with reads recruited to the ends only, the middles of contigs > 800 bp survive at 18% without trusted contigs and 99.8% with them (`--meta`; 160 of 177 long contigs intact vs 64); selected bp +0.6% over the trusted input. Standard SPAdes extends more (+1.9%, longest scaffold 25 kb vs 11 kb) but was not adopted: its accuracy is unknown and `--meta` keeps T comparable with A, B and C. Risk: the contig middles are no longer re-checked by reads each round, so a misassembly can persist. Benchmark arm `T-scaffold` (`slurm/cami_bench_arm.sbatch`) against A-scaffold on correct and incorrect flank. Code: optional `trusted` in `LegacySpades`, `write_contig_ends` and `GraphTargets.end_bp` in `graph_selection.py`. **Result (v3.24, 2026-11-07): T extends less than A.** T-scaffold on CAMI Toy Gut samples 0/2/3/4/6 (job 201161, inputs identical to A-scaffold, round 0 identical): correct flank 2.74 vs 3.02 Mb (−9.5%; −7.7 to −13.2% per sample), incorrect flank 0.53 vs 0.56 Mb (−4.3%), % correct 0.5–1.6 points lower and N50 lower in every sample (evaluation job 201222, `runs/cami/simple_bench_182133_T/`); peak memory 0.26–0.28 vs 0.45–1.05 GB, run time similar or up to 26% lower; the round-14 read pool 3–6× smaller. Survival of the previous round's long contigs (job 201223, `slurm/cami_trusted_survival.py`, A-scaffold as control): middles kept 99.6% (A 99.9%) round to round and to the final round, so the trusted contigs prevent the loss of the unrecruited middles; long contigs intact in one selected contig 76% vs 84% (lower bounds in both arms: 31-mers shared between records are not counted). **Follow-up (v3.25, 2026-11-08): restricted recruitment causes the loss, and trusted contigs add no gain; T is not adopted, A stays.** New option `--contig-end-bp` (schedule T only; default 400, 0 = whole contigs), arms T1000-scaffold (job 201521) and T-whole-scaffold (A's recruitment with trusted contigs, job 201522), same samples and inputs; evaluation job 201523, `runs/cami/simple_bench_182133_T2/`. Correct flank against A-scaffold (3.02 Mb): T-whole 2.99 Mb (−1.0%; −3.7 to +0.3% per sample), T1000 2.78 Mb (−8.2%; −6.3 to −10.0%), T 2.74 Mb (−9.5%); incorrect flank against 0.556 Mb: T-whole +1.3%, T1000 −3.9%, T −4.3%; % correct A 84.5, T-whole 84.2, T1000 83.9, T 83.7. Longer ends recover only 1.3 points, so end length is not the main limit (the earlier explanation that 400 bp recruits too few reads does not hold). T mainly assembles less flank rather than less accurate flank (v3.26): total flank A 3.58 Mb, T-whole 3.56 Mb (−0.6%), T1000 3.32 Mb (−7.5%), T 3.27 Mb (−8.6%); correct / total 84.4, 84.0, 83.7, 83.6%; of the 0.31 Mb T lacks, 0.29 Mb is correct flank. Reads per assembly fall but reads found do not: round-14 pool A 1,502,754, T-whole 1,502,130 (1.00×), T1000 577,456 (0.38×), T 344,774 (0.23×); unique reads ever recruited A 1,567,812, T-whole 1,564,498 (1.00×), T1000 1,521,840 (0.97×), T 1,507,686 (0.96×). More reads do not simply give more flank: T1000's pool is 1.7× T's for 1.3% more total flank, and in sample_6 T recruited slightly more unique reads than A with 8.7% less total flank. Why ends-only recruitment extends less is untested; one candidate is that each assembly sees only part of the reads found so far. The memory saved (T1000 peak 0.28–0.43 GB against A's 0.44–1.05 GB) is not worth the loss and run time is similar. Five samples of one dataset: differences of about 1% may be noise. **All eight Toy Gut samples (v3.27, 2026-11-10)** confirm the ranking: T-scaffold, T1000-scaffold and T-whole-scaffold on samples 12/15/18 (jobs 201703–201705, into `runs/cami/bench_toy_extra/`, reusing its A-scaffold runs with the same settings; inputs identical by checksum; evaluation job 201706), combined with the five-sample table in `runs/cami/simple_toy_gut_8_T/simple.tsv`. Against A-scaffold (correct flank 5.11 Mb, incorrect 1.10 Mb, total 6.23 Mb, 82.2% correct): T-whole correct −1.7%, incorrect +0.4%, total −1.2%, 81.9% correct (lower than A in seven of eight samples, −4.3 to +0.3%); T1000 −11.6%, −5.2%, −10.4%, 81.2%; T −13.0%, −7.8%, −12.0%, 81.4%. The ends-only loss is larger on samples 12/15/18 (T −18.0% correct flank, against −9.5% on the first five; sample_18 −24.6%), and longer ends still recover only 1.4 points. Run times of the A-scaffold runs on 12/15/18 (1 November, other jobs running) are not comparable with the T arms |
| D58 | **(new v3.28, decided 2026-11-11) Schedule T selects from SPAdes `contigs.fasta` instead of `scaffolds.fasta`** (A, B and C unchanged: `scaffolds.fasta`, as targetAsm.pl). Reason: the SPAdes manual asks for reliable contigs as `--trusted-contigs`, and scaffolds can join contigs over N-gaps. The KMA + matchAsm selection (`-ID 50 -na -nc -a -proxi -0.7` against the seeds) now runs on `contigs.fasta`; the selected contigs are both the end-recruitment targets and the next round's trusted contigs, unchanged otherwise. Recorded as config `select_from` (None = the schedule's choice; `contigs` only for T); checkpoints from before D58 resume with `scaffolds`. The scaffold-selecting arms (T-scaffold, T1000-scaffold, T-whole-scaffold and their `-sasm-k25` versions) are retired in `slurm/cami_bench_arm.sbatch` (their runs came from commit 6fa206e); new arms T-contigs, T-whole-contigs, T-contigs-sasm-k25 and T-whole-contigs-sasm-k25 (commit af23055). Check before the benchmark: in all 705 A and T assemblies of the CAMI runs, `contigs.fasta` and `scaffolds.fasta` were byte-identical in 703; the two others (T-scaffold sample_0, rounds 5 and 14) each had one scaffold joining two contigs with a 100 bp N-gap, never selected, and no selected sequence ever contained an N or differed from a contig. SPAdes 3.15.5 also splits trusted contigs at runs of ≥ 10 N itself (`preprocess_contigs.py`). **Result: identical to the scaffold-based arms.** All eight Toy Gut samples (jobs 206117–206120, `runs/cami/cami_human_gut_trusted_contigs/`, evaluation job 206153, `runs/cami/simple_cami_human_gut_trusted_contigs/simple.tsv`, seeds from T-contigs = the same seeds): in 25 of the 26 runs with a scaffold-based counterpart, contigs, total and correct flank are exactly equal; the exception is T-contigs sample_0 (the sample with the N-gap scaffolds), +1.07% correct flank (344,805 vs 341,147 bp). Eight-sample correct flank: T-contigs 4.454 Mb (T-scaffold 4.450), T-whole-contigs 5.026 Mb (= T-whole-scaffold); run-time differences are within node-to-node variation. New mapping-only rows for samples 12/15/18 complete the mapping-only T arms on eight samples (T-whole-contigs-sasm-k25 5.105 Mb correct flank, T-contigs-sasm-k25 4.547 Mb; no mapping-only A-scaffold on 12/15/18). The D57 conclusions stand. All runs with their metrics, old and new, in `runs/cami/trusted_contigs_plot/simple_metrics.tsv` (column `select_from`) |
| D60 | **(new v3.29, decided 2026-11-13) Flank window threshold for the CAMI evaluation: ≤ 2 differences per 100 bp window (≥ 98% identity)** (was ≤ 1, §3.3 and evaluation spec §3.3; everything else in the rule unchanged: 100 bp windows, breakpoint at the first failing window, N gaps and draft-sequence ends unscored, assignment by the most correct flank). Reason: the ≤ 1 rule cuts a flank at the first window with two differences and counts every later base as incorrect, even where the contig stays colinear with the true genome, so one pair of nearby substitutions (likely with CAMI strain variation) turns an otherwise right flank into incorrect flank. Code: threshold parameter `max_diff` in `refscore.score_side`/`assess` (default `MAX_DIFF` = 1, the original rule, so earlier scripts and the fixture scorer are unchanged); `CAMI_MAX_DIFF` = 2 is the default of `--max-diff` in `slurm/cami_final_loci.py` and `slurm/cami_simple_eval.py` (column `max_diff`; several thresholds from one minimap2 run, each scored and assigned on its own, `cami_evaluate.score_contigs_thresholds`); `cami_simple_eval.py` also takes several `--bench`. **Sensitivity test** (job 207929, `slurm/cami_d60_eval.sbatch`, `runs/cami/d60_thresholds_final_loci/final_loci.tsv`; eight Toy Gut samples, the nine strategies of job 206847, 2,070 recoverable target loci, thresholds 1, 2, 3, 5): threshold 1 reproduces the earlier table in all 18,630 rows. Correct flank summed over loci rises only slightly: ≤ 2 vs ≤ 1 +0.1 to +2.0% per strategy (T-contigs-sasm-k25 the most), ≤ 3 vs ≤ 1 +0.5 to +2.6%, and ≤ 5 falls below ≤ 3 in most strategies; the strategy ranking is the same at every threshold (B3 highest, A and T-whole close, T-contigs lowest), so the D57/D58 conclusions do not depend on the threshold. For one placement correct flank never shrinks with the threshold; every drop (287 locus steps) comes from reassignment: at a looser threshold a contig fits an identical copy elsewhere better and moves there (246 loci lose their contig, 41 get another), losing 328 kb (1→2), 167 kb (2→3) and 587 kb (3→5) against 741, 453 and 349 kb gained. ≤ 2 was chosen as the conservative value (≤ 3 adds little more, ≤ 5 is dominated by reassignment); a check with the threshold-1 assignment kept fixed was considered and not run. Of the 2,070 loci, 1,092 are recovered by at least one strategy at some threshold; most of the others have identical gene copies credited to a sibling copy. **Tried first and dropped (same day):** a count-all scoring (colinear flank to where the alignment ends, differences counted) with its own assignment by the most colinear flank (job 207914, `runs/cami/d60_toy_gut_8_final_loci/`, superseded; its simple table cancelled): it preferred slightly longer but divergent placements (e.g. 1,273 bp with 30 differences over an exact 1,134 bp flank on another locus), credited 471 of 9,245 recovered loci elsewhere, left 270 without a contig and gave less colinear flank than the strict assignment (61.6 vs 62.7 Mb); the code was removed. Next: simple table at ≤ 2 with ≤ 1 alongside (`slurm/cami_d60_simple.sbatch`) |
| D42 | **Confidential data.** No development dependency on existing (confidential) graph files: graph processing is developed and tested on synthetic data only; real-data validation is done later on the authorised HPC. v2 P12 and Q3 are withdrawn |

---

## 5. Engineering defaults (approved for M1, 2026-10-21)

| ID | Default |
|---|---|
| P1 | User-space **micromamba**; two environments (D44): `argextender-baseline` (KMA 1.4.9, SPAdes 3.15.5, Perl) and `argextender-dev` (KMA 1.6.18, SPAdes 3.15.5, Perl, Python 3.12, test tools, git) from conda-forge/bioconda. No sudo |
| P2 | Python ≥ 3.11; `click`, `pydantic` v2, `PyYAML`; dev: `pytest`, `ruff`, `mypy`. `pyproject.toml`, `src/` layout, package and command `argextender` |
| P5 | Both Perl scripts vendored **unmodified** under `legacy/` with LICENSE (Apache-2.0), source and SHA-256. Instrumentation applied at run time in the work dir |

Still open, needed by the listed milestone (recommendations from v2 unchanged unless noted):

| ID | Question | Recommendation | Needed by |
|---|---|---|---|
| P7 | Parity definition | **[DECIDED 2026-10-25]** Python `compat` against the **stopping-corrected comparator** (validated 12/12, jobs 180690–180691) (the vendored script does not terminate after a plateau), both with **the same KMA (1.6.18) and SPAdes** and matched settings (D44): identical recruited read-ID sets per round; contig sets equal after alignment; `threads = 1` in integration tests | M3 |
| P8 | Contig annotation aligner (identity/coverage for `arg_hits.tsv` and evaluation) | BLASTn | M3/M5 |
| P9 | Truth definitions | **`03_evaluation_spec.md` v2, provisionally approved 2026-10-21** (candidate hit ≥ 90%/100 bp; complete ≥ 90% coverage; 100 bp windows at ≥ 99%; 1 kb contexts; ≥ 5×; 5 kb cap; 500 bp context; 1/5/10/20 kb windows). Recovered-ARG identity ≥ 99% to the assigned source occurrence approved; reference-dataset rule (spec §3.6) provisionally approved, finalised at dataset preparation; minimap2 starting parameters approved pending validation (§7). Open: guard margin (2 pp) and δ (0.05/0.10/0.15), to be agreed before M5 | finalise before the benchmark |
| P10 | Safety-limit values | Set from M2 baseline pool sizes and the memory of the Slurm node type used for the comparison, not tuned (§8.1) | M4 |

---

## 6. Workflow structure (assembler-independent)

```
active_pool ← ∅ ; targets ← seeds
for r in 1..R:
    templates  = targets ∪ active_pool        # D29; active_pool is ∅ right after a cycle
    hits       = KMA(all input reads → templates)                           # legacy flags
    new        = (hits ∪ mates(hits)) − active_pool                         # normalised IDs, D26/D32
    active_pool ← active_pool ∪ new ; history.record(r, direct/rescued)     # D31
    check safety limits → may end recruitment                               # D35
    if schedule.assemble_after(r) or r == last round:
        asm      = spades_meta(active_pool)                                 # D38
        targets  = target_extractor.extract(asm, seeds)                     # strain-graph neighbourhood (v2) | selected scaffolds (compat, A-scaffold)
        active_pool ← ∅                                                     # D30
final outputs from the last valid assembly:
    .fasta = selected sequences ; .gfa = full graph
    .frag.gz / .frag_raw.gz = KMA(selected contigs → complete PanRes, -a)  # D34
```

- **Two slots:** `Assembler` (SPAdes 3.15.5 `--meta`; MEGAHIT only as fallback) and `TargetExtractor` (`strain-graph` for v2, `scaffolds` for `compat` and the A-scaffold arm). The interfaces stay, so the fallback does not change the scheduling logic. The config validator rejects combinations that cannot work (e.g. `strain-graph` without `--meta`, i.e. single-end data).
- Schedule A with the legacy extractor and the legacy stop rule is `compat`.
- Under A the pool is reset after every round, so each round recruits against the current targets only, exactly as in the legacy script. Under B and C the reads recruited since the last cycle are added to the templates of every following round until the next cycle.

---

## 7. Recruitment between assembly cycles (rounds without assembly)

**Decided (D29–D32):** templates = cycle-start targets + whole active pool (direct and rescued, both mates); pool reset after each cycle; history kept; no sequence deduplication; reads tracked by normalised ID.

**Why mate rescue matters here:** read templates extend by up to about one read length per round through overhang (`-mrc 0.25`), plus about one insert through rescued mates. Rescued mates are also the most likely route into repeats, hence D31's separate counts.

**Cost note [inference, to be measured]:** every round, in every schedule, is a full KMA pass over all reads. B and C save assembly time only; their template sets grow between cycles, and C's final assembly can be larger than any of A's. Efficiency gains are therefore measured, not assumed.

**What KMA source reading suggests [01 §12.4; not yet tested]:**
- `-ID 50` gates `.res`/`.mapstat`, not `.frag.gz`, so it should not drop recruited reads.
- `.frag.gz` lines for a template are written only after the template passes KMA's significance test (p ≤ `-e` and score > expected). Short read templates with few overlapping reads might fail it, silently losing reads. **Main risk.**
- With `-1t1` a pool read maps to its own copy and stays in the pool; a new read needs one passing template.
- Recruitment uses query names (`.frag` column 7); template names only matter for provenance.

### 7.1 V1 feasibility milestone (D36)

**Outcome (2026-10-21, `docs/reports/V1_report.md`, accepted by the user): qualified GO for read templates** (recall at ≥ 38 bp overlap was 98.9% with 1% errors, below the planned 99%; the threshold is not changed retrospectively and the misses stay reported) **and GO for short graph-segment templates**, with two findings carried forward: (1) KMA recruits reads from paralogous regions down to ~85–90% identity for every template type, legacy contigs included; (2) with Illumina-comment or SRA-style read names, KMA's output cannot tell which mate matched, so the direct/rescued counts (D31) need mate-specific handling in M3 (run R1 and R2 separately, or internal mate-specific names). Keep `-1t1` (recall drops without it). The significance gate and `-ID 50` never removed a supported read.

Plan as approved:

Before M4 and M-sg. Synthetic cases only, **KMA 1.6.18** (the development version, D7) with the legacy flags:
1. Correctness: templates = reads from one region of a synthetic replicon; queries = all reads. Expected: reads overlapping a template by ≥ x bp are recruited (recall vs overlap length). Repeated without `-ID 50`, without `-1t1`, with 0.5–1% errors, with mixed templates (ARG reference + reads), and with one and two supporting reads per template (significance gate).
2. Names: Illumina-style headers (spaces, comments, `/1` `/2`) as templates and queries.
3. Scaling: 10³–10⁶ templates; index time, mapping time, peak memory on the VM.
4. **Short graph-segment templates (added v3.1):** synthetic segment-like templates of about 50–500 bp, alone and mixed with longer sequences. Same measurements as point 1: recall of overlapping reads, off-target reads, and whether short templates fail KMA's significance gate.
5. Report with a go/no-go recommendation, separately for read templates and for short segment templates. Go: recall ≥ 99% for reads with sufficient overlap, no unexplained failures, memory compatible with M2 pool sizes. No-go: reported to the user; no switch of recruitment method without a decision (D25).

### 7.2 Strain-graph targets (D38) and their feasibility test

**What is known [CONFIRMED, 01 §11.3]:** SPAdes writes `strain_graph.gfa` only in `--meta` mode (paired-end), after preliminary simplification and repeat resolution and before the second-phase simplification, from the last k iteration. The user observed on real data that it contains more segments than the final graph. **More segments do not by themselves mean more useful information:** extra segments can be preserved alternative contexts (wanted) or unremoved error branches and bulges (which make recruitment less specific).

**Target extraction (superseded on 2026-10-26 by D48: the default is the whole ARG-connected component; the rule below is kept as the one-link control):**
1. Parse the GFA segments and links (with segment coverage where present).
2. ARG segments: segments to which a seed aligns.
3. Neighbourhood: the ARG segments plus segments within *d* links of them (starting point *d* = 1), optionally only segments ≥ a minimum length.
4. Write the neighbourhood as FASTA; it is the next round's KMA templates.

The rule and its few values (*d*, minimum length, whether non-branching chains are joined) are set **once on synthetic fixtures** and then frozen before the main comparison. No broader parameter search.

**Feasibility milestone (M-sg), synthetic only (D42):**
- Fixtures: the same ARG in **two different genomic contexts** (main case), a single context, and an ARG flanked by a repeat; generated by the M2 fixture generator, assembled with the pinned SPAdes.
- **Flank preservation:** are both contexts' flanks represented in the strain graph and connected to the ARG segments, compared with what the final selected scaffolds keep?
- **Recruitment specificity:** one recruitment round with strain-graph targets vs scaffold targets on the same pool: recall of reads from the true flanks and off-target reads (fixtures have per-read origin).
- **Go/no-go** considers both flank preservation and specificity. No-go → report, then decide on the MEGAHIT fallback with the user.
- Validation on real data later, on the HPC (D42).

**Observation from the SPAdes 4.3.0 probe (01 §13.4) [PROPOSAL for M-sg, not decided]:** on an error-free two-context case the final scaffolds break at the ARG, so the legacy selection keeps only the bare ARG (B4 reproduced), while a one-link graph neighbourhood recovers both contexts. There the strain graph equalled the final graph, so the gain came from using a graph neighbourhood at all. M-sg could therefore apply the same extractor to `assembly_graph_with_scaffolds.gfa` as a cheap check that the strain graph itself adds information (with sequencing errors, variants, repeats). Left for the user to approve with M-sg.

**Known risks:** short segments make KMA permissive (25% of the read *or the template* must align) and may fail KMA's significance gate (tested in V1 point 4); ARGs split across segments; branches into repeats.

### 7.3 SPAdes version: compatibility summary for D43 (01 §13)

| Question | SPAdes 4.3.0 vs 3.15.5 |
|---|---|
| `--meta` still writes `strain_graph.gfa`? | **Yes**, from the same function, from the last k iteration (confirmed in source and on aarch64) |
| Same simplification stage? | **Same stage order**; `meta_mode.info` and `simplification.info` byte-identical. The simplification code was rewritten for speed in 4.0.0, so identical graphs are not guaranteed |
| Information for ARG-associated recruitment | Strain graph still has segments and links only; on a two-context synthetic case it keeps the ARG linked to both contexts. A version comparison of strain graphs needs x86-64 (3.15.5) |
| Runtime / memory | Changelog: faster simplification (4.0.0), lower RAM in distance estimation and repeat resolution (4.1.0), `--frugal` (4.3.0). **Not measured**; ARGextender's targeted assemblies are small, so gains may be minor |
| ARM64 | **Native** bioconda builds (4.0.0+); 4.3.0 runs on the VM |
| ARGprofiler compatibility | All legacy SPAdes options and output file names unchanged. **The final `.gfa` format changes** (GFA v1.2 by default); `--gfa11` restores v1.1 paths (plus an `H` line). The pipeline's env pin (3.15.5) would need updating only if the pipeline itself upgrades |
| Fairness of A/B/C | Unaffected if one version is used for all strategies and the A-scaffold arm. Mixing versions would confound Perl-vs-Python comparisons; a version-bridge check (A-scaffold on 3.15.5 vs the new version, same fixtures and samples) would quantify the assembler-version effect |

**Recommendation [PROPOSAL]:** keep 3.15.5 now (as decided). Revisit after M3 parity on x86-64: run the version-bridge check, and adopt 4.3.0 for A/B/C only if the effect is small and documented, with `--gfa11` for the final `.gfa`. SPAdes 4.3.0 on the ARM VM could also serve for **local development smoke tests only** (never for reported results); that, too, needs approval.

---

## 8. Stopping and safety

### 8.1 Phase 1 (main comparison)

| Rule | Use |
|---|---|
| `fixed-rounds` (R) | **The stop rule for A, B and C in the comparison** (D33). R is informed by the Perl baseline's stopping rounds |
| `saturation:legacy-readcount` + `fixed-cycles` | `compat` only, for reproducing the baseline |
| Safety limits | Always on, identical for all strategies (D35) |

**Safety limits and actions (D35).** Values per P10 (from M2 pool sizes and VM memory, not tuned):

| Limit type | Examples | Action when triggered |
|---|---|---|
| Recruitment growth | active pool reads, template bp, growth ratio per round | Stop recruitment; record `stopped_by = safety:<limit>`; run the final assembly **if** the pool is within the assembly-safe size; otherwise skip it and keep the last valid result |
| Assembly-safe size | max reads/bp passed to the assembler, derived from measured assembler memory | Decides whether the final assembly is attempted |
| Run resources | wall time, assembler memory failure | Abort the step; keep the last valid result; record the cause |

Flagged runs stay in the results. Every analysis reports how often each limit triggered per strategy.

**Saved pools for several R from one run [PROPOSAL, approved in principle with D33].** Recruitment up to round r does not depend on the final R. Pools are saved at selected rounds (e.g. r = 5, 10, 15, …) and assembled afterwards, giving B(R) and C(R) at several R from one run per sample. A produces its trajectory anyway.

### 8.2 Per-round counters (every profile, written to `rounds.tsv`)

| Counter | Definition |
|---|---|
| `direct`, `rescued` | reads recruited in the round, by provenance (D31) |
| `new_direct`, `new_rescued` | of these, reads not in the active pool before the round |
| `active_pool` | reads in the active pool after the round |
| `history_total` | distinct reads ever recruited |
| `n_templates`, `template_bp` | size of the KMA template set |
| `matched_frag_ids` | unique query IDs in `.frag.gz` |
| `readcount_aln` | Σ `readCountAln` (`compat`, with `-ef`) |
| `cycle`, `assembled`, `stopped_by` | schedule state |
| timings, peak memory | per step |

### 8.3 Phase 2 [LATER]

After the strategy is selected: extension behaviour over successive rounds, and stop rules (alternative saturation metrics, flank-length stopping with its aggregation rule, flank-gain), reusing the counters and saved pools from Phase 1. Planned when Phase 1 is complete; not developed before.

---

## 9. ARG-containing contig validation

Unchanged from v2: selection = legacy rule (D16); v2 adds `arg_hits.tsv` (one row per contig–seed hit: identity, seed coverage, coordinates, strand, truncation, flank lengths) with classes `complete`, `partial-truncated`, `partial-internal`, `low-identity` (thresholds 0.9/0.9 as defaults; their predictive value is a [LATER] question). All classes are kept.

---

## 10. Evaluation

### 10.1 Truth tiers
**T-full** (references + read origin), **T-ref** (references only), **T-none** (reads only). The number of benchmark datasets with truth is **unknown until dataset selection** (open, §14).

### 10.2 Metrics
- **Accuracy (truth tiers):** correct flank length per ARG instance (bp aligning colinearly to the true context at ≥ 99% identity up to the first breakpoint), flank precision (correct / (correct + incorrect)), ARG instance recall, context recall, misassemblies.
- **Recruitment (T-full):** precision/recall of recruited reads per round, **separately for direct and rescued reads** (D31).
- **Paralog recruitment (explicit limitation, V1):** KMA recruits reads from homologous regions down to ~85–90% identity for every template type. Measured per strategy: recruited reads originating from annotated paralogous regions (recruitment specificity), and flank bp that align to a paralog instead of the true context (part of incorrect flank length / flank precision).
- **Without truth:** descriptive and consistency metrics only (pool growth, ARG contigs by class, read-pair support of ARG–flank junctions, agreement between strategies). Never read as correctness.
- **Cost:** wall and CPU time per stage, peak memory, peak disk, KMA passes, assembly time, safety-limit triggers.

### 10.3 Truth definitions (P9, fixed before M2 ends)
Coverage floor for recoverable instances, the 99% identity and breakpoint rule, context-distinctness rule, circular replicons, allele matching.

### 10.4 Strategy selection [PROPOSAL, awaiting decision]
The user prioritises correct flank recovery, then cost, with a non-inferiority approach. Proposal for discussion:

- **Primary metric:** per sample, the mean over recoverable ARG instances of **correct flank length (upstream + downstream), each side capped at 5 kb**. The cap keeps a few long contexts from dominating; 5 kb is a proposal.
- **Guard metric:** flank precision. A strategy must not be lower than A by more than 2 percentage points (proposal).
- **Comparison:** per-sample ratio strategy / A on the primary metric, paired, dataset as a blocking factor; 95% bootstrap CI over samples.
- **Non-inferiority:** lower CI bound of the ratio > 1 − δ. **Candidate δ: 0.05, 0.10, 0.15**, to be chosen before the benchmark runs. Smaller δ needs more samples to show non-inferiority; with 25 samples, 0.10 is the likely practical choice, but this depends on the observed variance in M2.
- **Decision rule:** among strategies non-inferior to A and passing the guard, choose the one with the lowest total CPU time; if none, A.
- Runs flagged by safety limits count with whatever result they produced (no discarding).

### 10.5 Controls
1. Perl baseline on `panres2_filtered` (whole database). **On the synthetic fixtures (M2) the "whole database" is the 27-gene fixture database** (`tests/fixtures/data/panres2_filtered_subset_m2.fasta`: the 20-gene subset plus 7 `pan_27` alleles/homologs), **not full PanRes** (11,478 genes). A separate full-PanRes control is evaluated after the M2 pilot has been reviewed (decided 2026-10-23).
2. **Perl given only the detected-reference FASTA.** On synthetic fixtures this is an **oracle seed approximation**: the synthetic fixtures have no separate upstream ARG detection stage, so the scenarios' known seed ARG `pan_27` alone stands in for the detected references (decided 2026-10-23). Other ARGs in the fixtures (e.g. `pan_81` in F4, `pan_2` in F5) are not starting seeds; they stay available for annotation and evaluation (the complete fixture database, D34; truth files). A multi-seed sensitivity test may be run separately.
   **Limitation (documented, 2026-10-21; restated 2026-10-23):** control 2 changes **recruitment, contig selection and annotation**, not recruitment alone, so it does not isolate the effect of initial recruitment. In the Perl script the same FASTA is the recruitment target, the selection database and the annotation database, so restricting it changes recruitment, contig selection and the `.frag` annotation at once. Differences against control 1 are the combined effect of all three.
   **Fair comparison across controls (M2 scoring, decided 2026-10-23):** every control's final contigs are additionally annotated by an **independent post-assembly step against the same complete reference database** (on fixtures: the 27-gene fixture database), with the same rule for every control (`argextender.eval.legacy_score`, evaluation spec §11). The four legacy output files are only read, never changed. For a non-target ARG such as F5's `pan_2`, the scoring distinguishes *not assembled* from *assembled but not annotated because the gene was absent from the run's database*.
3. Python schedule A in `compat`, to prove parity: **Perl and Python with the same KMA version (1.6.18)** and otherwise matched settings, so implementation differences are not mixed with version differences (P7).
4. **Reference arm A-scaffold (D40):** strategy A with detected-reference seeds and legacy scaffold targets, alongside A with strain-graph targets. It separates the effect of strain graphs from the effect of assembly frequency; it is not a fourth strategy in the selection rule (§10.4).
5. **KMA version effect (D44):** the Perl script with KMA 1.4.9 vs with KMA 1.6.18 on identical inputs, all else equal. It measures how much changing KMA alone changes recruitment, assembly and outputs, so Perl-1.4.9 vs ARGextender 2.0 differences can be decomposed. Includes a fixture with **ambiguous or overlapping ARG hits** (near-identical alleles and overlapping reference matches), where the KMA fixes between the versions (soft `-proxi` with `-mem_mode`, separating multiple hits from one query, overlapping hits) may matter.

### 10.6 Statistics
Paired per sample; dataset as blocking factor; per-dataset results descriptive (n = 5 is underpowered); primary metrics fixed in advance.

---

## 11. Software engineering specification

Unchanged in substance from v2 §11, with these changes:
- **Package layout:** `src/argextender/`: `cli.py`, `config/`, `orchestrator.py`, `targets/` (mapstat.filtered → seeds), `recruit/` (`kma.py`, `mates.py`, `templates.py`), `assemble/` (interface + legacy SPAdes reference), `extract/` (interface + legacy selection), `stop/`, `outputs/`, `runio/` (run dir, manifest, checkpoint, history), `tools/` (subprocess runner, version capture), `validate_inputs.py`. Plus `legacy/` (vendored baseline + harness), `eval/`, `tests/fixtures/`. No `kmer`, `bbduk`, `detect` or sylph modules.
- **CLI (sketch):** `argextender run --reads-1 R1 --reads-2 R2 [--singletons S] --db panres.fa (--mapstat-filtered F | --targets FASTA) --schedule A|B|C [--every N] --max-rounds R --profile compat|v2 --out-prefix P --threads T --memory-gb M --tmp-dir D`; `argextender legacy run`; `argextender resume`; `argextender validate-inputs`.
- **Logging, error handling, debug options, checkpointing/resume, reproducibility:** as in v2 §11.
- **Outputs:** the four legacy files (D4, D34) plus `arg_hits.tsv`, `rounds.tsv`, `reads_history.tsv.gz` (D31), `run_manifest.json`, `run.log`, `events.jsonl`.
- **Version control:** git from M1.

---

## 12. Roadmap

Every milestone needs user approval before it starts and ends with a short report (what was done, test results, deviations, decisions needed).

| # | Milestone | Deliverables | Acceptance |
|---|---|---|---|
| **M1** | **Foundation + legacy harness** (§15) — *approved 2026-10-21; complete 2026-10-23 (job 179679)* | repo, env, package skeleton, vendored scripts, harness, fixture #1 | §15 |
| M2 | **Fixtures + evaluation v1 + baseline characterisation** — *in progress: fixtures verified (job 179681); pilot F2–F5 × controls 1, 2, 5 run 2026-10-23 (stop-rule infinite loop found, B4 confirmed); stopping-corrected comparator and its validation prepared; full arrays on hold* | Fixture generator (single context; IS-flanked plasmid ARG; same ARG in two contexts; near-identical alleles; **ambiguous / overlapping ARG hits**; decoy; coverage levels; paired-end). Truth files. Evaluation spec (P9). Metrics. Perl baseline on `panres2_filtered` and controls 1, 2 and 5 (§10.5: KMA 1.4.9 vs 1.6.18 on identical inputs); PanRes v2.1.0 once approved for download. Observed stopping rounds → proposal for R. Pool sizes → proposal for safety limits | Metric unit tests on hand-built contigs. Baseline scored on every fixture. Legacy bug hypotheses confirmed or refuted (incl. B13). Targeted check, separate from the strategy comparison: does KMA 1.6.18 accept an empty singletons FASTQ (with KMA 1.4.9 the baseline fails, M1) |
| **V1** | **KMA read-template and short-segment feasibility** (§7) | Synthetic tests (incl. 50–500 bp segment templates) and scaling measurements | Report + go/no-go for each template type. Can run alongside M2/M3 after M1 |
| **M3** | **Python core, `compat` profile** — *complete 2026-10-25 (report `docs/reports/M3_report.md`)* | Config/CLI, input validation, robust pairs (D26), run dir, logging, checkpoints, `KmaRecruiter` + mate rescue, provenance/history (D31), counters (§8.2), `Assembler`/`TargetExtractor` interfaces with legacy SPAdes reference, schedule A, legacy and fixed-round stop rules, detected-reference seeds from `mapstat.filtered` (D2), the four outputs incl. D34 annotation, `last-valid` | **Parity with Perl, both on KMA 1.6.18** on fixtures (P7). Kill/resume gives the same result. Input-validation tests (desynced names, empty singletons, gzip) |
| **M-sg** | **Strain-graph targets** (§7.2; needs M3 and V1 point 4) | GFA parser, ARG-neighbourhood extractor, two-context and repeat fixtures, A-strain-graph vs A-scaffold on fixtures, frozen neighbourhood rule | Parser tests on hand-made GFA; flank preservation and specificity reported; go/no-go (no-go → MEGAHIT fallback decision) |
| M4 | **Schedules B and C** (needs V1 = go) | Read-template rounds (D29–D32), pool reset (D30), final assembly, saved pools at selected rounds, safety limits and actions (D35) | B and C run on fixtures within limits; limit-trigger tests; A unchanged (regression) |
| M5 | **Strategy comparison** | Benchmark harness; fixtures, then the 25 samples; A vs B(2, 3, 5) vs C at the same R; selection report using the agreed rule (§10.4) | Pre-agreed primary metric, δ and decision rule applied as written |
| M6 | **ARGprofiler integration + containerisation** | Updated Snakemake rule using the new CLI and upstream `mapstat.filtered`; container approach chosen after checking the target environment (D28); **downstream integration tests** (D37) | The rule runs on a fixture inside a pipeline checkout; outputs match the existing rule's file set (`.fasta.gz`, `.gfa.gz`, `.frag.gz`, `.frag_raw.gz`, `_check_file_ARG.txt`) and meaning |
| Phase 2 | **Extension behaviour + stopping rules** [LATER] | Planned after M5 | Separate approval |

**Dependencies:** M1 → M2 → M3 → M-sg → M4 → M5 → M6. V1 after M1 and before M-sg/M4. Every milestone that runs SPAdes needs the x86-64 environment (D41). Benchmark samples (M5) need dataset selection.

---

## 13. Later experiments and postponed features

**[LATER] Phase 2 (after strategy selection):** extension behaviour over rounds; stop-rule comparison (Σ `readCountAln` vs unique `.frag` IDs vs newly recruited reads; flank-length stopping and its aggregation; flank gain); validation thresholds; output policy (`last-valid` vs best); frontier-only templates (D29).

**[POSTPONED]:** standalone functionality (built-in `detect`, gene-ID lists, `detected-consensus`); k-mer recruitment and BBDuk; strict pair policies; sylph screening; graph-aware flank retention; extensive parameter sweeps (incl. KMA thresholds, k, N beyond {2, 3, 5}); full-assembly comparator; Geneious (stays an optional manual-inspection tool, not a dependency); single-end assembler modes (unless datasets require single-end).

**[FALLBACK]:** MEGAHIT with reduced graph simplification, only if the strain-graph go/no-go fails (D38). Not implemented or benchmarked otherwise.

**[PENDING APPROVAL]:** SPAdes version upgrade (D43, §7.3).

**[WITHDRAWN]:** v2 P12/Q3 (existing confidential strain-graph files); replaced by synthetic assemblies (D42).

---

## 14. Open questions

**Answered 2026-10-21:** v3 scope, D29–D36, M1 approvals, U2 (option b), U3 (safety actions), U4 (no known external scripts), N values, R from the baseline, Phase 1 paired-end priority.

**Open:**
- **Strategy selection:** primary metric, guard and δ (proposal §10.4). Needed before M5.
- **Ground truth:** how many of the 5 datasets have truth. Open until dataset selection.
- **Containerisation:** Docker vs Apptainer, one vs several images; after checking the target environment and Snakemake setup. Needed before M6.
- **SPAdes version upgrade (D43):** pending explicit approval; recommendation in §7.3.
- **x86-64 test environment (D41):** resolved 2026-10-23: the HPC (`docs/hpc/README.md`); no external Git remote or CI. M1 integration and M2 baseline jobs prepared in `slurm/`, awaiting approval to submit.
- **V1:** done (§7.1): qualified GO / GO, accepted. Mate identification decided as D45.

**To check when the relevant step is approved:** PanRes v2.1.0 vs v2.0 FASTA identity (SHA-256); `pan_N` name stability; `is_discarded` genes in the FASTA.

---

## 15. M1: foundation + legacy baseline harness (approved 2026-10-21; complete 2026-10-23)

**Goal:** project foundation and a reproducible, instrumented runner for the legacy baseline, verified on one tiny synthetic fixture.

**Deliverables:**
1. Repository: `git init` (only if not already a repository); `pyproject.toml` (`src/argextender`, CLI `argextender`); `README.md`; `.gitignore`; ruff/mypy/pytest config.
2. Environment: user-space micromamba; `envs/argextender-dev.yml` and exported lock file (changed in v3.3: two environments, D44).
3. Vendored baseline: `legacy/human_microbiome/targetAsm.pl` and `legacy/original/targetAsm.pl`, unmodified, with `LICENSE`, `SOURCE.md` (URL, commit, SHA-256) and a checksum test.
4. Instrumentation patch applied at run time in the work dir; its only effect is to keep per-iteration intermediates.
5. Harness `argextender legacy run`: isolated work dir, `run_manifest.json` (command, tool versions, checksums, wall/CPU time, peak RSS), `rounds.tsv` from the instrumented trace.
6. Fixture #1: seeded generator; ~30 kb synthetic replicon containing one ARG from `panres2_filtered`; a 20-gene subset DB including it plus decoys; error-free paired-end 2 × 150 reads at ~30× with a singletons file (and an empty-singletons variant); `truth.tsv`. Small enough to commit.

**Acceptance:**
- [x] `pytest` passes: fixture determinism; truth coordinates; harness command construction; vendored-script checksums; clear error for a missing tool.
- [x] The human-microbiome script on fixture #1 produces the four files; the ARG appears in ≥ 1 output contig.
- [x] The instrumented run's final outputs equal the unmodified run's (`threads = 1`).
- [x] Manifest complete; `rounds.tsv` has one row per legacy iteration.
- [x] Empty-singletons run completes, or its failure is documented as legacy behaviour. *(Fails with KMA 1.4.9 in the first recruitment call; documented in the M1 report, verified by the integration test.)*
- [x] Test suite < 5 minutes (47 s on the HPC, job 179679).
- [x] M1 report.

**Out of scope for M1:** any v2 algorithm, V1, benchmark data, PanRes v2.1.0 download, running the original script (vendored only; it needs the DTU `fqgrep`).

---

## 16. Change log and superseded content

| Date | Version | Change |
|---|---|---|
| 2026-11-13 | 3.29 | D60: CAMI flank window threshold ≤ 2 differences per 100 bp, after a sensitivity test of 1, 2, 3, 5; count-all scoring tried and dropped |
| 2026-10-26 | 3.15 | D48: whole ARG-connected strain-graph component as the default graph target policy (one-link and scaffold-only as controls); applied at every assembly in A and each periodic assembly in B; C read-based; target-scope investigation `07_target_scope_investigation.md` |
| 2026-10-25 | 3.14 | **M3 complete** (parity with the corrected comparator on 14 synthetic scenarios, verified resume, D34 annotation check); M-sg planning started; minimap2 validation deferred until before CAMI, candidate-hit criterion (≥ 90% / ≥ 100 bp) kept for `arg_hits.tsv` |
| 2026-10-25 | 3.13 | D47: three intentional `compat` improvements over targetAsm.pl approved (validated position pairing, empty singletons, outputs from one round) |
| 2026-10-25 | 3.12 | **M3 started** (approved); P7 decided: parity reference = stopping-corrected comparator with KMA 1.6.18 and SPAdes 3.15.5; full M2 arrays deferred; graph-neighbourhood targets and schedules B/C stay separate milestones |
| 2026-10-24 | 3.11 | M2 pilot findings: legacy stop rule loops forever after a plateau with positive `iter` (§3 point 6); B4 confirmed on F3/F4; stopping-corrected comparator (`legacy/corrected/`); R measured as the first iteration without improvement (D33); P7 revised to parity against the comparator (proposal); M3 plan `04_M3_plan.md` |
| 2026-10-23 | 3.10 | **M1 complete** (Slurm job 179679: 96 tests passed, all acceptance criteria met; empty-singletons failure documented as legacy behaviour) |
| 2026-10-23 | 3.9 | Control 2 on fixtures: `pan_27` as oracle seed approximation (§10.5). Moved to the HPC (D14, D41 changed): both pinned environments created (linux-64 locks); all computation through Slurm, batch jobs in `slurm/` (M1 integration, M2 fixtures, baseline controls 1–2, KMA control 5), not yet submitted; run manifest schema 3 records host, CPU model, Slurm job and git commit; HPC requirements in `docs/hpc/README.md` |
| 2026-10-09 | 1 | First consolidated plan |
| 2026-10-12 | 1 | Dataset-specific benchmark source removed |
| 2026-10-16 | 2 | Supervisor feedback: priorities, databases (D19), counters (D20), strain-graph PoC (D21), MEGAHIT deferred (D22), sylph optional (D23), Geneious optional (D24). Archived in `archive/02_development_plan_v2.md` |
| 2026-10-21 | 3.8 | Recovered-ARG identity ≥ 99% to the source occurrence approved; spec v3: coverage requirement and unassigned loci, truth independent of assembly outputs, no double counting / fixed tie rule for ambiguous contexts, minimap2 validation cases; guard margin and δ kept open until before M5; M2 marked partially complete |
| 2026-10-21 | 3.7 | E7 approach approved for M3; evaluation values provisionally approved (P9); spec v2: candidate hit vs recovered ARG, flank rules for substitutions/indels/gaps/ambiguity, PanRes-cluster allele rule for fixtures, proposed ambiguity rule for reference datasets, minimap2 plan (D46) |
| 2026-10-21 | 3.6 | V1 E7 verifies internal mate identifiers (D45). M2 SPAdes-independent parts: fixture suite F1–F8 (+ errors, naming variants), M2 database subset with a pan_27 allele panel, evaluation module and spec draft (`03_evaluation_spec.md`, P9), metric unit tests |
| 2026-10-21 | 3.5 | V1 accepted as qualified GO (read templates) and GO (segments); paralog recruitment kept as an explicit limitation measured in A/B/C (§10.2); mate identification by internal reversible identifiers (D45); M2 started without SPAdes |
| 2026-10-21 | 3.4 | V1 completed on the VM with KMA 1.6.18 and synthetic data: GO for read templates and short segments; findings on paralog recruitment and shared mate names (§7.1); HPC check script `docs/hpc/check_hpc_environment.sh` (D41) |
| 2026-10-21 | 3.3 | KMA 1.6.18 (bioconda) for ARGextender 2.0, KMA 1.4.9 kept for the Perl baseline (D7); two environments and explicit environment selection in the harness (D44); parity on the same KMA version (P7); KMA-version control with an ambiguous/overlapping-hit fixture (§10.5 control 5, M2); V1 on KMA 1.6.18 |
| 2026-10-21 | 3.2 | SPAdes confirmed over MEGAHIT (MEGAHIT not implemented or benchmarked; fallback only); SPAdes 3.15.5 stays pinned; version upgrade pending (D43); SPAdes 4.3.0 compatibility findings (§7.3, 01 §13); proposed final-graph control for M-sg |
| 2026-10-21 | 3.1 | Assembler instructions: SPAdes 3.15.5 `--meta` with strain-graph intermediate targets, MEGAHIT fallback (D38, D39); A-scaffold reference arm (D40); platform rule (D41); synthetic-only graph development, P12/Q3 withdrawn (D42); V1 extended to short segments; new milestone M-sg (§7.2) |
| 2026-10-21 | 3 | M1 executed: KMA 1.4.9 built from source on aarch64; SPAdes 3.15.5 unavailable on aarch64 (open decision, §14) |
| 2026-10-21 | 3 | **Narrowed scope** (supervisor meeting): main analysis = strategies A/B/C with KMA; stopping rules moved to Phase 2; part of ARGprofiler, not standalone; detected references as targets; mate rescue fixed with robust pair IDs; paired-end priority; assembler/graph strategy pending; decisions D25–D37 (T1–T9, U2–U4); V1 milestone; roadmap M1–M6 + Phase 2; `.frag` files clarified as contig↔ARG mappings |

**What v3 supersedes from v2 (earlier proposals, kept in the archive):**

| v2 item | v3 status |
|---|---|
| Priorities 3–7 (whole-db vs detected as a main experiment, strain-graph PoC next, alternative recruitment/stopping, sylph, optimisations) | Replaced by §1 priorities. Whole-db vs detected → control 2 with documented limitation (§10.5) |
| D2 three detection inputs incl. built-in `detect` | D2 changed: `mapstat.filtered` (+ `--targets` for fixtures/parity) |
| D3 flank-length stopping option | [LATER] Phase 2 |
| D9 k-mer recruitment, BBDuk | [POSTPONED] |
| D10 standalone-capable modern CLI | D10 changed: serves ARGprofiler |
| D21 strain-graph PoC, D22 MEGAHIT deferred | Decided in v3.1: D38 (strain graphs, synthetic feasibility test M-sg), MEGAHIT fallback |
| D23 sylph, D24 Geneious | [POSTPONED] / optional tool |
| P3 detection, P6 pool semantics, P11 flank-length aggregation, P12 strain-graph inputs | P3 postponed; P6 decided as D29/D30; P11 [LATER]; P12 withdrawn (D42) |
| E1–E15 experiment list | E4 (schedules) is the main experiment (M5); E6, E7, E8, E11 [LATER]; E2, E3, E5, E9, E12, E13, E15 [POSTPONED]; E14 → M-sg (§7.2); E10 [POSTPONED] (single-end) |
| §7.1 KMA vs k-mer, §7.3 pair policies, §7.5 strain graph, §7.6 sylph | Archived; see §13 |
| v2 T8 interpretation ("reads mapped to the output contigs") | **Corrected:** the files are contig↔ARG mappings (§3, D34) |
| Roadmap M1–M10 | Replaced by M1, M2, V1, M3, M-sg, M4, M5, M6, Phase 2 |
