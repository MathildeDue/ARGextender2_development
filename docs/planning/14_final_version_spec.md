# 14 · ARGextender final version: specification

Status: **implemented (step 1), updated 2026-11-20.** The code is in the new repository
`/hpc/projects/2026/unseenbio/ARGextender/ARGextender2` (GitHub `MathildeDue/ARGextender2`). The equivalence runs
and the container are separate steps, and each one needs approval. §12 lists the decisions of 2026-11-20 that
changed the first draft (2026-11-19).

## 1. Goal

A minimal ARGextender that keeps only what the benchmark showed to matter:

- two strategies: `A-scaffold` (the default) and `B-graph` (an option);
- mapping-only recruitment (`kma -sasm`, k = 25);
- KMA-based flank measurement for stopping (a separate KMA call with `-sam` on the selected contigs; decided
  2026-11-19 over minimap2 because KMA is the group's own tool and the results are almost identical, §6).

It goes in a **new repository** (`ARGextender2`). This repository (`ARGprofiler2`) stays unchanged as the record
of how the benchmark results were produced.

Out of scope:

- evaluation code and benchmark scripts;
- legacy parity;
- strategy A-graph (dropped 2026-11-20; `B-graph --assemble-every 1` does the same), schedules C and T, and
  trusted contigs;
- alignment recruitment, k16, selection from `contigs.fasta`;
- the in-memory read store;
- resume and checkpoints;
- the event log and per-read history.

## 2. Repository layout

```
ARGextender2/
  argextender/
    argextender.py   CLI, round loop, stopping, final outputs
    reads.py         FASTQ validation, internal read IDs, mate rescue, pool and template writing (streaming)
    kma.py           seeds from mapstat + PanRes, KMA index / recruit / select / place, frag parsing, matchAsm
    spades.py        SPAdes call, kept files
    graph.py         GFA parsing, Bandage anchors, connected components -> next targets (B-graph)
    flanks.py        SAM parsing of the placement, flank lengths, best ARG per contig, arg_hits table
  pyproject.toml     package, `argextender` console script
  environment.yml    pinned tools (section 8)
  README.md, CLAUDE.md
  tests/             synthetic fixture (tests/data), unit tests, end-to-end runs per strategy and stop rule
```

There is one `argextender` package (about 1,260 lines; tests about 310). The entry point is the `argextender`
console script after `pip install .`, or `python -m argextender`. It has no subcommands.

## 3. Command line

```
argextender --r1 R1.fq[.gz] --r2 R2.fq[.gz] [--singletons S.fq[.gz]]
            --mapstat SAMPLE.mapstat --panres panres_genes.fa
            --out PREFIX [--strategy {A-scaffold,B-graph}] [--threads 8]
            [--rounds 30] [--min-growth 2] [--max-flank 0] [--max-flank-share 50]
            [--assemble-every 3]          # B-graph only
            [--keep-work]
```

| Option | Default | Meaning |
|---|---|---|
| `--strategy` | `A-scaffold` | see §4 |
| `--rounds` | 30 | hard limit on recruitment rounds |
| `--min-growth` | 2 (%) | stop when the flank total grows by less than this per round; `0` disables (§6) |
| `--max-flank` | 0 (off) | stop when `--max-flank-share` % of the contigs have both flanks of their best ARG ≥ this many bp; `0` disables |
| `--max-flank-share` | 50 (%) | share of the contigs `--max-flank` needs: 50 = the median, 100 = all |
| `--assemble-every` | 3 | B-graph: assemble after every N-th round (an error with A-scaffold) |
| `--keep-work` | off | keep `PREFIX.work/` (round directories) after a successful run |

The benchmark's fixed-rounds mode is `--rounds 15 --min-growth 0`. Tool paths come from `PATH`, and there are no
hard-coded HPC paths. Bandage needs `QT_QPA_PLATFORM=offscreen`, which `graph.py` sets itself.

## 4. Strategies

Both strategies share recruitment, assembly and selection. They differ only in two settings:

| Strategy | Next-round targets | Assembly | Benchmark arm (identical behaviour) |
|---|---|---|---|
| `A-scaffold` (default) | the selected scaffolds | every round | `A-scaffold-sasm-k25` |
| `B-graph` (option) | Bandage anchors + their connected components | every N rounds (default 3) and after the last round | `B3-graph-bandage-sasm-k25` |

**One loop for both.** A is the B loop with N = 1. In that case the pool is reset after every assembly, so the
pool reads added as templates are always empty and the loop does exactly what the old A loop does. On the
synthetic fixture (6 rounds) every round's targets, recruited reads, selected contigs and next targets, and the
final `.fasta`, `.gfa` and `.frag.gz`, are identical to the old pipeline for all three strategies of the first
draft (A-graph = `B-graph --assemble-every 1`). The CAMI equivalence run (§10) is still to do.

## 5. The round loop (`argextender.py`)

```
seeds        = PanRes records of every gene in the unfiltered mapstat            (kma.py)
selection_db = kma index -i seeds -m 14                                          (once)
targets      = seeds; pool = {}; last_flank = None
for round k = 1 .. rounds:
    templates = targets + reads of the pool (both mates; B only, empty under A)  (reads.py)
    kma index -i templates -k 25
    kma recruit -sasm   -> recruited reads (frag column 7, internal IDs)         (kma.py)
    pool += recruited pairs (both mates: mate rescue) + recruited singletons
    if assemble after k (k % N == 0 or k == rounds):
        write pool FASTQs (original records)                                     (reads.py)
        SPAdes                                                                   (spades.py)
        selected = kma select scaffolds vs selection_db; matchAsm                (kma.py)
        flank    = kma -i selected -t_db selection_db ... -sam; flank total      (flanks.py)
        targets  = selected (A-scaffold) | graph targets (B-graph)               (graph.py)
        pool = {}
        check stop rules (§6)
    stop if targets are empty or k == rounds
outputs from the last assembled round
```

Carried over unchanged:

- **Graph targets fall back to scaffolds** when the graph is missing or unusable, or has no anchor. This happens
  in the current code too, and the fallback is recorded in `rounds.tsv`.
- **An empty recruitment means no assembly in that round.** If it happens on an assembly round, the targets are
  empty and the run stops.

## 6. Stopping

The flanks are measured after each assembly, on that round's selected contigs. The measurement does not change
the selection or the next targets; it only measures.

1. **Placement.** `kma -i SELECTED -o OUT -tmp -t_db SELECTION_DB -ID 50 -na -nc -a -proxi -0.7 -t T -sam`
   (the selection flags, plus `-sam`; SAM on stdout). This must be a **separate call** on the selected contigs.
   Adding `-sam` to the selection call itself changes the selection: it adds 3–110 short contigs per run
   (`runs/dev/kma_vs_mm_loci/`). In each mapped SAM record the CIGAR is in gene orientation, so a leading soft clip
   (`S`) is the upstream flank and a trailing one is the downstream flank, on either strand. Identity is `=` ÷
   (`=` + `X` + `I` + `D`), and the aligned gene bp is `=` + `X` + `D`. Records are kept if identity ≥ 0.90 and the
   aligned gene bp ≥ min(100, seed length). Unmapped records (flag 4) are ignored.
2. **Each contig's best ARG.** The record with the highest identity × seed coverage, then coverage, then seed name.
3. **Flank total** F = Σ over contigs of (upstream + downstream bp of the contig's best ARG). Flanks are in gene
   orientation.

**Rules.** The run stops after an assembly round if any of these holds. `stopped_by` records every reason that
fired, joined with `+`.

| Reason | Condition |
|---|---|
| `max_rounds` | k = `--rounds` |
| `no_growth` | `--min-growth` X > 0 and there is a previous assembly, with flank growth per round g < X%. Here g = (F_k ÷ F_prev)^(1/n) − 1, where n is the number of rounds since the previous assembly (n = 1 under A, N under B). The conversion makes X mean the same thing for both strategies and every N. |
| `max_flank` | `--max-flank` L > 0 and at least `--max-flank-share` P % of the contigs have min(upstream, downstream) of their best ARG ≥ L (P = 50: the median) |
| `empty_target` | no selected contig, or next targets empty |

- **When rules are checked.** They are only checked after assemblies. Under B the run can therefore only stop on
  assembly rounds, plus `empty_target` and `max_rounds`.
- **Last round.** If `--rounds` is not a multiple of N, the last round is assembled anyway, as in the current code.
- **No comparison on the first assembly.** It has no previous value, so `no_growth` cannot fire there.
- **Totals, not per ARG.** `no_growth` and `max_flank` decide for the whole run. One ARG reaching L does not stop
  the run, and when it stops, every contig stops. Per-contig removal is a later idea (§11).

**Why flanks and not the read pool.** The original pipeline (`targetAsm.pl`, `countMatches`) stopped as soon as
Σ `readCountAln` of the recruitment mapstat did not exceed the best earlier round (threshold 0, no round limit with
`iter = -1`). Under `-sasm` `readCountAln` is 0, and the read pool is a noisy stand-in: in CAMI sample_4
(A-scaffold) the pool shrank by 5.6 % in round 13 while the flank total grew by 3.8 %. Flank growth was never
negative in the 256 CAMI rounds checked (A-scaffold min 2.3 %/round, A-graph 2.9 %, B3 10.2 % per round), so no
patience rule (two low rounds in a row) is needed. `pool_reads` is still logged in `rounds.tsv`.

The defaults are placeholders. On the CAMI runs, flank growth per round never fell below 2.3% within 15 rounds
(`runs/dev/flank_growth_per_round/`). So with the defaults, `--rounds 30` is what actually ends a run until longer
runs show where growth flattens.

## 7. Outputs

| File | Content |
|---|---|
| `PREFIX.fasta` | selected scaffolds of the last assembled round |
| `PREFIX.gfa` | `assembly_graph_with_scaffolds.gfa` of the last assembly |
| `PREFIX.frag.gz`, `PREFIX.frag_raw.gz` | the final contigs mapped against the **complete PanRes** with the selection flags (index built once per run, at the end), as in the current version and in the original pipeline, whose selection database was the whole PanRes |
| `PREFIX.arg_hits.tsv` | KMA placement (§6) of the output round, i.e. on `PREFIX.fasta`: one row per kept SAM record, which in practice is about one row per ARG locus. Columns: contig, contig_length, seed, seed_length, identity, seed_coverage, seed_start, seed_end, contig_start, contig_end, strand, upstream_flank_bp, downstream_flank_bp, class, best_for_contig |
| `PREFIX.rounds.tsv` | one row per round: round, assembled, target_records, target_bp, reads_recruited, pool_reads, spades_mode, selected_contigs, selected_bp, arg_contigs, flank_bp, max_flank_reached_pct (with `--max-flank`), flank_growth_pct, next_target_source, fallback_reason, stopped_by, seconds |
| `PREFIX.summary.json` | command line, parameters, tool versions, inputs (paths and sizes; sha256 of the mapstat only, to avoid hashing several GB of FASTQ), rounds, assembly rounds, stopped_by, fallbacks, wall and CPU time, peak memory |

- **ARGprofiler compatibility.** The first four files are what ARGprofiler's Snakemake rule
  (`rules/analysis_paired_read.smk`) expects, so the new version can be dropped into that rule.
- **`arg_hits.tsv` classes.** Same classes as now: `complete` (coverage ≥ 0.90), `partial-truncated`,
  `partial-internal`. The `truncated_5p/3p` columns are dropped because the class already says it.
- **Work directory.** `PREFIX.work/` is removed after a successful run unless `--keep-work` is given.

## 8. Dependencies (`environment.yml`)

| Tool | Version | Used for |
|---|---|---|
| KMA | 1.6.18 | index, recruit, select, ARG placement / flanks, final PanRes annotation |
| SPAdes | 3.15.5 | assembly |
| Bandage | 0.9.0 | graph anchors (B-graph only) |
| BLAST+ | 2.17.0 | used by Bandage (B-graph only) |
| Python | 3.12 | |
| networkx | 3.4.2 | graph components |

There are no other Python dependencies: pydantic is dropped, and `argparse` plus a dataclass replace the current
config. These versions are the ones used in the benchmark, so they should not change without discussion.

`environment.yml` lists these but has not yet been solved as one environment (during development Bandage was in
a separate env).

**Apptainer.** The later container step builds one image from this file. Keeping the code free of fixed paths and
version checks against local environments is what makes that a single step.

## 9. Where the code comes from

| New file | Source in ARGprofiler2 | Changes |
|---|---|---|
| `reads.py` | `fastq.py` (`read_fastq`, `normalise_name`, `internal_id`, `parse_internal_id`); `readstore.py` `StreamStore` (`prepare`, `_validate`, `_scan`, `names`, `write_pool`, `write_templates`) | drop `MemoryStore`, `ReadSet`/`load_reads`, the protocol class and reopen |
| `kma.py` | `recruit/kma.py` (`Kma.index`, `index_targets`, `recruit`, `select`, `frag_query_names`, `match_asm`, `write_selected`); `targets.py` (`detected_references`, `read_mapstat`, `read_fasta_records`, `select_seeds`, `write_seeds`); `extract/scaffolds.py` (`LegacyScaffoldSelection.extract`) | flags fixed: recruit = legacy flags + `-sasm`, target index `-k 25`; drop `sum_read_count_aln`, seed statistics, the `contigs` source |
| `spades.py` | `assemble/spades.py` (`LegacySpades.command`, `assemble`, `Assembly`) | drop `--trusted-contigs` and the protocol class |
| `graph.py` | `graph/gfa.py` (`parse_gfa`, `Graph`, `Segment`, `Link`); `graph/bandage.py` (`BandageReduce`, `filter_args`, fixed 90% / 100 bp); `graph/graph_selection.py` (`select_components`, `write_targets`, `GraphTargets.build` reduced to strain graph + scaffold fallback) | drop `final-graph`, contig ends (T) and the provenance JSON with its diagnostics (bubbles, repeats, branching); keep anchors, components and the fallback reason |
| `flanks.py` | new: SAM parsing as in `runs/dev/kma_vs_mm_loci.py`, flank total as in `runs/dev/flank_growth_per_round.py`; columns as `arg_hits.py` | replaces `arg_hits.py`; uses `Kma` from `kma.py` (add an `align_sam`-style call, cf. current `Kma.align_sam`) |
| `argextender.py` | `cli.py` (arguments only); `orchestrator.py` `Workflow.loop_periodic` + `round` (one loop); `tools.py` (`require_tool`, `tool_version`, `sha256_file`); `runio.py` (`fasta_stats`, rounds table) | new stop rules (§6); drop checkpoints, resume, events, history, schedule tables, profiles, legacy stop rules, A-graph |

All of `legacy/`, `eval/`, `graph/archive/`, `schedule.py`, `stop.py`, `config.py`, `errors.py` (one exception class
is enough), `arg_hits.py`, `slurm/` and `tests/archive/` stay behind.

Actual size: about 1,260 lines, compared with about 7,100 before.

## 10. Verification (jobs need approval)

1. **Unit and end-to-end tests** — done: 21 tests pass (flank parsing on both strands, filters and best ARG,
   `share_reached`, the stop rules incl. B's per-round conversion, reads, seeds, graph fallback; end-to-end runs of
   both strategies at fixed rounds, a `no_growth` stop, a `max_flank` stop, a sample without detected ARGs).
   Fixture equivalence with the old pipeline: identical (§4).
2. **Equivalence.** 2 strategies × 8 CAMI samples with `--rounds 15 --min-growth 0`. Compare the contig
   sequences of `PREFIX.fasta` with `runs/cami/timing_bench/rep1/<arm>/<sample>/<sample>.fasta`; they should be
   identical as sequence sets. One array job, about 13–14 wall-h of 8-CPU tasks in total (timing benchmark: 4.7 h
   A-scaffold, ×1.94 B3).
3. **Runtime.** Compare wall and CPU time with the timing benchmark. They should be lower by the old `arg_hits` time
   (12–33%), plus the per-assembly KMA placement call (seconds per call).
4. **Long reference run.** A-scaffold, 30–40 rounds, `--min-growth 0`, on the CAMI samples (or 2–3 of them). It logs
   the flank total, the read pool and each contig's flanks per round, and shows where growth flattens, whether
   correct flank (CAMI evaluation, run from this repository) holds, and when contigs reach a given L. Then choose
   the defaults of `--rounds`, `--min-growth` and `--max-flank-share`. It is also the baseline for per-contig
   removal (§11).

## 11. Later, not part of this version

- **Per-contig removal at `--max-flank`.** Contigs whose best ARG has reached L on both sides are finished, taken
  out of the targets and kept for the output; the others continue. To solve first: new partial copies of finished
  loci (drop new contigs contained in a finished one, one KMA call), contigs with several ARGs (best ARG decides),
  the `.gfa` output (the last graph lacks the finished contigs), and B-graph (segments, not contigs; start with
  A-scaffold). It changes recruitment, so it needs its own CAMI benchmark against §10.4.
- **Per-ARG growth.** Growth per contig instead of the total (KMA's recruitment frag gives reads per target); goes
  with per-contig removal. Only if §10.4 shows that a few ARGs dominate the total.
- **Simplify the recruit flags.** `-mrc`/`-ID` do not apply under `-sasm`. Removing them should not change the
  output, but this has to be checked.
- **The Apptainer definition file.**

## 12. Decisions of 2026-11-20 (changes to the first draft)

| Topic | First draft (2026-11-19) | Now | Why |
|---|---|---|---|
| Strategies | A-scaffold, A-graph, B-graph; `--strategy` required | A-scaffold (default), B-graph (option) | user decision; A-graph = `B-graph --assemble-every 1` |
| No-progress rule | `--min-extension`, flank growth | `--min-growth`, flank growth (same formula) | a read-pool rule as in `targetAsm.pl` was implemented and dropped the same day: the pool is noisy (sample_4, §6) |
| B-graph growth | per-round conversion | kept | one threshold for both strategies and every N |
| Max flank | median over contigs ≥ L | share of contigs ≥ L (`--max-flank-share`, default 50 = median) | lets the rule be stricter without requiring every contig |
| Flank measurement | after every assembly | after every assembly | needed for `--min-growth`; `arg_hits.tsv` comes from the output round |
| Input checksums | all inputs | mapstat only | avoid hashing several GB of FASTQ per run |
