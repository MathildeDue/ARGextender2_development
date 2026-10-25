# M-sg plan: strain-graph targets

2026-10-25 · Status: **planning; graph parser, ARG-segment detection and neighbourhood extraction implemented and unit-tested; not wired into the workflow; no integration run yet** · Plan references: §7.2, D38, D39, D40, D42; investigation §11.3, §13

M-sg replaces the legacy scaffold selection, as the source of the next round's recruitment targets, by the ARG-associated segments of SPAdes' `strain_graph.gfa` and their directly linked neighbours. Everything else stays as in M3 (`compat`): KMA 1.6.18, SPAdes 3.15.5, schedule A, the same stop rule and rounds. It is measured on its own, before and separately from the A/B/C comparison (D40).

## 1. How SPAdes 3.15.5 represents ARGs in `strain_graph.gfa` (checked on the M3 runs)

- GFA 1.0 without a header line; `S` records (sequence, `DP:f` mean k-mer depth, `KC:i` k-mer count) and `L` records with orientations and an `87M` overlap: adjacent segments share one k-mer of the last k (87). No `P` records (the final `assembly_graph_with_scaffolds.gfa` adds scaffold paths).
- **F5** (one context) and **F2** (plasmid): the ARG lies inside one long segment. In F2's plateau round a 258 bp segment links to **both** ends of the 2,250 bp ARG segment (`3+ 5+`, `3+ 5-`), consistent with the flanking IS repeat.
- **F3** (same ARG, two contexts): one 879 bp ARG segment with **two links at each end**, one per context; its depth (23.6) is about the sum of the flanks' (5.7–8.4), the signature of a collapsed shared sequence. Strain graph and final graph are identical in every round.
- **F4** (near-identical alleles, 1 substitution): the strain graph splits the gene into **four segments**: shared parts of 376 and 499 bp and a 175 bp **bubble** (one branch per allele) between them; the flanks of both contexts attach to the shared parts, not to the allele branches. The final graph collapses the bubble into one 876 bp segment.
- So, on these error-free fixtures, the strain graph adds information only in F4 (the allele bubble), and even there it does not say which allele belongs to which context.

## 2. Identifying ARG segments (implemented: `src/argextender/graph/neighbourhood.py`)

- A segment is an ARG segment if a seed aligns to it at the **candidate-hit criterion** (≥ 90% identity) over **≥ 100 bp and more than the link overlap** (88 bp for k = 87). The second condition is needed because every neighbour carries one 87 bp overlap with the ARG segment, mostly gene sequence (tested on F3).
- Partial overlaps are kept: each ARG segment records the gene interval it holds, its strand and identity (F4: four partial segments covering 1–876). Orientation is recorded but does not matter for recruitment (KMA maps both strands).
- Aligner: the local gapless aligner of `arg_hits` (synthetic testing only). For real data the same indel-aware aligner as for `arg_hits.tsv` (minimap2 candidate, `05_minimap2_validation.md`). **Alternative to decide:** KMA with the legacy selection flags on the segments plus the length filter, which is already pinned and indel-aware.

## 3. Extracting the neighbourhood (implemented)

- The ARG segments plus every segment within one link (`depth = 1`; configurable, frozen once on fixtures, plan §7.2), optionally only neighbours ≥ a minimum length (V1: 150–200 bp would remove the 20–37 bp admissions of very short templates; 0 by default).
- Written as KMA templates **one record per segment, sequence unchanged** (`>seg_<id>_<arg|neighbour>`).

## 4. Not combining different contexts at branches (implemented)

- Segments are **never joined**: no sequence is built across a link, so two contexts meeting at the ARG (F3) or at an allele bubble (F4) cannot be fused into a chimera. Recruitment against the separate segments is what V1 E5 validated (tiles recruit like one contig over the same region).
- The extraction reports where a join would be ambiguous: branching ends (F3: 2/2), allele bubbles (F4: `15`/`17`), repeats linked to both ends (F2: `3`), segments carrying several seeds (F4 alleles).
- Joining non-branching chains (unitig compaction) would be safe but is not needed for recruitment; not planned.

**Consequence to decide (D39).** Final outputs stay the final SPAdes scaffolds (D39). Where the assembly branches at the ARG (F3, F4), the final scaffolds still break at the gene whatever targets were used, so **graph targets can change recruitment but cannot, by themselves, produce correct ARG flank in the final contigs at a branch**: in F3/F4 the correct-flank metric is expected to stay ~0. Two options, not exclusive:

- (a) keep D39 and measure M-sg by recruitment (reads from the true contexts per round, off-target reads), context present in the assembly, and correct flank where the graph does not branch;
- (b) add an **additional output** (D4 allows new files) of unambiguous graph paths, e.g. `arg_contexts.fasta` with each "neighbour + ARG" path on one side of a branch (never across it), scored with the same evaluation; it would give F3/F4 a correct one-sided flank without misjoins.

## 5. Missing graphs, disconnected ARGs, ambiguity (partly implemented)

| Case | Proposed handling |
|---|---|
| no `strain_graph.gfa` (SPAdes `--sc`, i.e. only singletons recruited; SPAdes failure) | fall back to the legacy scaffold selection for that round; record `target_source = scaffolds (no strain graph)` per round |
| graph present, no ARG segment | fall back to scaffold selection for that round, recorded; if that is empty too, the target is empty (stop: `empty_target`) |
| disconnected ARG segment (no links) | targets = the ARG segment(s) alone; reported (implemented) |
| ARG over several segments, bubbles | all ARG segments are targets; reported (implemented) |
| segment carrying several seeds (alleles) | kept once; reported (implemented) |
| malformed GFA | error, the run stops (implemented: unknown records, bad links, links to missing segments) |

## 6. Tests

- **Done (unit, `tests/test_msg_graph.py`, 17 tests):** parsing of the fixtures' real SPAdes graphs (`tests/fixtures/data/strain_graphs/`: F3, F4 strain and final, F2) and hand-made GFA; end orientation; F3 branches 2/2; flank segments' 87 bp overlap not counted as ARG; F4 four partial ARG segments, the bubble, flanks on the shared parts, collapse in the final graph, allele seeds; F2 repeat at both ends; targets unchanged and never joined; depth, minimum length, disconnected, no ARG, malformed and missing files.
- **Next (unit, with stand-in tools):** a `StrainGraphExtractor` in the `TargetExtractor` slot, with the fallbacks of §5 and per-round provenance, run through the workflow.
- **Integration (real tools, for review):** §7.

## 7. Comparing graph and scaffold targets (proposal, needs the extractor wired in and approval)

- **Arms**, everything else identical (KMA 1.6.18, SPAdes 3.15.5, schedule A, `legacy-corrected` stop, 25 rounds, 1 thread, 27-gene DB, same reads):
  1. **A-scaffold**: M3 `compat` (existing runs, job 180829/180838; no rerun);
  2. **A-strain-graph**: next targets from `strain_graph.gfa` (depth 1);
  3. **A-final-graph**: the same extractor on `assembly_graph_with_scaffolds.gfa` (cheap control, §7.2): separates the effect of using a graph neighbourhood at all from the effect of the strain graph.
- **Scenarios:** F2, F3, F4 (main), F1 and F5 (no branch: must not get worse), F6 (paralog: off-target risk).
- **Metrics:** per round, recruitment precision/recall within 1/5/10/20 kb of the targets (direct and rescued separately), off-target and paralog reads; context present in any scaffold; stopping round; final scores (correct flank per side, flank precision, incorrect joins, instance and context recall) of the final scaffolds, and, if (b) of §4 is chosen, of `arg_contexts.fasta`; cost (wall time, template bp).
- **Go/no-go (plan §7.2):** flank preservation and specificity together; no-go → report and decide on the MEGAHIT fallback with the user.
- **Resources:** 6 scenarios × 2 new arms = 12 tasks, 1 CPU, 4 GB, 30 min each (M3 runs took ≤ 3.5 min).

## Decisions needed

1. D39 consequence: (a) only, or (a) + (b) an additional `arg_contexts.fasta` of unambiguous one-sided graph paths.
2. ARG-segment aligner for real data: the `arg_hits` aligner decision (minimap2) or KMA on segments.
3. Approval to wire the extractor into the workflow (profile `v2`, `--targets-from strain-graph|final-graph|scaffolds`), then to run the §7 experiment.
