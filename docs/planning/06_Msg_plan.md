# M-sg plan: strain-graph targets

2026-10-25, updated 2026-10-26 · Status: **whole-component policy (D48, default) and one-link control implemented and unit-tested (profile `msg`); integration experiment prepared, not submitted** (decisions of 2026-10-25: four legacy outputs unchanged, no joined contexts; separate unchanged segments; pinned KMA for ARG segments; scaffold mode as unchanged control) · Plan references: §7.2, D38, D39, D40, D42; investigation §11.3, §13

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

## 8. Implementation and validation (2026-10-25)

**Decisions applied.** The four legacy outputs are unchanged and still come from the legacy scaffold selection of the last round (D39); no graph segments are joined into new contexts. Graph targets are separate, unchanged segments with their IDs, orientations, links and provenance; no branch is traversed or merged. ARG segments are found with the pinned **KMA 1.6.18** (no new dependency).

**KMA-based ARG-segment detection** (`src/argextender/graph/kma_segments.py`). Segments are aligned to the seeds with the legacy selection flags plus `-mrs 0 -sam`; KMA's extended CIGAR gives exact, indel-aware identity. Two KMA behaviours found and handled:

- KMA does not clip inside the reference: a segment with part of a gene and then flank is aligned through to the reference end (and without `-mrs 0` not reported at all). Each alignment is reduced to its best local window (+1 per match, −9 per mismatch/indel column, so a window scores ≥ 0 exactly when its identity is ≥ 90%, the candidate criterion);
- the SAM flag stays 0 when KMA reverse-complements a segment (`SEQ` is in the reference's orientation); the strand is taken from `SEQ`, not the flag.

ARG segment = local window ≥ 90% identity over ≥ 100 bp and more than the link overlap (88 bp).

**Validation against synthetic truth** (`slurm/msg_kma_detection.py`, 25 cases, KMA 1.6.18, < 1 s, run in the interactive allocation; results `runs/msg/kma_detection/`): **detection correct in 24 / 24 cases**: full genes on both strands, partial 5′ and 3′ ends continuing into flank (also reversed), internal and short pieces (300, 175, 120 bp), the 95 bp piece and the 87 bp k-mer overlap correctly rejected, 2/5/8% substitutions (random spacing), 3/10/30 bp insertions and deletions (identity exact to 0.0001), indels near both ends, the `pan_81` allele, a decoy gene and random sequence correctly rejected. **Known limitation (1 case, reported):** 8.3% substitutions spaced evenly every 12 bp leave no exact KMA k-mer (16 bp) and are not detected; the same divergence with random spacing is. **Interval accuracy** (reported, not a criterion): in 2 cases the window differs from the true interval: +3 bp where random flank bases match the gene by chance, and 84% of the gene where a local mismatch cluster near the end falls below 90%. The gapless aligner, for comparison, stops at the first indel (covers 0–438 of 876 in every indel case).

**Workflow** (`src/argextender/graph/targets.py`, orchestrator, CLI): `--profile msg --target-source strain-graph|final-graph [--graph-depth 1] [--graph-min-length 0]`; `--profile compat` keeps `--target-source scaffolds` and is unchanged (209 tests pass; its next targets are byte-identical to the selected scaffolds). Per round: `next_targets.fasta`, `targets_provenance.json` (source, graph checksum, segments with roles, lengths, depths, the links among them and leaving them with orientations, KMA alignments with strand, branch/bubble/repeat/disconnected/multi-seed flags), and `<prefix>.targets.tsv`; the manifest records the target source and every fallback. Fallback to scaffold targets with the reason: no assembly in the round, graph file missing (e.g. `--sc` mode), unusable graph, no ARG segment. Resume works in graph mode (tested).

## 9. Integration experiment (prepared, for review)

```bash
cd /hpc/projects/2026/unseenbio/ARGprofiler2 && mkdir -p runs/slurm
j=$(sbatch --parsable slurm/msg_targets.sbatch)          # 12 tasks: F1–F6 x {strain-graph, final-graph}
sbatch --dependency=afterany:$j slurm/msg_analysis.sbatch $j
```

- Settings identical to the M3 scaffold-only control runs (reused, not rerun: F1 job 180826, F2–F5 180829, F6 180838): KMA 1.6.18 and SPAdes 3.15.5 from `argextender-dev`, schedule A, `legacy-corrected`, max rounds 25, threads 1, 27-gene DB, the same reads; only `--profile msg --target-source` differ. The analysis checks this per run (config, executables, input checksums) and flags any difference.
- Resources: 12 × (1 CPU, 4 GB, 30 min) on the 56-CPU nodes; analysis 1 CPU, 4 GB, 30 min (the control-only smoke test took 8 s).
- Reported: per round, recruited-read identities (Jaccard with the control), precision/recall of direct and rescued reads within 1/5/10/20 kb of the true ARGs, paralog and homolog reads, template size, target source and fallbacks; final correct ARG flank, flank precision, incorrect joins, ARG and context recovery, context in any scaffold; wall time, KMA/SPAdes calls, rounds and stopping.

## 10. Whole ARG-connected components as the default (D48, 2026-10-26)

**Policy.** `--graph-policy component` (default under `--profile msg`): starting from the ARG segments (found with KMA, §8), a breadth-first traversal over all links, in both directions and every orientation, collects the whole connected component; every component with an ARG segment is kept, all branches included. Each segment is written unchanged as its own target (`>seg_<id>_<arg|component>`), ordered ARG segments first, then by link distance, then by name (deterministic); nothing is joined and no connection between flanks is inferred. `--graph-policy one-link` (control) keeps the previous rule; `--profile compat` keeps the scaffold-only targets. Historical results are untouched.

**Recorded per round** (`targets_provenance.json`, `<prefix>.targets.tsv`, `msg_compare.py` per-round table): policy; target records and bp; growth ratio against the previous round's targets; ARG components included (segments, bp, links); components, segments and bp excluded (components without an ARG segment; for one-link also the parts of the ARG component beyond the radius); each segment's link distance from the nearest ARG segment and the maximum (how far extension has reached in graph terms); branching segments and the maximum number of links at one end; repeat suspects; fallbacks with reasons. Off-target recruitment (paralog/homolog reads, precision by distance), stopping and resources come from the run and the analysis (§9).

**Tests** (`tests/test_msg_graph.py`, `tests/test_msg_workflow.py`): a synthetic graph with an ARG segment, two alternative first-link branches (a bubble) rejoining at a second segment and the outermost genuine flank three to four links away, plus a disconnected pair: the component policy selects the whole component (both branches and the outermost flank), one-link stops after one link; the disconnected pair is excluded and counted; branching recorded, nothing removed; targets are the unchanged segments; deterministic order; a high-depth segment is flagged, not removed. On the real F6 round-25 graph the two off-target components (paralog, homolog) are excluded and counted (2 segments, 4,446 bp); on the small F2/F3/F4 graphs both policies agree (as the inventory found). Through the workflow the two policies give different next targets (7 vs 3 segments, link distance 4 vs 1) with the four outputs unchanged.

**Schedules.** A: the policy after every assembly. B: after each periodic assembly, giving the cycle-start targets; rounds without assembly use those targets plus the whole active pool (D29), pool reset after the next assembly (D30), history kept (D31). C: no intermediate graph; read-based recruitment from the seeds to the final assembly. (B and C are M4; not implemented.)

**Proposed safeguards against runaway expansion through repeats (for approval; none implemented as a filter).** A repeat (e.g. an IS element, rRNA operon) can connect the ARG component to large unrelated parts of a real graph, so the component, and with it recruitment, could grow round after round.

1. *Monitoring (implemented, report-only):* target bp and growth ratio per round, excluded components, branching segments, maximum end degree, maximum link distance, repeat suspects (non-ARG segments with depth ≥ 2× the selected segments' median depth). Nothing is removed.
2. *Run-level safety limit (D35, values from P10 in M4):* if the target set exceeds a size cap (e.g. a multiple of the round-0 target size, or an absolute bp limit) or grows by more than a factor G in k consecutive rounds, recruitment stops with `stopped_by = safety:target_growth`, the last valid outputs are kept, and the run is flagged in the results, never silently trimmed.
3. *Repeat annotation (report-only):* segments that are repeat suspects by depth, by high end degree (≥ 3), or by matching repeat databases later; listed per round so their effect on off-target recruitment can be measured.
4. *Optional filters only as explicit experiment arms:* e.g. `--exclude-repeat-suspects` or a bounded radius (`one-link` / depth d), compared against the default; never the default without a decision.
5. *Evaluation:* paralog/homolog and off-replicon recruitment per round (F2 IS, F6 paralog/homolog) as the measure of whether whole components amplify off-target recruitment.

Decision needed: which of 2–4 to adopt, and the cap values (after the integration experiment).

