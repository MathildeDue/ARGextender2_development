# M-sg plan: strain-graph targets

> **Update 2026-11-04 (D56, `02_development_plan.md`):** graph targets are now only whole components holding a Bandage anchor, selected with NetworkX in `src/argextender/graph/graph_selection.py`. The one-link policy, `--graph-policy/--graph-depth/--graph-min-length` and the KMA anchor rules (`legacy-match`, `seed-consistent`, `--graph-anchor-rule`) described below are retired; their code is in `src/argextender/graph/archive/`.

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


## 11. Recruitment anchors vs candidate ARG hits (2026-10-26, after jobs 181007/181026)

**Problem.** In F6 every graph arm extended the chromosome of a 90% non-target homolog of `pan_27` for 25 rounds (42% of the pool off-target). ARG segments had been called with the spec's *candidate* rule applied to a local window (best window ≥ 90% over ≥ 100 bp). That window can pick a high-identity stretch from a divergent gene, so a homolog qualifies.

**Method (`kma_segments.anchor_call`, used by `GraphTargets`).** Each segment is aligned by KMA 1.6.18 against the seeds, as before (`DETECTION_FLAGS`, incl. `-mrs 0`). Each raw (untrimmed) alignment is then classified in two steps.
1. **Related window.** The best local window at 80% identity. This removes only the flank that KMA forces into the alignment past a gene end inside the segment (that flank is about 25–50% identical). A divergent homolog or an allele is kept whole, so a homolog cannot hide its divergence in a trimmed-off part.
2. **Seed consistency.** In that window, the substitution identity m/(m+x) must be **≥ 0.97**, over ≥ 100 query bp and more than the link overlap. Indels are not counted, so alleles with indels and partial segments at either end are kept.

Only *recruitment anchors* (both steps pass) start the component traversal. *Candidate ARG hits* that are not anchors (≥ 90% local window, e.g. the homolog) are recorded in `targets_provenance.json` (`candidate_only`) and in `targets.tsv` (`candidate_only_segments`), and recruit nothing. If a graph has no anchor, the round falls back to scaffolds with the reason `no recruitment anchor in the graph (n candidate-only segment(s))`. The candidate criterion of spec §3.1 for `arg_hits.tsv` and the evaluation is unchanged. Strand still comes from SEQ.

**Comparison** (`slurm/msg_anchor_criteria.py`, one KMA run in the interactive allocation, 0.2 s; fixture `tests/fixtures/data/anchor_criteria/`). There are 50 cases against the 27-gene database (the runs' seeds):
- the 25 synthetic detection cases (full, partial at 5′/3′, reverse, internal, short, indels of 3–30 bp, allele, decoy, divergent variants, overlap-only, random);
- a random-substitution homolog panel of `pan_27` at 85–99%;
- 15 real strain-graph segments: F6 ARG / homolog / paralog, F4 shared parts, allele branches and flanks, F3, F2.

Labels: `anchor` ≥ 98%; `reject` ≤ 95% plus the non-ARG cases; `undecided` 96–97%.

| Criterion | Anchors kept | Rejects rejected | Errors |
|---|---|---|---|
| local ≥ 0.90 (job 181007) | 27/27 | 13/21 | 5% and 8% random variants, homologs 88–95%, **F6 homolog** |
| local ≥ 0.95 | 27/27 | 17/21 | 5%/8% random variants, homologs 94–95% |
| local ≥ 0.97 | 27/27 | 19/21 | 5% random variant, homolog 95% |
| local ≥ 0.98 | 26/27 | 21/21 | 2% variant (97.95%) |
| local ≥ 0.99 | 25/27 | 21/21 | 2% variant, **F4 allele branch** (99.4%) |
| **seed-consistent ≥ 0.97** | **27/27** | **21/21** | none |
| seed-consistent ≥ 0.98 | 25/27 | 21/21 | 2% variant, homolog 98% (both 0.9795) |
| seed-consistent ≥ 0.99 | 24/27 | 21/21 | as 0.98 plus homolog 99% |

**Why this criterion.** Raising the local-window threshold does not separate the classes:
- At thresholds that keep the alleles (≤ 0.97), a 95%-identical gene still contains a ≥ 97% window.
- At thresholds that reject the homologs (≥ 0.98), true variants and the F4 allele branch begin to drop.

Seed consistency measures divergence over the whole related part, so the separation is wide. The highest reject is 0.9498 and the F6 homolog is 0.8995; the lowest anchor is 0.9795, and the F4 branches are 0.9943 and 1.0.

The threshold is 0.97 and not 0.98 because a 2% variant measures 0.9795. Cases at 96–97% are reported as undecided: one 97% panel case becomes an anchor. The threshold should be revisited on real data before CAMI; that check is not part of this step.

Remaining limitations:
- Evenly spaced substitutions every ≤ 12 bp (8.3%, 12.5%) give no KMA alignment at all. This is a seeding limitation; they are rejects anyway.
- A mosaic gene with a long identical stretch and a divergent rest would be judged on the whole related part.

**Tests:** `tests/test_msg_graph.py`. Every labelled case matches. The F6 homolog is a candidate but not an anchor. Partials, reverse strand, indels and both F4 branches are kept. Forced flank is trimmed while divergence is not. Workflow fallback reason. 222 passed, 5 skipped.

**Validation (submitted as jobs 181041/181042; all criteria met, see `reports/Msg_experiment_report.md`).** These are the strain-graph arms of `slurm/msg_targets.sbatch` on F2, F3, F4 and F6:
- whole component (default): tasks 1–3 and 5;
- one-link (control): tasks 7–9 and 11.

The scaffold-only controls are the M3 runs (180829 and 180838), which anchor detection does not affect, so they are not rerun. Job 181007 (before the fix) is compared as extra arms.

```bash
cd /hpc/projects/2026/unseenbio/ARGprofiler2 && mkdir -p runs/slurm
j=$(sbatch --parsable --array=1-3,5,7-9,11 slurm/msg_targets.sbatch)
sbatch --dependency=afterany:$j slurm/msg_analysis.sbatch $j \
    --scenarios F2_is_flanked_plasmid,F3_two_contexts,F4_near_identical_alleles,F6_homologs_and_paralogs \
    --arms strain-graph-component,strain-graph-one-link --previous-job 181007
```

Resources: 8 × (1 CPU, 4 GB, 30 min); in job 181007 these runs took 56 s to 3 min 19 s and peaked at 43–55 MB. Analysis: 1 CPU, 4 GB, 30 min; the F6 smoke test took 6 s. The analysis adds, for the last round's pool, reads by true replicon, reads more than 20 kb from every target ARG instance, homolog-gene reads, and rounds with candidate-only segments.

Acceptance criteria:
1. All 8 runs complete, with settings identical to the control (config, executables, input checksums).
2. **F6:** the homolog is recorded as candidate-only whenever its segment is in the graph. Last-round pool reads from the homolog's replicon (`chr2`) fall from 2,716 (181007) to the scaffold control's level (195), with at most 2× tolerance. Paralog reads are not above 181007.
3. **F3, F4:** targets, recruited reads and final contigs are identical to 181007. In F4 round 0, all 4 ARG segments are anchors, including both allele branches.
4. **F2:** the same anchors as 181007. The component arm should still extend through the IS region (correct flank ≥ 1,374 bp, far-flank reads present). The off-target replicon reads are reported as the measure of the remaining repeat problem; anchor detection is not expected to change them.
5. No incorrect join; flank precision 1.0 wherever scored; no unexplained fallback.

**Threshold scope.** Three separate criteria are in use:
- **Legacy scaffold selection** (unchanged; `compat` and the four final outputs): KMA `-ID 50 -na -nc -a -proxi -0.7` with default scoring. Any scaffold with a hit to a seed is selected.
- **Candidate ARG hit** (spec §3.1): ≥ 90% over ≥ 100 bp. It is used for `arg_hits.tsv`, for the evaluation, and to record candidate-only graph segments.
- **Graph recruitment anchor** (D49, provisional): substitution identity ≥ 0.97 to a seed over the related part. It decides only where the graph traversal starts.

KMA recruitment of reads is not affected by any of these.

**Divergent real variants.** A sample can carry an ARG variant that is 90–97% identical to its closest PanRes seed. Such a segment is a candidate but not an anchor. Two things limit the consequences:
- If the graph has no anchor at all, the round falls back to scaffold targets, and the legacy selection accepts the variant.
- The final outputs always come from the legacy selection.

The loss is graph extension around such a variant when another anchor exists elsewhere in the graph. One possible remedy, not implemented and to be decided before real data: promote the best candidate of a seed to an anchor when that seed has no anchor in the graph. That would separate "the sample's only copy is divergent" from "a homolog beside the true ARG" (F6).

## 12. Original-compatible graph anchors (`--graph-anchor-rule legacy-match`, 2026-10-28)

**Rule.** It is exactly targetAsm.pl's scaffold selection, applied to the strain-graph segments:
- `kma -i SEGMENTS -o OUT -tmp -t_db SELECTION_DB -ID 50 -na -nc -a -proxi -0.7`, where `SELECTION_DB` is the run's initial targets indexed once with `-m 14`, as in the Perl script;
- then `matchAsm`: every segment named in `.frag.gz` is an anchor (first `.frag` line per segment, in file order).

No identity or length threshold is added. Any filtering is KMA's own: significance, proximity scoring, and no hit for a gene cut off at a sequence end, since `-mrs 0` is not set. Traversal is unchanged: whole ARG-connected components, each segment a separate target.

The D49 rule (`seed-consistent`, ≥ 0.97) is kept unchanged as the alternative and remains the default until decided otherwise. The provenance records `anchor_rule` and, for legacy-match, the `.frag` template, score and coordinates of every anchor.

**`matchAsm` reproduced.** Perl `matchAsm` reads `gunzip -c FRAG | cut -f 1,7 | uniq` and keeps the first record per query name. The test (`tests/test_legacy_match_anchors.py`) extracts the sub read-only from both vendored scripts (original and human_microbiome) and runs it with perl on crafted `.frag.gz` files. The Python selection is identical on every case: several templates per query (`-a`), non-adjacent repeats, the same name with a different sequence column, many records, and an empty file. A workflow test checks that the exact Perl flags are used (no `-sam`, no `-mrs`).

**Comparison with real KMA 1.6.18** (`slurm/msg_anchor_legacy.py`; small KMA runs in the interactive allocation; `runs/msg/anchor_legacy/`).

| Fixture graph | legacy-match anchors | D49 anchors |
|---|---|---|
| F2 round 3 | ARG segment (IS segment rejected) | same |
| F3 round 0 | ARG segment **and the 4 flank segments** (they share only the 84–87 bp overlap with the gene end) | ARG segment |
| F4 round 0 | 4 ARG segments incl. both 175 bp allele branches **and the 4 flank segments** (87 bp overlap) | the 4 ARG segments |
| F6 round 25 | ARG segment; **90% homolog rejected**; paralog rejected | same |

**Every round of the existing runs** (anchors recomputed on each round's strain graph with that run's selection database; historical runs only read):
- **F2 and F6:** legacy-match anchors equal the D49 run's (181041) in all rounds of both arms. F6 differs from the local-90% run (181007), whose round-0 anchors included the homolog.
- **F3 and F4:** the anchor sets differ in every round, because of the overlap-only flanks. But the **target segments are identical** in all rounds, for both the component and one-link policies; the flanks are in the ARG component anyway. Rerunning the recruitment pass with the legacy-match targets on the fixture reads gave **identical recruited reads in all 100 checked rounds** (F3 and F4 × 2 policies × 25).
- **Off-target recruitment.** On F2, F3, F4 and F6 a legacy-match run therefore reproduces job 181041 exactly. That includes the removal of the F6 homolog recruitment (chromosome reads 2,716 → 185, `reports/Msg_experiment_report.md`).

**Where the rules differ** (the 50 labelled cases of §11, same KMA, same seeds):

| | legacy-match | D49 (≥ 0.97) |
|---|---|---|
| genuine anchors kept | 24/27: **misses partial-at-end segments** (400 bp 5′, 300 bp 3′, 300 bp 3′ reverse) | 27/27 |
| non-targets rejected | 9/21: **selects homologs at 92–95%**, 5% and 8% divergent variants, segments with only the 87 bp overlap, a 95 bp segment | 21/21 |
| homolog panel | selected from 92%; 88% and 90% rejected | selected from 97% |

**Interpretation.**
- The F6 fixture homolog (90%) lies just below KMA's own selection boundary, which is why both rules agree on F6. A 92–95% non-target homolog (or a paralogous gene) would be selected by legacy-match, and its context extended, as happened in 181007.
- Overlap-only and short segments are harmless under the component policy (they belong to the ARG component).
- Missed partial-at-end segments matter only when such a segment is the only ARG-bearing segment of a component, e.g. a second context branching inside the gene. That component is then not targeted, or the round falls back to scaffolds. The original scaffold selection has the same limitation.

## 13. `-mrs 0` with the original selection: comparison (2026-10-28; no default changed)

**Why `-mrs 0` was introduced.** KMA's `-mrs` (minimum relative alignment score) defaults to 0.5. KMA does not clip inside the reference, so a segment holding *part of a gene followed by unrelated flank* is aligned through to the reference end. The flank enters as mismatches and gaps, the relative score drops below 0.5, and KMA reports nothing for that segment.

`-mrs 0` was added (M-sg §8, `DETECTION_FLAGS`) only so that such partial-at-end segments are reported in the SAM. The D49 rule then trims the alignment to its related part and applies the identity criterion. **On its own, `-mrs 0` removes KMA's only alignment-quality filter.**

**Comparison** (`slurm/msg_anchor_mrs.py`, KMA 1.6.18, same seeds; `runs/msg/anchor_mrs/`): `legacy` = original flags + matchAsm; `legacy-mrs0` = the same + `-mrs 0`; `d49` = ≥ 0.97 rule.

| | legacy | legacy + `-mrs 0` | D49 |
|---|---|---|---|
| 50 labelled cases: anchors kept | 24/27 (misses the 3 partial-at-end cases) | **27/27** | 27/27 |
| … non-targets rejected | 9/21 (homologs ≥ 92%, 5–8% variants, overlap-only, 95 bp) | **5/21**: also accepts homologs at **85, 88, 90%** and the **F6 homolog segment** | 21/21 |
| F3, F4 fixture graphs | ARG segments + overlap-only flanks | identical to legacy | ARG segments |
| F3, F4 (and F1, F2, F5): target segments, every round of 181007/181041, component and one-link | = D49 | = legacy = D49 | — |
| F6: target segments, every round | = D49 | **= run 181007 in 26/26 rounds** (homolog component added); recruitment reproduced read for read in 50/50 rounds checked → **42% of the final pool from the homolog's chromosome** (`reports/Msg_experiment_report.md`) | — |

**Partial ARG segments in F3/F4.** None is missed by the original settings. The F4 partial segments (499, 376 and 2 × 175 bp branches) are pure gene pieces, which KMA reports with default `-mrs`. The partial-at-end case (gene piece plus unrelated flank) does not occur in the fixtures' strain graphs, so `-mrs 0` gains nothing on F1–F6.

**CAMI sample_4 truth** (`runs/cami/truth/sample_4/annotation`; whole-gene identity of each locus to its closest detected seed):

| | < 0.85 | 0.85–0.92 | 0.92–0.97 | ≥ 0.97 |
|---|---|---|---|---|
| target loci (seed clusters) | – | 2 | **33** | 380 |
| non-target loci | – | 2 | **0** | 65 |

- D49 would not anchor the 33 genuine targets at 92–97% (6 of them in ≥ 5× genomes).
- The original settings would anchor them, and no non-target locus lies in that band in this sample.
- `-mrs 0` would add 2 targets and 2 non-targets at 85–92%.
- All three rules would anchor the 65 non-target loci at ≥ 97% (near-identical genes in a neighbouring PanRes cluster); this is a property of the seeds, not of the rule.

These are gene-level identities; graph segments may hold partial genes.

## 14. Decision (D50, 2026-10-28)

`legacy-match` (original KMA selection flags + `matchAsm`, default `-mrs`) is the **primary** graph-anchor rule for A-graph and B(3), and the configuration default (`--graph-anchor-rule legacy-match`). `seed-consistent` (D49, ≥ 0.97) is kept unchanged as the comparison rule. `-mrs 0` is not used for anchor selection.

- **What the A/B/C comparison asks:** recruitment from the original ARG-matching scaffolds (A-scaffold, C) against recruitment from ARG-connected strain-graph components (A-graph, B), with ARG identification as close to the Perl implementation as possible.
- **Reason, beyond fidelity:** on CAMI sample_4, 33 genuine target loci are 92–97% identical to their detected seed (§13). legacy-match keeps them; the 0.97 rule would not.
- **Scripts:**
  - `slurm/abc_pilot.sbatch` and `slurm/cami_pilot.sbatch` pass `--graph-anchor-rule legacy-match` explicitly.
  - `cami_pilot.sbatch` tasks 4–5 are D49 comparison arms (A-graph-d49, B3-graph-d49), outside the default array.
  - `slurm/msg_targets.sbatch` (the M-sg experiments) names `seed-consistent`, which is what job 181041 ran with.
  - `slurm/abc_compare.py` reports the rule per graph arm and flags any arm that differs from `--anchor-rule` (default legacy-match).
- **Historical runs unchanged:**
  - The A/B/C smoke test (181171) ran A-graph and B(3) before D50, with the D49 rule. On F1/F2 both rules give identical anchors and targets in every round (§12–13), so it is not repeated. Re-analysis needs `--anchor-rule seed-consistent`.
  - Job 181007 predates D49 (local ≥ 90% window rule, no longer in the code).
