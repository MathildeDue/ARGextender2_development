# CAMI evaluation: contig scorer, recruited-read evaluation, validation and the pilot job plan

2026-10-28 · Status: **implemented and tested on synthetic genomes; real-data validation, resource probe, pilot and evaluation prepared, not submitted.** Truth: `runs/cami/truth/sample_4` (`reports/CAMI_truth_sample4.md`). Graph anchors: D50 (`legacy-match`).

The question is whether each strategy **correctly reconstructs the genomic regions around ARGs**, not whether it produces longer contigs or recruits more reads. Every length is therefore split into correct, incorrect (after a join) and unscored. Recruitment is split into on-target, off-target and ambiguous.

## 1. Contig scorer (`argextender/eval/refscore.py`)

**Placement.** Contigs are placed on the sample's 291 source genomes with minimap2 2.28: `-c --eqx -x asm5 -N 100 -p 0.5 --secondary=yes`. The base-level `=`/`X`/`I`/`D` operations are kept, and equally good placements in identical copies are kept too. A contig carries a target locus when an alignment covers ≥ 100 bp of it.

**Correct flank** (spec §3.3, same windows as the fixtures). Each side is read outwards from the gene end and turned into one agreement flag per contig base:
- `=` agrees;
- a substitution or an inserted contig base differs;
- a deleted reference stretch makes the next contig base differ.

Windows of 100 contig bases pass with ≤ 1 difference. The first difference in the first failing window is the breakpoint: correct = bases before it, and incorrect = all scored bases after it.

**Incorrect join.** If the alignment ends but the contig continues (a split alignment or a chimera), the remaining contig bases differ, so the side has a join.

**Unscored bases.** These are neither correct nor incorrect, and are excluded from flank precision:
- bases from the first `N` (scaffold gap);
- bases beyond the end of the genome sequence (the CAMI genomes are drafts).

**Assignment** (spec §3.2):
- per contig and gene family (PanRes cluster), the occurrence giving the largest correct flank is credited;
- ties are broken by alignment identity, then locus order;
- exact ties are reported as ambiguous assignments;
- each locus is credited once, with its best contig.

**Identical copies and shared contexts** are not resolved to one genome. A flank is correct if it is colinear with the occurrence it follows. The part of the correct flank inside the locus's uniquely attributable distance (`unique_*_bp` from the truth) is reported separately (`unique_correct_bp`).

**Reported per assembly** (A: every round; B(3): rounds 3, 6, 9, 12, 15; C: round 15) and for the final output:

| Measure | Definition |
|---|---|
| primary metric | Σ correct flank (≤ 5 kb per side) over recoverable assigned target loci |
| bound | Σ min(GSA flank, 5 kb) per side: what the reads cover |
| flank precision | Σ correct / Σ (correct + incorrect) over all assessed contig–family pairs |
| incorrect joins | sides with incorrect bases |
| unique correct | correct flank inside the uniquely attributable distance |
| instances recovered | gene covered ≥ 90% at ≥ 99% identity to its locus |
| targets with context | ≥ 500 correct bp on one side |
| ambiguous targets | reported separately (not in the primary metric) |
| contigs without a target | selected contigs that carry no target locus (count, bp) |
| **variant bands** | the above for targets whose closest detected seed is ≥ 97%, 92–97%, < 92% identical. This shows whether genuine variants that differ from their PanRes reference are reconstructed |

## 2. Recruited-read evaluation (`argextender/eval/refreads.py`)

**Genome of origin** comes from CAMI's `reads_mapping.tsv.gz`. **Position** comes from minimap2 (`-x sr --secondary=no`) of **only the recruited reads**: the union over all arms, extracted once from the input FASTQs.

**Categories** (first that applies):
- human;
- unplaced;
- ambiguous (MAPQ 0);
- **within 5 kb of a recoverable target**;
- 5–20 kb from one;
- elsewhere in a target-carrying genome;
- **within 5 kb of a non-target ARG locus** (homolog, other cluster, unassigned);
- other.

**Per recruitment round, for the active pool and for all reads recruited so far:**
- counts per category;
- precision at 5 kb and 20 kb;
- agreement of placement with the CAMI genome;
- the frontier (reach of chained reads into each target's flanks, gap ≤ 500 bp), mean and capped at 5 kb;
- targets reached ≥ 1 kb on both sides;
- recall **relative to the union** of on-target reads recruited by any arm (column `cumulative_recall_5kb_relative_to_union_of_arms`).

**Absolute recall** (recruited on-target reads / all reads in the sample within 5 kb of a target) is **not computed**: it needs every one of the 33 M reads placed, which was not wanted. The relative recall says which arm reaches more of what any arm found, not how much of the relevant reads any arm found. The summary table states this in a column `absolute_recall`.

## 3. Tests (synthetic genomes, real minimap2)

**`tests/test_refscore.py`.** Exact expected lengths for:
- exact flanks in both orientations;
- a chimera (1,000 bp correct + 800 bp incorrect, join);
- substitutions (two in one window: breakpoint at the first; one per window: all correct);
- a 3 bp deletion (one difference, passes);
- two deletions in one window (breakpoint);
- an N gap (unscored);
- a sequence end (unscored);
- a contig following an identical gene copy in another genome (credited to that copy);
- a contig without an ARG;
- per-locus crediting, unique-distance accounting, variant bands.

**`tests/test_refreads.py`.** Every category, precision, the frontier in both gene orientations, primary placements from PAF.

**`tests/test_abc_compare.py`.** The whole `cami_evaluate.py` on a CAMI-shaped truth built from F1, with four arms run by the stand-in tools:
- assemblies scored exactly at the scheduled rounds (A 1–4, B(3) 3–4, C 4);
- categories summing to the pool;
- placement agreeing with the true origins;
- relative recall ≤ 1;
- the anchor rule reported.

`cami_validate.py` itself also runs on that truth: every case type is correct, and placement agreement is 1.0.

## 4. Job plan (none submitted; each needs approval)

| # | Job | Command | Resources | Acceptance |
|---|---|---|---|---|
| 1 | **Scorer and placement validation on the real truth** | `sbatch slurm/cami_validate.sbatch 4` | 8 CPU, 32 GB, 2 h | (a) every GSA window of a recoverable target scored with its full flank correct, 0 incorrect, 0 unscored; (b) exact / chimera / substitution / N-gap contigs cut from the real genomes around every recoverable target reproduce their expected lengths; any difference is listed and explained before the pilot; (c) ≥ 95% of placed non-human reads (MAPQ > 0) agree with CAMI's genome of origin |
| 2 | **Resource probe** (A-scaffold, 2 rounds) | `sbatch --array=1 --time=06:00:00 slurm/cami_pilot.sbatch 2 sample_4` | 16 CPU, 96 GB, 6 h | completes; peak memory (read loading, est. 20–30 GB), time per KMA pass and per SPAdes assembly, pool size and storage per round recorded; the pilot's requests are set from them |
| 3 | **Pilot**: A-graph, A-scaffold, B(3)-graph, C; 15 rounds; `legacy-match` anchors | `j=$(sbatch --parsable --array=0-3 slurm/cami_pilot.sbatch 15 sample_4)` | 4 × (16 CPU, 96 GB, 24 h), revised after 2 | 15 rounds per arm, identical settings and seeds, assemblies at the scheduled rounds |
| 4 | **Pilot evaluation** | `sbatch --dependency=afterany:$j slurm/cami_evaluate.sbatch $j 4` | 8 CPU, 48 GB, 6 h | every arm evaluated; tables of §1–2 per round, per assembly and final |

The D49 comparison arms (`cami_pilot.sbatch` tasks 4–5) are not part of the initial pilot.

**Storage:**
- the validation and evaluation write ≤ 10 GB (minimap2 index ≈ 1 GB, the recruited reads' PAF, tables);
- the pilot runs as estimated in `09_CAMI_pilot_plan.md` §5.

**Inputs:** all read only (upstream reads and `mapstat.filtered`, PanRes v2.1.0, the truth directory).

## 5. First real-data validation (job 182012) and corrections (2026-10-28)

**Read placement passed.** 99.97% of placed, non-human reads with MAPQ > 0 agree with CAMI's genome of origin: 153,805 agree, 40 disagree. Another 43,457 reads (21.7%) have MAPQ 0, equally good in several genomes (shared strains, mobile elements). They are labelled ambiguous, never attributed. 2,698 reads are human.

**Contig cases: 105–135 of 180–187 per type matched.** Every mismatch traced to one of two causes.

1. **Two genes of one family on one contig** (82 GSA windows and ~44 cases per perturbed type; e.g. L9, L11, L13 within a few kb). The scorer credited one locus per contig and family (the fixture rule, spec §3.2 "limitation"). **Changed:** candidates are now grouped by the contig region holding the gene. Alternative placements of one region (identical copies, strains) compete for the credit; different regions are each assessed. Test: tandem copies on one contig are both credited with exact flanks.
2. **Expectations that ignored real genome features** (~15 cases):
   - the foreign tail of a chimera whose first bases happen to continue the genome (+1 to +3 bp, which really agree);
   - a flank running to the end of a draft sequence (the foreign tail is then unscored by definition);
   - Ns inside a genome flank (scoring stops by definition).

   **Changed:** expected values are now derived per base from the construction with the scorer's own windows.

The scorer's definitions were not changed by (2).

**Second run (job 182018).** Every GSA window (187/187) and every exact, substitution and N-gap case (180/180 each) matched, and 178/180 chimeras. In the 2 others an identical copy on another genome scored the same correct flank, but its sequence continues where the designated locus's draft sequence ends. The foreign tail was then a join on the copy instead of unscored, and the copy won on locus order. **Changed:** equal correct flank is now broken by fewer incorrect bases first, then identity, then locus order. This gives the benefit of the doubt where the truth is unknown; test `test_tie_prefers_the_placement_without_a_join`.

**Third run (job 182022).** Chimeras 180/180, but 12 substitution cases were then credited to an identical copy whose draft sequence ends soon after the breakpoint. That copy left the post-breakpoint bases unscored instead of incorrect, so "fewer incorrect" rewarded shorter references. **Changed:** equal correct flank is broken by the **longer alignment on the contig** (evidence of origin) first, then fewer incorrect bases, identity and locus order. Both situations are covered by tests (`test_tie_prefers_the_placement_covering_more_of_the_contig`, `test_tie_prefers_the_placement_without_a_join`).

## 6. Additions before the pilot (2026-10-28)

`cami_evaluate.py` additionally reports, per strategy:
- **status:** `INCOMPLETE: k of 15 rounds, stopped by …` when a run ends early. Such a run is also a problem, and the evaluation exits non-zero.
- **resources:** wall time, peak memory (workflow and the whole job, from `/usr/bin/time`), KMA and SPAdes calls, and disk use (run directory and round files).
- **read-pool growth:** the pool in round 1, its maximum and the last round (all rounds in `rounds.tsv`).
- **the primary metric split by context:** `unique_context_*` and `shared_context_*`. Shared means the target has an identical gene copy elsewhere or a ≥ 200 bp segment within 5 kb that occurs elsewhere at ≥ 99% identity.

Ambiguous reads (MAPQ 0) are a separate category in every round. Identical-copy credits are listed with their tied loci (`final_contigs.tsv`). Tests cover the incomplete flag, the resource columns and the context split.
