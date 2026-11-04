# ARGextender 2.0: project status

Updated 2026-11-04. Short overview; details in `planning/02_development_plan.md` (decisions, roadmap), `reports/` (milestone reports; latest results in `reports/M2_progress.md`) and `hpc/README.md` (how jobs run). Synthetic data only so far; CAMI is handled separately and not used by these jobs.

## Goal in one paragraph

ARGextender recovers the genomic context (flanks) of antimicrobial-resistance genes in metagenomes by alternating KMA read recruitment and SPAdes assembly. ARGextender 2.0 will compare three schedules: assemble after every round (A), every N rounds (B) or only at the end (C), judged first by correct flank recovery and then by cost. The original Perl script (`legacy/human_microbiome/targetAsm.pl`, unchanged) is the baseline.

## Milestones

| Milestone | Status |
|---|---|
| M1 Foundation + legacy harness | **Complete** (2026-10-23, job 179679: 96 tests, all acceptance criteria) |
| V1 KMA with read and short-segment templates | **Complete** (qualified GO / GO) |
| M2 Fixtures, evaluation, baseline characterisation | **Partly complete, rest deferred**: fixtures, truth, evaluation spec v3, scoring, pilot and the **stopping-corrected comparator validation** (12/12) done; full arrays deferred |
| M3 Python core (`compat`) | **Complete** (2026-10-25, `reports/M3_report.md`): identical to the corrected comparator on all 14 synthetic scenarios; real-tool resume verified; complete-PanRes annotation changes only `.frag` files |
| M-sg Strain-graph targets | **In progress** (`planning/06_Msg_plan.md`): graph-target mode (profile `msg`); since D56 (2026-11-04) the targets are every strain-graph component holding a Bandage anchor, selected with NetworkX (`src/argextender/graph/graph_selection.py`); the one-link policy and the KMA anchor rules are retired (`src/argextender/graph/archive/`) |
| M4, M5, M6 | Not started |

## Controls used in M2 (synthetic fixtures)

| Label | Script | KMA | Database the script is given | Purpose |
|---|---|---|---|---|
| c1 | vendored | 1.4.9 | 27-gene fixture database (**not** full PanRes) | the historical baseline |
| c2 | vendored | 1.4.9 | `pan_27` only (oracle seed approximation) | detected-reference input; changes recruitment, selection **and** annotation |
| c5 | vendored | 1.6.18 | 27-gene fixture database | effect of the KMA version alone |
| s1 / s2 / s5 | **stopping-corrected comparator** | as c1 / c2 / c5 | as c1 / c2 / c5 | the same runs without the stopping bug |

SPAdes 3.15.5, iter = 25, threads = 1 everywhere. Scoring uses the same independent annotation against the 27-gene database for every control. A full-PanRes control comes later.

## Results so far

1. **The original script loops forever after a plateau.** With the pipeline's `iter = 25`, the first iteration without more recruitment turns the loop counter negative, so the run stops neither on saturation nor at 25 iterations (`planning/01_initial_investigation.md` §15). In the pilot, 7 of 12 runs repeated one identical iteration ~1,000 times until their 1-hour limit and wrote no outputs. The upstream ARGprofiler script has the same loop.
2. **The one-line correction is validated (jobs 180690, 180691; 12/12 pass).** Where the original terminated (5 runs) the corrected script is identical in every iteration and in its final outputs; where it looped (7 runs) the corrected script stops at the plateau, identical to the original until then. Runs take 13–155 s and < 50 MB.
3. **Flank loss when an ARG has two contexts or a near-identical allele (B4) is confirmed and explained.** The ARG's segment in the SPAdes graph has two links at each end, so the scaffolds break at the gene. Correct ARG flank is 0–3 bp in F3 and F4 in every configuration, even when (with KMA 1.6.18) the assembly holds all 20 kb of both contexts on separate scaffolds. This is the main argument for graph-neighbourhood targets (M-sg).
4. **Repeats end the extension**: F2's plasmid ARG extends exactly to the flanking IS copies (900 bp up, 300 bp down) and stops.
5. **Single-context runs work**: F5 recovers 6.1 kb upstream and 6.0–7.2 kb downstream at flank precision 1.0, with no incorrect joins, in every configuration. Its second ARG (`pan_2`) is assembled everywhere but missing from the legacy annotation when the run's database lacked it (c2/s2).
6. **The KMA version** (1.4.9 vs 1.6.18) changes how much disconnected context is recruited, not the final ARG-flank result on these fixtures.
7. **Empty singletons file**: the baseline fails with KMA 1.4.9 (documented legacy limitation); KMA 1.6.18 accepts it.

8. **Target scope (investigation, `planning/07_target_scope_investigation.md`):** on the fixtures' strain graphs, all genuine ARG flank lies in the ARG-connected component; disconnected components held only off-target DNA (F6 paralog and homolog) apart from two ~250 bp frontier fragments in F1e that the next round covered anyway. Keeping all segments would add off-target targets without preserving more context; the F3/F4 flank loss is a branch the short reads cannot resolve, not a selection problem.

9. **M-sg experiment (jobs 181007, 181026; `reports/Msg_experiment_report.md`):** graph targets change nothing in F1, F3, F4, F5. In F2 the whole strain-graph component extends further (+174 bp correct flank) but spreads through the IS repeat into the chromosome (18% of reads off-target); one-link plateaus. In F6 every graph arm extends the chromosome of a 90% non-target homolog (42% of reads off-target), because KMA-based ARG-segment detection accepts the homolog. No arm produced a false join.

## Ongoing

- **M-sg anchor fix (D49, adopted provisionally):** validated in jobs 181041 and 181042.
  - F6: the homolog is a candidate only, and off-target chromosome reads fell from 2,716 to 185 (control 195).
  - F3, F4: unchanged (both F4 allele branches are anchors).
  - F2: unchanged. The extension through the IS region is kept, and repeat spread into the chromosome (2,315 reads) remains a separate, traversal-level issue.
  - No incorrect joins or fallbacks.
- **A/B/C (M4, implementation started; `planning/08_ABC_plan.md`):**
  - Pilot: 15 recruitment rounds in total (rounds 1–15). A assembles after every round, B(3) after rounds 3/6/9/12/15, C only after round 15, with no intermediate diagnostic assemblies.
  - The round limit is an experimental parameter; 25 iterations is recorded as the historical reference only.
  - Implemented with deterministic tests: schedules, config/CLI (`--schedule`, `--assemble-every`, `--total-rounds`), the B/C loop (templates = cycle targets + pool, pool reset, history), resume mid-cycle. A and `compat` are unchanged.
  - **Smoke test passed** (jobs 181171/181172, F1/F2 × 4 arms, 15 rounds; `reports/ABC_smoke_report.md`). History analysis (181173): on long unique flanks, rounds 16–26 still add ~5 kb of correct flank (F1, F5, F6). Where a repeat is reachable (F2), they add off-target reads. The full 24-run synthetic pilot is not required before CAMI.
- **CAMI (`planning/09_CAMI_pilot_plan.md`):**
  - Read-only inventory done. The inputs to run ARGextender are complete for samples 0/2/3/4/6.
  - Scoring needs the genomes extracted, minimap2, and the reference-mode truth builder.
  - Proposed: pilot on sample_4 (inventory → resource probe → 4-arm pilot). Awaiting approval.
- Deferred: full M2 arrays (13 scenarios; vendored vs corrected; full-PanRes control).

- **CAMI sample_4 ground truth built and validated** (jobs 181219, 181228; `reports/CAMI_truth_sample4.md`):
  - 291 microbial genomes, GSA coordinates exact, minimap2 2.28 in `argextender-eval`.
  - 188 recoverable target ARG loci in 20 genomes, mostly with identical copies or shared contexts (labelled).
  - Next: contig scorer and its validation, then recruited-read evaluation, before the CAMI pilot.
- **Graph anchors: Bandage by default (D55, 2026-10-31):** `bandage-reduce` (Bandage 0.9.0 `reduce`, BLAST hits with identity ≥ 90% and alignment ≥ 100 bp) replaces `legacy-match` as the default for graph targets. On the five CAMI samples it gives the same correct and incorrect flank as `legacy-match`, 15% less contig sequence without a target and slightly cleaner recruitment, for ~1 min per run. B(3) with Bandage anchors: job running (see plan D55).
- **Graph anchors (D50, 2026-10-28; default until D55):**
  - The original-compatible `legacy-match` (Perl KMA selection flags + `matchAsm`, no extra threshold, no `-mrs 0`) is the primary rule for A-graph and B(3).
  - The D49 0.97 rule is kept as a comparison arm.
  - On CAMI sample_4 legacy-match keeps the 33 genuine 92–97% target variants that D49 would exclude.
- **CAMI evaluation implemented** (`planning/11_CAMI_evaluation.md`):
  - The contig scorer (minimap2 placement on the source genomes; correct / incorrect / unscored flank, joins, variant bands) and the recruited-read evaluation (CAMI genome of origin plus placement of recruited reads only; on- and off-target categories, frontier) are tested on synthetic genomes.
  - Awaiting approval: real-data validation (job 1), resource probe (2), pilot (3), evaluation (4).
- **CAMI validation and probe (2026-10-28; `reports/CAMI_validation_and_probe.md`):**
  - Scorer exact on 187 GSA windows and 4 × 180 perturbed contigs from the real genomes, after three corrections (tandem genes, per-base expectations, tie-break).
  - Read placement agrees with CAMI's origin for 99.97% of uniquely placed reads; 21.7% ambiguous.
  - Probe: 18 GB peak, ≈ 48 s per round, 6.4 GB storage.
  - Pilot awaiting approval.
- **Streaming read handling (decided 2026-10-28; `planning/12_streaming_reads.md`):** mimic the Perl script's per-round streaming instead of holding all reads in memory (≈ 18 GB → ≈ 1–2 GB), with outputs unchanged. To be implemented after the CAMI pilot evaluation.
- **Seed selection (D52, 2026-10-28; `planning/13_seed_selection.md`):**
  - Seeds are every gene of ARGprofiler's unfiltered `mapstat` (519 on sample_4), with no thresholds; upstream statistics are recorded per seed; final annotation against the complete PanRes.
  - `mapstat.filtered` is refused; earlier filtered-seed results stay as historical benchmarks.
  - The 519-seed CAMI experiment (A-graph, A-scaffold, B(3)) is prepared, awaiting approval.
- **Streaming read handling (D53):** default since 2026-10-28. Validated on sample_4: identical recruited reads, SPAdes inputs and contigs (order-only differences from multi-threaded KMA); peak memory 18.1 → 0.52 GB.
- **Five-sample CAMI benchmark** submitted 2026-10-28: A-scaffold, A-graph, B(3) × samples 0/2/3/4/6; unfiltered-mapstat seeds, streaming, 15 rounds, legacy-match.

## Next three actions

1. Review the validation (`reports/Msg_experiment_report.md`) and decide on the divergent-variant remedy (`06_Msg_plan.md` §11).
2. Decide S1–S8 and start the A/B/C implementation (M4).
3. Before CAMI: validate an indel-aware aligner (`planning/05_minimap2_validation.md`) and re-check the anchor threshold on real genomes (S8).
