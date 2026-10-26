# ARGextender 2.0: project status

Updated 2026-10-25. Short overview; details in `planning/02_development_plan.md` (decisions, roadmap), `reports/` (milestone reports; latest results in `reports/M2_progress.md`) and `hpc/README.md` (how jobs run). Synthetic data only so far; CAMI is handled separately and not used by these jobs.

## Goal in one paragraph

ARGextender recovers the genomic context (flanks) of antimicrobial-resistance genes in metagenomes by alternating KMA read recruitment and SPAdes assembly. ARGextender 2.0 will compare three schedules: assemble after every round (A), every N rounds (B) or only at the end (C), judged first by correct flank recovery and then by cost. The original Perl script (`legacy/human_microbiome/targetAsm.pl`, unchanged) is the baseline.

## Milestones

| Milestone | Status |
|---|---|
| M1 Foundation + legacy harness | **Complete** (2026-10-23, job 179679: 96 tests, all acceptance criteria) |
| V1 KMA with read and short-segment templates | **Complete** (qualified GO / GO) |
| M2 Fixtures, evaluation, baseline characterisation | **Partly complete, rest deferred**: fixtures, truth, evaluation spec v3, scoring, pilot and the **stopping-corrected comparator validation** (12/12) done; full arrays deferred |
| M3 Python core (`compat`) | **Complete** (2026-10-25, `reports/M3_report.md`): identical to the corrected comparator on all 14 synthetic scenarios; real-tool resume verified; complete-PanRes annotation changes only `.frag` files |
| M-sg Strain-graph targets | **In progress** (`planning/06_Msg_plan.md`): graph-target mode (profile `msg`) with the **whole ARG-connected component as default policy** (D48) and one-link as control; KMA-based ARG-segment detection validated on synthetic truth (24/24, one known seeding limit); integration experiment (18 tasks) prepared |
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

- **M-sg anchor fix (D49, proposed, `planning/06_Msg_plan.md` §11):** graph segments now start the target traversal only if they are seed-consistent with a seed. The rule is substitution identity ≥ 0.97 over the related part of the KMA alignment; candidate-only hits are recorded, not targeted. On 50 synthetic and real cases it is the only criterion compared that has no errors. It rejects the F6 homolog (0.90) and keeps partials, reverse segments, indel alleles and both F4 branches. Raising the local-window threshold instead either admits 95% homologs or drops true variants and the F4 branch. The focused SLURM validation (F2, F3, F4, F6 × component and one-link; 8 tasks plus the analysis against job 181007) is prepared, **not submitted**.
- **A/B/C** (`planning/08_ABC_plan.md`): implementation plan and the open decisions S1–S8; no code until the anchor fix passes validation.
- Deferred: full M2 arrays (13 scenarios; vendored vs corrected; full-PanRes control).

## Next three actions

1. Approve and submit the focused anchor validation (`06_Msg_plan.md` §11), then accept or revise D49.
2. Decide S1–S8 and start the A/B/C implementation (M4).
3. Before CAMI: validate an indel-aware aligner (`planning/05_minimap2_validation.md`) and re-check the anchor threshold on real genomes (S8).
