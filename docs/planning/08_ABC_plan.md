# Schedules A, B and C: implementation and pilot plan (M4)

2026-10-26 · Status: **implementation started** (§8). Schedules, config, CLI and the B/C loop are implemented with deterministic tests on stand-in tools. No real-tool A/B/C job has run; the pilot job plan will be shown for review first. Builds on plan §6, §7, D29–D31, D33, D35, D38, D39, D48 and D49.

## 1. The number of rounds is an experimental parameter

The historical 25 iterations come from the original ARGprofiler pipeline. They were never shown to be optimal and are **not** treated as biologically correct or final.

| Setting | Recruitment rounds | Status |
|---|---|---|
| **Initial A/B/C pilot and development** | **15 in total** (rounds 1–15, round 1 = recruitment against the seeds) | decided |
| Historical reference | 25 iterations of the legacy loop (`iter` = 25: round 0 + 25 loop rounds = 26 recruitment passes) | recorded as the historical reference setting, **not an optimised value** |
| Main benchmark | **not selected**; chosen from the pilot by the procedure in §5 | open |

Within each comparison, **A, B and C always use the same round limit**.

**Numbering.** A/B/C reports number recruitment rounds 1..N. Round k is the workflow's internal round k − 1: the `round_<k−1>` directory and the `round` column of `rounds.tsv`. The CLI takes `--total-rounds N`, which equals `--max-rounds N−1`. The manifest records `recruitment_rounds` and `assembly_rounds` (1-based). `compat`, the Perl baseline and all historical results keep their own counting and are unchanged.

## 2. Strategies (pilot: N = 15)

| | Assemblies after rounds | Count | Targets after an assembly | Templates of a round | Pool |
|---|---|---|---|---|---|
| **A** | 1–15 | 15 | whole ARG-connected strain-graph components from anchors chosen by the original KMA selection + `matchAsm` (`legacy-match`, D48/D50); scaffold fallback with a reason | the current targets | reset after every assembly |
| **B(3)** | 3, 6, 9, 12, 15 | 5 | as A, used as the next cycle-start targets | cycle-start targets ∪ the whole active pool (both mates, singletons; D29) | reset after each assembly (D30) |
| **C** | 15 | **1** | none: no intermediate graph and **no intermediate diagnostic assemblies** in the pilot | seeds ∪ the whole active pool | never reset |

- B(2) assembles after rounds 2, 4, …, 14 and 15; B(5) after rounds 5, 10 and 15. Both run after the B(3) pilot. The last round always assembles.
- Diagnostic intermediate assemblies of C may be considered later, if needed. They are not part of the pilot.

**Identical in every strategy:**
- the same round limit and exactly one KMA recruitment pass per round;
- stop rule `fixed-rounds` (the only rule accepted for B and C);
- the same seeds and the same input reads;
- KMA 1.6.18 and SPAdes 3.15.5 from `argextender-dev`, with identical flags (legacy recruitment flags incl. `-1t1`; `--meta --only-assembler -k 21,33,55,87`);
- the history survives pool resets (D31; direct and rescued counted separately; first round and cycle per read);
- the four final outputs come from the legacy scaffold selection of the last assembly (D17, D34, D39);
- safety handling (D35).

A run that does not complete all rounds (empty targets, failed assembly, safety limit) is reported with its reason, never dropped.

**Arms in the pilot:**
- **A-graph**: the main A arm, whole components, `--graph-anchor-rule legacy-match` (D50; B(3) uses the same rule);
- **B(3)-graph**;
- **C**;
- **A-scaffold** (`compat` targets, `fixed-rounds`, 15 rounds): a control.

## 3. What is recorded

**Every round, every strategy (recruitment progression):**
- direct, rescued and new reads; pool size before and after; whether the round added any read (`no_new_reads`);
- templates (records, bp, checksum) and cycle-start targets (records, bp);
- recruitment precision and recall of direct and rescued reads within 1/5/10/20 kb of the true ARG instances;
- paralog, homolog and off-replicon pool reads;
- the **recruitment frontier**: the farthest true position reached by recruited reads on each side of each target ARG instance;
- after each assembly in A and B, the graph-target statistics (records, bp, growth, components, link distance, repeat suspects, candidate-only segments).

**At every scheduled assembly** (A: rounds 1–15; B(3): rounds 3, 6, 9, 12, 15) the selected scaffolds are evaluated with the evaluation spec:
- correct ARG flank per side;
- flank precision;
- incorrect joins;
- ARG instance and context recall;
- context present in any scaffold.

**C: final assembly quality at its actual endpoint** (round 15), with the same metrics.

**Cost:** KMA and SPAdes calls, wall time per round and in total, peak memory, and the largest pool and template set.

## 4. Implementation status

| Step | Status |
|---|---|
| Schedule object (`argextender/schedule.py`): `assemble_after(k)`, `assembly_rounds()` | **done** |
| Config: `schedule` A/B/C, `assemble_every` (B only); B/C require `fixed-rounds`; C refuses graph target sources; `total_rounds` property | **done** |
| CLI: `--schedule A\|B\|C`, `--assemble-every N`, `--total-rounds N` | **done** |
| B/C loop (`Workflow.loop_periodic`): templates = cycle-start targets + pool reads; pool accumulates, reset after a B assembly; graph targets built exactly as under A; C assembles once; history with first round and cycle | **done** |
| Per-round state for resume (`pool_after.json`, cycle targets in the checkpoint); kill/resume mid-cycle | **done** |
| Outputs: `<prefix>.schedule.tsv` (B/C: recruitment round, cycle, assembly, cycle targets, pool before/after, new reads); manifest `recruitment_rounds`, `assemble_every`, `assembly_rounds` | **done** |
| A and `compat`: unchanged code path (the existing loop; no `schedule.tsv`; checkpoints unchanged) | **verified by the existing tests** |
| Analysis `slurm/abc_compare.py`: §3 metrics for every strategy, the frontier, per-assembly flank, settings check "identical except schedule and N" | **next** |
| Pilot SLURM job plan | **after the analysis script; shown for review, not submitted** |

**Tests** (`tests/test_abc_schedules.py`; stand-in KMA and SPAdes; full suite 232 passed, 5 skipped):
- the assembly rounds of A (1–15), B(3) (3, 6, 9, 12, 15), C (15), B(2) and B(5);
- inconsistent settings are rejected;
- `--total-rounds 15` gives 14 internal loop rounds, and `compat` keeps 25 loop rounds = 26 passes;
- A, B and C make the same 7 recruitment passes from the same seeds and all stop by `max_rounds`;
- B round templates are the seeds plus both mates of every pool pair, and rounds without an assembly run no SPAdes;
- after a B assembly, the next round's templates are exactly the graph targets with an empty pool;
- the history persists over pool resets, and targets are built only where a new cycle starts;
- C assembles once, builds no graph targets, its pool never shrinks, and every round recruits against the seeds plus the whole pool;
- A's files and checkpoint are unchanged;
- kill/resume inside a cycle gives byte-identical outputs, history, schedule table and templates (B and C).

## 5. Choosing a round limit from the results without favouring one strategy

The difficulty: A is evaluated after every round, B every 3 rounds, and C only at the end. A rule based on per-assembly flank curves would favour A, which gives 15 measurements against C's one. The procedure therefore rests on measures every strategy has for every round, and confirms them with an endpoint comparison at equal round limits.

1. **Pre-specify the thresholds before looking at the pilot.** Proposal:
   - frontier gain < 150 bp per side (about one read length);
   - no new on-target reads (within 20 kb of a true ARG) over 3 consecutive rounds;
   - endpoint gains below 100 bp correct flank and 0 in context recall;
   - a precision change < 0.02.
2. **Saturation per strategy and scenario, from recruitment progression** (measured every round for all three). R_sat is the first round after which the frontier and on-target recruitment stop growing by the step-1 thresholds. Correct flank at B's and A's assemblies is reported as supporting evidence only.
3. **A candidate limit for everyone.** R* is the maximum of R_sat over all strategies and scenarios, plus a 3-round margin. Taking the maximum means no strategy is cut off while still improving. The same R* applies to A, B and C.
4. **If any strategy is still growing at round 15** (frontier or on-target reads in rounds 13–15), 15 rounds are insufficient. The next step is an equal-limit comparison at a larger limit (e.g. 25) for all three strategies; it is never extended for one strategy only.
5. **Endpoint check at equal limits.** Compare final correct flank, context recall, flank precision, incorrect joins and recruitment specificity (precision, off-target pool reads) at 15 and at the larger limit, for every strategy. The extra rounds are justified if, for at least one strategy, they meet the step-1 gains without losing specificity beyond the threshold, weighed against the measured extra cost (KMA passes, CPU time, memory).
6. **Robustness of the conclusion.** Report the A/B/C ranking at every limit compared. If the ranking depends on the round limit, that dependence is the result; a limit is not chosen to make one strategy look better.
7. **Existing evidence for A (analysis only, no new runs).** The historical 26-round A runs (M3 controls; M-sg 181041) hold every round's scaffolds. Their per-round correct flank shows whether rounds 16–26 ever added flank on the fixtures. This is a SLURM analysis job, to be proposed with the pilot plan.

Synthetic fixtures are for development (D15). The limit for the main benchmark should be re-checked on the reference datasets before it is fixed.

## 6. What is not changed

- the recruitment flags and the SPAdes command;
- the legacy final selection and D34 annotation;
- the graph policy (whole ARG-connected component for A and B) and the anchor rule (D50 `legacy-match`; D49 `seed-consistent` only as a comparison arm);
- `compat`, the Perl scripts, the corrected comparator, every historical result and the ARGprofiler pipeline;
- the safeguard decisions: monitoring only, ordinary SLURM limits, no target cap or repeat filter.

The run-level target-growth stop is decided in M4 (S4).

## 7. Risks to watch

- **C pool growth.** Off-target reads (paralogs; V1: KMA recruits down to ~85–90%) stay in C's pool and recruit further.
- **Repeat spread under B.** Spread through repeats (F2) can enter B's pool between assemblies.
- **Truncated extension.** In 181041 the F2 component arm was still growing at round 26; 15 rounds may truncate such cases (§5 step 4).
- **Cost.** Every round is a full KMA pass. B and C save only assembly time, and their template sets grow.

## 8. Decisions

| # | Decision | Status |
|---|---|---|
| S1 | Stop rule | **Decided:** `fixed-rounds` for every strategy; the legacy-corrected rule and `no_new_reads` are diagnostics only |
| S2 | Round limit | **Decided:** 15 in total for the pilot. 25 iterations is the historical reference only. The benchmark limit is chosen by §5 |
| S3 | B round counting | **Decided:** rounds 1..N; B(N) assembles after rounds N, 2N, … and always after the last |
| S4 | Safety-limit values (D35, P10) and the target-growth stop | Open; the pilot uses ordinary SLURM limits |
| S5 | C templates | Whole pool every round (D29); frontier-only later |
| S6 | Outputs when the final assembly is unusable | Empty outputs flagged `no_valid_assembly`, kept in the results (D35) |
| S7 | A arms | A-graph primary; A-scaffold control |
| S8 | Anchor threshold on real data | Re-check 0.97 before CAMI; divergent-variant remedy open (`06_Msg_plan.md` §11) |
| S9 | Equal recruitment opportunities | **Resolved** by S1–S3 |
| S10 | Diagnostic intermediate assemblies of C | **Decided:** none in the pilot; reconsider later if needed |
| S11 | Benchmark limit (25 vs 26 passes) | **Superseded** by §5: the limit is chosen from the pilot |
| S12 | The §5 thresholds (frontier 150 bp, flank 100 bp, precision 0.02, 3-round window, 3-round margin) | **Proposed**; to be fixed before the pilot runs |

## 9. Real-tool job plan (prepared 2026-10-26, **not submitted**)

All runs: 15 recruitment rounds (`--stop-rule fixed-rounds --total-rounds 15`), 1 thread, KMA 1.6.18 and SPAdes 3.15.5 from `argextender-dev`, the M2 fixture reads, the 27-gene fixture database as seeds. Plateaus never stop a run; a run ends early only on an unrecoverable condition: empty targets after an assembly (nothing left to recruit with), a failed tool, or a SLURM limit. Saturation measures are exploratory (S12).

| Arm (task % 4) | Arguments |
|---|---|
| 0 A-graph | `--profile msg --target-source strain-graph --graph-policy component --graph-anchor-rule legacy-match --schedule A` |
| 1 A-scaffold | `--profile compat --schedule A` |
| 2 B3-graph | `--profile msg --target-source strain-graph --graph-policy component --graph-anchor-rule legacy-match --schedule B --assemble-every 3` |
| 3 C | `--profile compat --schedule C` |

```bash
cd /hpc/projects/2026/unseenbio/ARGprofiler2 && mkdir -p runs/slurm
# 1. smoke test: F1, F2 x 4 arms (8 tasks) + analysis
j=$(sbatch --parsable --array=0-7 slurm/abc_pilot.sbatch)
sbatch --dependency=afterany:$j slurm/abc_analysis.sbatch $j --scenarios F1_single_context,F2_is_flanked_plasmid
# 2. after review of 1: full pilot F1-F6 x 4 arms (24 tasks; F1/F2 rerun so the pilot is one job) + analysis
j=$(sbatch --parsable --array=0-23 slurm/abc_pilot.sbatch)
sbatch --dependency=afterany:$j slurm/abc_analysis.sbatch $j
# 3. independent, analysis only: rounds 16-26 of the existing 26-round A runs
sbatch slurm/abc_history.sbatch
```

**Resources.** Each task: 1 CPU, 4 GB, 30 min. Each analysis: 1 CPU, 4 GB, 30 min.
- Reference: the 26-round A runs took ≤ 3 min 19 s and ≤ 55 MB.
- C's template set and final pool are the largest of any arm. Their cost is measured in the smoke test before the full pilot.

**Smoke-test acceptance** (F1, F2 × 4 arms):
1. All 8 runs complete 15 recruitment rounds (`stopped_by = max_rounds`), with identical settings and seeds (`abc_compare` reports 0 problems).
2. Assembly rounds: A 1–15, B(3) 3/6/9/12/15, C 15 only; 15 KMA recruitment passes in each run.
3. Every table has a row for every round; every scheduled assembly is scored; C is scored only at round 15.
4. No incorrect joins in any arm. A-scaffold F1 matches the corresponding rounds of the M3 control (180826), which shows A is unchanged.
5. The C and B pools and the read history are kept (`pool.json`, `reads_history.tsv.gz`). Runtime and memory are within the limits, with C's recorded.

**Full pilot:** the same criteria on F1–F6. It is then reported against the questions in §3 and §5. No round limit is chosen from it automatically.

**History analysis:** 12 historical runs (A-scaffold and A-graph, F1–F6). Per run it reports round 15 against rounds 16–26 (correct flank, context recall, incorrect joins, frontier, pool precision and off-target reads, wall time). F2 A-scaffold stopped after 4 rounds and is reported as not informative.

**Anchor rule (D50, 2026-10-28).**
- A-graph and B(3) use `legacy-match`; `abc_pilot.sbatch` passes it explicitly, and `abc_compare.py` checks it (`--anchor-rule`).
- The smoke test 181171 ran before D50 with D49 anchors. On F1/F2 the two rules give identical targets in every round (`06_Msg_plan.md` §12–13), so it stands; it is re-analysed with `--anchor-rule seed-consistent`.
