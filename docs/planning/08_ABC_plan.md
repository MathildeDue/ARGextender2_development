# Schedules A, B and C: implementation plan (M4 preparation)

2026-10-26 · Status: **plan only, no code**. Coding starts after the anchor fix (D49, `06_Msg_plan.md` §11) passes its validation and after the decisions in §5. Builds on plan §6, §7, D29–D31, D33, D35, D38, D39 and D48.

## 1. Strategies

| | Assembly | Next targets after an assembly | Templates in rounds without assembly | Pool |
|---|---|---|---|---|
| **A** | after every round | whole ARG components of `strain_graph.gfa` from recruitment anchors (D48/D49); fallback to scaffolds with a reason | none (every round assembles) | reset after every assembly (as now) |
| **B(N)** | after every N-th recruitment round and in the last round; N = 3 first, then 2 and 5 | as A, as the cycle-start targets | cycle-start targets ∪ the whole active pool (direct and rescued, both mates; D29) | reset after each assembly (D30) |
| **C** | once, after the last round | none (no intermediate graph) | seeds ∪ the whole active pool, every round | never reset |

Shared by all three:
- the same maximum number of recruitment rounds R;
- KMA 1.6.18 and SPAdes 3.15.5 with identical flags (legacy recruitment flags incl. `-1t1`; `--meta --only-assembler -k 21,33,55,87`);
- the same seeds and the same read input;
- history and statistics that survive pool resets (D31, direct and rescued counted separately);
- the four final outputs from the legacy scaffold selection of one assembly (D17, D34, D39);
- the same safety limits (D35).

A with graph targets is the main A arm; A with scaffold targets (`compat`) stays as the control.

## 2. Implementation steps (each with tests on fake tools before any SLURM run)

1. **Schedule object** (`argextender/schedule.py`): `assemble_after(round, R)` for A (always), B(N) (`round % N == 0` and the last round) and C (last round only). The config accepts `--schedule A|B|C` and `--assemble-every N` (B only). A's behaviour and checkpoints stay byte-identical; a regression test compares against the current A runs.
2. **Read templates.** Write the active pool as a FASTA template file. This includes both mates and singletons, uses the internal mate IDs (D45) and puts one record per read. The round's KMA templates are then the targets FASTA plus the pool FASTA. Templates are recorded per round as counts, bp and a checksum.
3. **Pool handling in the loop** (plan §6 pseudocode): `new = (hits ∪ mates(hits)) − active_pool`. The pool is reset only after an assembly. The history records the round, the cycle and direct/rescued for every read.
4. **Rounds without assembly** produce no scaffolds and no selection. `rounds.tsv` gains the columns `assembled`, `cycle`, `templates_records`, `templates_bp`, `pool_reads` and `new_reads`. Each round directory records which targets it used.
5. **Stopping and stop reasons** (needs decision S1). Every run records `rounds`, `assemblies`, `stopped_by` and the round of the last valid assembly. The reasons are:
   - `max_rounds`;
   - `no_new_reads` (a round adds no read to the pool), if adopted;
   - `no_improvement`: the legacy-corrected rule, which can only be evaluated at assembly rounds;
   - `safety:<limit>` (D35);
   - `assembly_failed`.
   A run that stops early still performs the final assembly of its current pool. The exceptions are a failed assembly and an unsafe state, where the last valid result is kept and the run is flagged (D35).
6. **Checkpoint/resume** for rounds without assembly: the pool and the templates are part of the round state. A kill/resume test runs for B(3) and C.
7. **Evaluation.** Generalise `slurm/msg_compare.py` into a schedule-agnostic comparison that applies identical metrics to every strategy:
   - recruitment precision and recall at 1/5/10/20 kb, direct and rescued, per round;
   - paralog, homolog and off-replicon pool reads;
   - final correct flank, flank precision, incorrect joins, instance and context recovery;
   - rounds, assemblies, stop reason;
   - KMA and SPAdes calls, wall time, peak memory and the largest pool.
   The settings check is extended to "identical except schedule and N".
8. **SLURM (after approval):** F1–F6 × {A, B(3), C} on the fixtures, then B(2) and B(5). Resources follow job 181007 (1 CPU, 4 GB, 30 min per run). C's final assembly can be the largest; its memory is measured, not assumed.

Tests (deterministic, fake KMA and SPAdes):
- the assembly rounds for A, B(2), B(3), B(5) and C at R = 7;
- templates in a round without assembly = cycle-start targets plus the whole pool;
- the pool is reset after an assembly and the history persists;
- C never builds graph targets;
- every stop reason is reachable and recorded;
- A is unchanged;
- resume mid-cycle gives the same result.

## 3. What is not changed

The recruitment flags, the SPAdes command, the legacy final selection, D34 annotation, the graph policy (whole component), the anchor rule (D49) and the safeguard decisions:
- monitoring only;
- ordinary SLURM limits;
- no target cap or repeat filter.
The run-level target-growth stop is decided in M4 (S4).

## 4. Risks to watch

- **C pool growth.** C has no assembly to filter unrelated reads, so off-target reads (paralogs; V1: KMA recruits down to ~85–90%) stay in the pool and recruit further.
- **Repeat spread under B.** Spread through repeats (F2) can enter B's pool between assemblies.
- **Cost.** Every round is a full KMA pass in every schedule. B and C save only assembly time, and their template sets grow (plan §7 cost note).

## 5. Scientific decisions needed before coding

| # | Decision | Proposal |
|---|---|---|
| S1 | **Stop rule for the comparison.** D33 says a fixed maximum R for all three strategies; does any early stop apply? | Fixed R as the primary comparison (D33). Report `no_new_reads` as a diagnostic, without stopping, in the first runs. Evaluate the legacy-corrected rule at assembly rounds only as a secondary arm. |
| S2 | **The value of R** | 25, as in M3/M-sg (F6 and the F2 component arm reach it, so it binds). Alternatively derive R from the M2 baseline's first round without improvement (D33). |
| S3 | **B round counting**: is round 0 (the seed round) part of the first cycle, and is there a forced final assembly when R is not a multiple of N? | Round 0 recruits from the seeds with no assembly. Assemble after rounds N, 2N, … and always after round R. |
| S4 | **Safety-limit values (D35, P10)** and the run-level target-growth stop, now especially for C's pool | Pool-size and template-bp caps set from M2 pool sizes and node memory; recorded, never silently trimmed. |
| S5 | **C templates**: seeds plus the whole pool for every round (D29 as written), or frontier-only templates (D29 [LATER]) | Whole pool (as decided); frontier-only remains a later experiment. |
| S6 | **Outputs when the final assembly is unusable** (C has no earlier assembly) | Empty outputs, flagged `no_valid_assembly`, kept in the results (D35). |
| S7 | **Which A arms enter the main comparison** | A-graph (D48/D49) as primary; A-scaffold (`compat`) as the control. |
| S9 | **Equal recruitment opportunities.** Under `legacy-corrected`, A can stop early (F2 one-link stopped after 9 rounds) while C always runs to R. Round counting must be the same for all three strategies: here R counts loop rounds after round 0 (M3 runs report 26 = round 0 + 25). | `fixed-rounds` for all strategies in the main comparison. A round is one KMA pass; assemblies are counted separately. |
| S8 | **The anchor threshold on real data** (0.97 is from synthetic cases; 96–97% undecided) | Re-check before CAMI on real reference genomes; not part of M4 coding. |
