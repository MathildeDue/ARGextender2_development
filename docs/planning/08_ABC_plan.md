# Schedules A, B and C: implementation and pilot plan (M4 preparation)

2026-10-26 · Status: **plan only, no code, no jobs**. The anchor fix (D49) passed validation (jobs 181041/181042). Coding starts after the user reviews this plan. Builds on plan §6, §7, D29–D31, D33, D35, D38, D39, D48 and D49.

## 1. Round numbering and the number of rounds

**A/B/C numbering.** Recruitment rounds are numbered **1 to R_total**. Round 1 is the initial recruitment against the seeds. A round is exactly one KMA recruitment pass over all input reads; assemblies are counted separately.

| Setting | R_total | Use |
|---|---|---|
| **Pilot and A/B/C development** | **15** (rounds 1–15) | this plan |
| Main benchmark | **25** (rounds 1–25), **provisional** | kept until the pilot shows whether 15 rounds are enough (§5); not replaced without a decision |

**Legacy conventions stay unchanged.** `compat` and the Perl baseline keep their own counting: round 0 is the seed round, followed by `iter` loop rounds. With `iter` = 25 that makes 26 recruitment passes. Historical results, `--max-rounds`, the `round_000…` directories and `rounds.tsv` of `compat` runs are not changed.

**Mapping to the existing code.** A/B/C round k is internal round k − 1, so the pilot's 15 rounds are internal rounds 0–14, i.e. `--max-rounds 14`. The A/B/C config takes `--total-rounds R_total` and derives the internal limit. The A/B/C `rounds.tsv` carries both `round` (internal, 0-based, as legacy) and `recruitment_round` (1-based). Reports and tables use `recruitment_round`.

**Note for the main benchmark.** 25 rounds in total (A/B/C numbering) is one recruitment pass fewer than the legacy `iter` = 25 (26 passes). The A-graph and C arms do not depend on this difference. It matters only if A/B/C results are put next to historical `compat`/Perl runs; those runs keep their 26 passes and are labelled as such.

## 2. Strategies in the pilot

| | Assemblies after rounds | Count | Targets after an assembly | Templates in rounds without assembly | Pool |
|---|---|---|---|---|---|
| **A** | 1, 2, …, 15 | 15 | whole ARG-connected components of `strain_graph.gfa` from recruitment anchors (D48/D49); fallback to scaffolds with a reason | none (every round assembles) | reset after every assembly (as now) |
| **B(3)** | 3, 6, 9, 12, 15 | 5 | as A, as the next cycle-start targets | cycle-start targets ∪ the whole active pool (direct and rescued, both mates; D29) | reset after each assembly (D30) |
| **C** | 15 | 1 | none (no intermediate graph) | seeds ∪ the whole active pool | never reset |

- B(2) assembles after rounds 2, 4, …, 14 and 15 (8 assemblies). B(5) assembles after rounds 5, 10 and 15 (3 assemblies). Both come after the B(3) pilot. The last round always assembles.
- Rounds 1–3 of B(3) and round 1 of A recruit against the seeds. Rounds 4–6 of B(3) recruit against the round-3 graph targets plus the pool.

**Identical in every strategy:**
- exactly 15 recruitment operations, with the stop rule `fixed-rounds` (no early stop by `legacy-corrected` or `no_new_reads`);
- the same starting seeds (the 27-gene fixture database, or the run's detected references);
- the same input reads and their checksums;
- KMA 1.6.18 and SPAdes 3.15.5 from `argextender-dev`, with identical flags (legacy recruitment flags incl. `-1t1`; `--meta --only-assembler -k 21,33,55,87`);
- history and statistics that survive pool resets (D31, direct and rescued counted separately);
- the four final outputs, from the legacy scaffold selection of the round-15 assembly (D17, D34, D39);
- the same safety handling (D35).

The analysis checks these per run: config, executables, input checksums, number of recruitment operations. It flags any run that does not complete all 15 rounds, for example a run stopped because the targets became empty or because a safety limit triggered. Such a run is reported with its reason, never dropped.

A-graph is the main A arm. **A-scaffold** (`compat` targets, but 15 rounds under `fixed-rounds`) is an additional control in the pilot. The historical `compat` runs are not rerun and not changed.

## 3. What is recorded (to decide whether more rounds help)

**Recruitment progression, every round, all strategies:**
- direct, rescued and new reads;
- pool size;
- templates (records, bp, checksum);
- recruitment precision and recall of direct and rescued reads within 1/5/10/20 kb of the true ARG instances;
- paralog, homolog and off-replicon pool reads;
- the farthest true position reached by recruited reads on each side of each target ARG, i.e. the recruitment frontier in bp;
- graph-target statistics (records, bp, growth, components, link distance, repeat suspects, candidate-only segments) after each assembly in A and B.

**Biological result at every assembly** (A: rounds 1–15; B(3): rounds 3, 6, 9, 12, 15; C: round 15). The round's selected scaffolds are evaluated with the evaluation spec:
- correct ARG flank per side;
- flank precision;
- incorrect joins;
- ARG instance and context recall;
- context present in any scaffold.

Per run, the round of the last gain in correct flank and the round of the last gain in recruitment frontier are recorded.

**Is 15 enough?** The question is answered from these curves:
- did correct flank (A, B) and the recruitment frontier (all strategies) still increase in rounds 13–15?
- For A, existing evidence is also available: the historical 26-round A runs (M3 controls; M-sg 181041) hold every round's scaffolds. Their per-round correct flank can be evaluated without new jobs (analysis only, in SLURM) and shows whether rounds 16–26 added correct flank on the fixtures.

**C has only one assembly.** Its progression is visible only through recruitment until round 15. An optional diagnostic is to assemble C's saved pools at rounds 3, 6, 9 and 12 *outside* the run: the strategy's own result is unaffected, and the diagnostic costs four extra SPAdes runs per scenario. This needs a decision (S10).

**Cost:** KMA and SPAdes calls, wall time, peak memory and the largest pool and template set.

## 4. Implementation steps (each with tests on fake tools before any SLURM run)

1. **Schedule object** (`argextender/schedule.py`): `assemble_after(k, R_total)` with k = 1…R_total, for A (always), B(N) (`k % N == 0` or `k == R_total`) and C (`k == R_total`). The config gains `--schedule A|B|C`, `--assemble-every N` (B only) and `--total-rounds`. Today's A behaviour, checkpoints and `compat` stay byte-identical; a regression test compares against the current A runs.
2. **Read templates.** Write the active pool as a FASTA template file: both mates and singletons, the internal mate IDs (D45), one record per read. The round's KMA templates are the targets FASTA plus the pool FASTA.
3. **Pool handling** (plan §6 pseudocode): `new = (hits ∪ mates(hits)) − active_pool`. The pool is reset only after an assembly, and the history records the round, the cycle and direct/rescued for every read.
4. **Rounds without assembly** produce no scaffolds and no selection. `rounds.tsv` gains the columns `recruitment_round`, `assembled`, `cycle`, `templates_records`, `templates_bp`, `pool_reads` and `new_reads`.
5. **Stopping.** In the pilot only `fixed-rounds` applies. Every run records `recruitment_rounds`, `assemblies`, `stopped_by` and the round of the last valid assembly. The legacy-corrected rule and `no_new_reads` are computed and reported as diagnostics but do not stop the run. If the round-15 assembly fails or is unsafe, the last valid result is kept and the run is flagged; C then has no valid result (S6).
6. **Checkpoint/resume** for rounds without assembly: the pool and the templates are part of the round state. A kill/resume test runs mid-cycle for B(3) and for C.
7. **Evaluation** (`slurm/abc_compare.py`, generalised from `msg_compare.py`): identical metrics and code for every strategy (§3). The settings check is "identical except schedule and N".
8. **SLURM pilot (only after approval):** F1–F6 × {A-graph, A-scaffold, B(3), C} = 24 runs plus the analysis, at 1 CPU, 4 GB and 30 min each. C's final assembly can be the largest; its memory is measured, not assumed. Separately, there is the analysis-only per-round flank evaluation of the existing 26-round A runs (§3). B(2) and B(5) follow after the pilot results.

**Tests** (deterministic, fake KMA and SPAdes), with R_total = 15:
- A assembles after rounds 1–15 (15 assemblies), B(3) after 3, 6, 9, 12 and 15, and C after 15 only;
- B(2) and B(5) assemble at the expected rounds, including the forced final assembly;
- every strategy performs exactly 15 KMA recruitment passes from the same seeds;
- the `recruitment_round` ↔ internal round mapping, and that `compat` with `--max-rounds 25` still gives 26 passes;
- templates in a round without assembly = cycle-start targets plus the whole pool;
- the pool is reset after an assembly while the history persists;
- C never builds graph targets;
- every stop reason is reachable and recorded;
- A is unchanged, and resume mid-cycle gives the same result.

## 5. What is not changed

- the recruitment flags and the SPAdes command;
- the legacy final selection and D34 annotation;
- the graph policy (whole ARG-connected component) and the anchor rule (D49, 0.97 provisional);
- `compat` counting and every historical result;
- the safeguard decisions: monitoring only, ordinary SLURM limits, no target cap or repeat filter.

The run-level target-growth stop is decided in M4 (S4).

## 6. Risks to watch

- **C pool growth.** Off-target reads (paralogs; V1: KMA recruits down to ~85–90%) stay in C's pool and recruit further.
- **Repeat spread under B.** Spread through repeats (F2) can enter B's pool between assemblies.
- **Fewer rounds than the M-sg runs.** In 181041 the F2 component arm was still growing at round 26. 15 rounds may truncate exactly the cases where extension continues, which the curves in §3 will show.
- **Cost.** Every round is a full KMA pass. B and C save only assembly time, and their template sets grow.

## 7. Decisions

| # | Decision | Status / proposal |
|---|---|---|
| S1 | Stop rule for the comparison | **Decided for the pilot:** `fixed-rounds`, the same number of recruitment operations for every strategy. Legacy-corrected and `no_new_reads` as diagnostics only. |
| S2 | Number of rounds | **Decided:** 15 in total for the pilot and development; 25 in total, provisional, for the main benchmark until the pilot shows whether 15 is enough. |
| S3 | B round counting | **Decided:** rounds 1–R_total; B(N) assembles after rounds N, 2N, … and always after the last round. |
| S4 | Safety-limit values (D35, P10) and the run-level target-growth stop | Open. Pool and template caps would be set from M2 pool sizes and node memory, recorded and never silently trimmed. Pilot: ordinary SLURM limits only. |
| S5 | C templates | Whole pool every round (D29); frontier-only templates are a later experiment. |
| S6 | Outputs when the final assembly is unusable | Empty outputs flagged `no_valid_assembly`, kept in the results (D35). |
| S7 | A arms | A-graph primary; A-scaffold (15 rounds, `fixed-rounds`) as the control. |
| S8 | Anchor threshold on real data | Re-check 0.97 before CAMI; divergent-variant remedy open (`06_Msg_plan.md` §11). |
| S9 | Equal recruitment opportunities | **Resolved by S1–S3:** same counting (rounds 1–15), the same 15 KMA passes, assemblies counted separately. |
| S10 | Diagnostic assemblies of C's saved pools at rounds 3/6/9/12 | Open. They show C's progression; 4 extra SPAdes runs per scenario. |
| S11 | Main benchmark: 25 passes in total, or 26 to match the legacy `iter` = 25 | Open; see §1. |
