# A/B/C smoke test (F1, F2) and the historical round analysis

2026-10-26 · Jobs 181171 (8 runs), 181172 (analysis), 181173 (history analysis) · Plan `planning/08_ABC_plan.md` · Synthetic fixtures only (D15)

## Smoke test: does each strategy work with 15 recruitment rounds?

**Design.** F1 and F2 × {A-graph, A-scaffold, B(3)-graph, C}:
- 15 recruitment rounds, `fixed-rounds`;
- KMA 1.6.18 and SPAdes 3.15.5 from `argextender-dev`;
- the same reads and the same 27-gene seed database, 1 thread.

Results: `runs/abc/analysis_181171/`.

| Acceptance criterion | Result |
|---|---|
| 1. All 8 runs complete 15 rounds; settings and seeds identical | **met**: 8/8 `max_rounds`, 0 problems |
| 2. Assemblies at the scheduled rounds; 15 KMA recruitment passes per run | **met**: A 1–15, B(3) 3/6/9/12/15, C 15; 15 recruitment passes in every run (from `tools.log`) |
| 3. A table row per round; every scheduled assembly scored; C only at 15 | **met**: 15 rows per run; 15 / 5 / 1 scored assemblies |
| 4. No incorrect joins; A-scaffold F1 equals the M3 control | **met**: 0 incorrect joins, flank precision 1.0. Recruited reads, selections and targets are identical to job 180826 in all 15 rounds; the round-1 seed file differs only in line wrapping (identical sequences) |
| 5. B/C pools and history kept; runtime and memory | **met**: `pool.json` every round, `reads_history.tsv.gz`, `schedule.tsv`. 25 s to 2.5 min per run, ≤ 56 MB peak |

| Scenario | Arm | Assemblies | Final correct flank | Final pool reads | Pool off-target (> 20 kb) | Frontier, mean of sides | Wall |
|---|---|---|---|---|---|---|---|
| F1 | A-graph | 15 | 7,041 bp | 1,558 | 0 | ~3.5 kb | 121 s |
| F1 | A-scaffold | 15 | 7,041 bp | 1,558 | 0 | ~3.5 kb | 121 s |
| F1 | B(3) | 5 | 7,041 bp | 1,558 | 0 | ~3.5 kb | 61 s |
| F1 | C | 1 | 7,041 bp | 1,558 | 0 | ~3.5 kb | 25 s |
| F2 | A-graph | 15 | 1,374 bp | 6,446 | 1,263 | ~4.0 kb | 146 s |
| F2 | A-scaffold | 15 | 1,200 bp | 1,348 | 0 | ~1.0 kb (stops at round 3) | 120 s |
| F2 | B(3) | 5 | 1,374 bp | 6,446 | 1,263 | ~4.0 kb | 70 s |
| F2 | C | 1 | 1,374 bp | 6,446 | 1,263 | ~4.0 kb | 37 s |

**Reading.** On these two simple fixtures, A-graph, B(3) and C reach the same reads and the same final result, and B and C need 2–5× less wall time. A-scaffold recruits only what its selected scaffolds cover. In F2 it plateaus by round 3: it does not extend through the IS repeat and has no off-target reads. The graph-based arms and C extend further on the plasmid but also into the chromosome through the repeat (1,263 off-target reads). These are development fixtures; no strategy ranking is drawn from them.

## Rounds beyond 15 (existing 26-round A runs; job 181173, `runs/abc/history_181173/beyond_15.tsv`)

| Scenario | Correct flank at round 15 → 26 | Off-target pool reads at 15 → 26 | Verdict |
|---|---|---|---|
| F1, F5, F6 (both A arms) | 7.0–8.1 kb → 12.2–13.3 kb (+5.1–5.2 kb) | unchanged (0, or F6's 777 paralog reads) | **rounds 16–26 still add correct flank**, ~235 bp per side per round, not saturated at 26; no incorrect joins |
| F2 A-graph | 1,374 → 1,374 bp | 1,263 → 2,315 | no gain; the frontier advances into the chromosome through the IS repeat |
| F3, F4 (both A arms) | 0–3 bp | 0 | no gain: the branch at the ARG blocks the final contig (D39), although recruitment advances |

F2 A-scaffold is not informative here: its historical run stopped after 4 rounds under the legacy rule.

Rounds 16–26 cost about as much wall time as rounds 1–15 (55–83 s against 70–79 s on these fixtures). The 5 kb precision falls after round 15 (e.g. F1 1.0 → 0.87) only because the frontier passes 5 kb; reads beyond 20 kb from the ARG stay at 0.

**Implication for the round limit (plan 08 §5).** On fixtures with long unique flanks, 15 rounds truncate extension. Where a repeat is reachable, extra rounds add mostly off-target reads. Whether 15 is enough on real data therefore depends on flank length and on what lies in the flanks. CAMI is the place to measure it, at equal limits for A, B and C.
