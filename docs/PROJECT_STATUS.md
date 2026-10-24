# ARGextender 2.0: project status

Updated 2026-10-24. Short overview; details in `planning/02_development_plan.md` (decisions, roadmap), `reports/` (milestone reports) and `hpc/README.md` (how jobs run). Synthetic data only so far; CAMI is handled separately and not used by these jobs.

## Goal in one paragraph

ARGextender recovers the genomic context (flanks) of antimicrobial-resistance genes in metagenomes by alternating KMA read recruitment and SPAdes assembly. ARGextender 2.0 will compare three schedules: assemble after every round (A), every N rounds (B) or only at the end (C), judged first by correct flank recovery and then by cost. The original Perl script (`legacy/human_microbiome/targetAsm.pl`, unchanged) is the baseline.

## Milestones

| Milestone | Status |
|---|---|
| M1 Foundation + legacy harness | **Complete** (2026-10-23, job 179679: 96 tests, all acceptance criteria) |
| V1 KMA with read and short-segment templates | **Complete** (qualified GO / GO) |
| M2 Fixtures, evaluation, baseline characterisation | **In progress**: fixtures, truth, evaluation spec v3 and scoring done; pilot run; stopping-corrected comparator prepared; full arrays on hold |
| M3 Python core (`compat`) | Planned (`planning/04_M3_plan.md`), **not started** |
| M-sg, M4, M5, M6 | Not started |

## Controls used in M2 (synthetic fixtures)

| Label | Script | KMA | Database the script is given | Purpose |
|---|---|---|---|---|
| c1 | vendored | 1.4.9 | 27-gene fixture database (**not** full PanRes) | the historical baseline |
| c2 | vendored | 1.4.9 | `pan_27` only (oracle seed approximation) | detected-reference input; changes recruitment, selection **and** annotation |
| c5 | vendored | 1.6.18 | 27-gene fixture database | effect of the KMA version alone |
| s1 / s2 / s5 | **stopping-corrected comparator** | as c1 / c2 / c5 | as c1 / c2 / c5 | the same runs without the stopping bug (prepared) |

SPAdes 3.15.5, iter = 25, threads = 1 everywhere. Scoring uses the same independent annotation against the 27-gene database for every control. A full-PanRes control comes later.

## Results so far

1. **The original script loops forever after a plateau.** With the pipeline's `iter = 25`, the first iteration in which recruitment does not increase turns the loop counter negative, so the run neither stops on saturation nor at 25 iterations (`planning/01_initial_investigation.md` §15). In the pilot, 7 of 12 runs (F2 in all controls; F3, F4 with KMA 1.4.9) repeated one identical iteration ~1,000 times until their 1-hour limit and wrote no outputs. The upstream ARGprofiler script has the same loop. A one-line corrected comparator (`legacy/corrected/`) is tested; its validation on F2–F5 is prepared.
2. **Flank loss when an ARG has two contexts or a near-identical allele (B4) is confirmed.** SPAdes splits the assembly at the ARG; the legacy selection then keeps the bare gene (KMA 1.4.9) or the gene plus disconnected flank pieces (KMA 1.6.18). Either way the correct ARG flank is 0–3 bp (F3, F4). This supports graph-neighbourhood targets (M-sg).
3. **The KMA version changes behaviour qualitatively**: 1.6.18 also selects scaffolds that overlap the ARG by ~87 bp, so recruitment keeps growing where 1.4.9 stalls.
4. **Single-context runs work**: F5 recovers 6.1 kb upstream and 6.0–7.2 kb downstream at flank precision 1.0 in all controls. Its second ARG (`pan_2`) is assembled everywhere but not annotated in c2, because the gene was not in that run's database.
5. **Empty singletons file**: the baseline fails with KMA 1.4.9 (documented legacy limitation); KMA 1.6.18 accepts it.
6. Cost: a terminating run takes ~2 minutes and < 50 MB on these fixtures.

## Ongoing / prepared (not submitted)

- `slurm/m2_stopfix.sbatch` (12 tasks) + `slurm/m2_stopfix_analysis.sbatch`: validate the corrected comparator against the pilot runs, iteration by iteration, and score everything.
- Full M2 arrays (13 scenarios × c1, c2, c5) on hold until the comparator validation is reviewed; then decide whether they run with the vendored script, the comparator, or both.

## Next three actions

1. Run and review the comparator validation (needs approval to submit).
2. Decide the M2 full-array design (vendored vs corrected script; full-PanRes control) and run it.
3. Approve the M3 plan decisions (parity against the comparator, deliberate differences) and start M3.
