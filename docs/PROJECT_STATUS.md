# ARGextender 2.0: project status

Updated 2026-10-25. Short overview; details in `planning/02_development_plan.md` (decisions, roadmap), `reports/` (milestone reports; latest results in `reports/M2_progress.md`) and `hpc/README.md` (how jobs run). Synthetic data only so far; CAMI is handled separately and not used by these jobs.

## Goal in one paragraph

ARGextender recovers the genomic context (flanks) of antimicrobial-resistance genes in metagenomes by alternating KMA read recruitment and SPAdes assembly. ARGextender 2.0 will compare three schedules: assemble after every round (A), every N rounds (B) or only at the end (C), judged first by correct flank recovery and then by cost. The original Perl script (`legacy/human_microbiome/targetAsm.pl`, unchanged) is the baseline.

## Milestones

| Milestone | Status |
|---|---|
| M1 Foundation + legacy harness | **Complete** (2026-10-23, job 179679: 96 tests, all acceptance criteria) |
| V1 KMA with read and short-segment templates | **Complete** (qualified GO / GO) |
| M2 Fixtures, evaluation, baseline characterisation | **Partly complete, rest deferred**: fixtures, truth, evaluation spec v3, scoring, pilot and the **stopping-corrected comparator validation** (12/12) done; full arrays deferred while M3 runs |
| M3 Python core (`compat`) | **Active** (started 2026-10-25, `planning/04_M3_plan.md`); parity with the corrected comparator (KMA 1.6.18, SPAdes 3.15.5) confirmed on F1, fixture #1 and F2–F5 |
| M-sg, M4, M5, M6 | Not started |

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

## Ongoing

- **M3**: the Python `compat` workflow (schedule A with legacy scaffold targets) runs end to end (`argextender run`): input validation, KMA recruitment with internal mate IDs and mate rescue, explicit rounds and the corrected stop rule, SPAdes 3.15.5, legacy scaffold selection, the four outputs, manifest and logs. Unit-tested with real KMA output and stand-in tools; **real-tool parity on F1, fixture #1 and F2–F5: identical to the corrected comparator in every round and in the four outputs** (jobs 180826, 180829), including F2's plateau stop, the split-ARG cases F3/F4, and byte-identical FASTQ inputs to SPAdes. Three intentional improvements over the Perl script are approved (plan D47). Since then: `arg_hits.tsv`, seeds from `mapstat.filtered` + PanRes (D2) with the D34 final annotation, `validate-inputs` / `resume` commands, and checkpoint/resume (a resumed run gives the same outputs; tested with stand-in tools). Not yet: safety limits (M4), parity on the remaining scenarios and the real-tool resume check (prepared: `m3_parity.sbatch` tasks 6–14).
- Deferred: full M2 arrays (13 scenarios; vendored vs corrected; full-PanRes control).

## Next three actions

1. M3: run the remaining parity scenarios and the real-tool resume check (`sbatch --array=6-14 slurm/m3_parity.sbatch`, needs approval).
2. M3: decisions on the open points (arg_hits reporting floor; mapstat-mode parity) and the M3 report.
3. Later: the full M2 arrays and full-PanRes control, then M-sg.
