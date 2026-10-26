# M-sg integration experiment: graph targets vs scaffold targets

2026-10-26 · Jobs 181007 (18 runs) and 181026 (analysis; 181008 failed, see below) · Plan D48, `docs/planning/06_Msg_plan.md` · Synthetic fixtures F1–F6 only

**Design.** Schedule A, KMA 1.6.18 and SPAdes 3.15.5 from `argextender-dev`, `legacy-corrected` stop, max 25 loop rounds, 1 thread, 27-gene fixture database, the same reads. Arms: **scaffold-only** (the M3 controls, jobs 180826/180829/180838, not rerun), **strain-graph whole component** (D48 default), **strain-graph one-link**, **final-graph whole component**. The analysis verified for every run that config, tool executables and input checksums equal the control's: **24 of 24 runs present, 0 problems**. All 18 new runs completed (56 s to 3 min 19 s, 43–55 MB peak).

**Analysis job.** The first analysis job (181008) failed on reading the M3 controls' older manifest layout. That exposed a manifest bug: in the M3/M-sg run manifests the singletons *count* overwrote the singletons *file record* (`inputs.singletons`); provenance only, the runs and checkpoints were unaffected. Fixed (commit `7d94c1c`: file records now under `inputs.files`; the analysis reads all layouts and recomputes a missing checksum from the configured file). The analysis was rerun as job 181026. Every expected run now has a row in `summary.tsv`, marked `MISSING`/`FAILED` if incomplete.

## Results (`runs/msg/analysis_181007/`)

| Scenario | Effect of graph targets |
|---|---|
| F1, F3, F5 | **none**: recruited reads, precision/recall, final contigs identical in all four arms |
| F4 | targets +349 bp (the strain graph's allele bubble), recruited reads and final contigs identical |
| F2 (IS-flanked plasmid) | **differs by arm** (below) |
| F6 (homologs, paralogs) | **all three graph arms identical to each other, and worse than scaffolds** (below) |

**F2**, reads in the last round's assembly pool by true origin:

| Arm | Rounds (stop) | Targets | Reads | ARG + ≤ 5 kb | 5–20 kb flank | chromosome (off-target) | IS copy (off-target) | Final correct flank |
|---|---|---|---|---|---|---|---|---|
| scaffolds | 4 (plateau) | 2.1 kb | 1,348 | 100% | – | – | – | 1,200 bp |
| strain-graph component | 26 (limit) | 24.1 kb | 11,048 | 60% | 19% | **18%** | 3% | 1,374 bp |
| strain-graph one-link | 9 (plateau) | 3.6 kb | 3,204 | 90% | – | 0.4% | 9% | 1,200 bp |
| final-graph component | 26 (limit) | 13.4 kb | 8,851 | 75% | 22% | 0.1% | 3% | 1,200 bp |

The whole strain-graph component extended through the IS repeat, which also occurs on the chromosome, into the chromosome: target growth 4–56% per round to 24 kb, an end degree of 3, link distance 3 and a repeat suspect from round ~10 (all recorded by the monitoring). Genuine gain: 2,118 reads of plasmid flank 5–20 kb from the ARG and +174 bp correct flank in the final contig; no incorrect join.

**F6.** In all graph arms 42% of the final pool (2,486 reads) came from the chromosome carrying the 90% non-target homolog of `pan_27`, against 2 reads with scaffold targets; paralog-region reads were unchanged (581 vs 582). Cause: KMA-based ARG-segment detection accepted the homolog's segment (a 387 bp local window at 91.7% identity to `pan_27`) as an ARG segment from round 0, and the homolog's context was then extended for 25 rounds. The scaffold control's KMA selection (default scoring) rejected it. The traversal policy plays no part (the homolog's component is one segment, so component = one-link = final graph). Final contigs and flank scores were unaffected.

**Strain vs final graph.** Identical targets except F4 (bubble, no effect) and F2, where the final graph's component grew half as much and stayed almost entirely on the plasmid.

**Correct ARG flank and false joins.** No arm produced an incorrect join or lowered flank precision (1.0 wherever scored); correct flank is unchanged except F2 strain-graph component (+174 bp). F3/F4 flank loss is unchanged in every arm, as expected (D39; branch at the ARG).

**Cost.** Graph arms +15–30 s per 26-round run (the KMA segment alignment); F2 strain-graph component 197 s against 20 s because it ran 26 rounds instead of 4. Peak memory 43–55 MB everywhere.

## Conclusions

1. **Whole component vs one-link:** a measurable difference only in F2, where the whole component extends further (more far flank, +174 bp correct flank) but also recruits through a repeat into an unrelated replicon. Elsewhere identical.
2. **The largest off-target effect comes from ARG-segment detection, not from the traversal policy:** the local-window criterion (≥ 90% over ≥ 100 bp) lets a divergent homolog qualify.
3. Final outputs were never harmed on these fixtures (selection of the final scaffolds is unchanged); the costs are off-target recruitment and runtime.
