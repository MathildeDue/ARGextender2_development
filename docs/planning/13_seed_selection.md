# Seed selection from the unfiltered ARGprofiler mapstat (D52, decided 2026-10-28)

## Design

1. ARGprofiler screens the reads against the complete PanRes (unchanged).
2. ARGextender 2.0 reads the **unfiltered** `<sample>.mapstat` and takes the PanRes v2.1.0 sequences of **every listed gene** as seeds. These are the round-0 targets and the selection database. No identity, coverage or depth threshold is applied.
3. Iterative KMA recruitment and SPAdes assembly run from those seeds and their assembled extensions (schedules A/B/C, D48/D50 unchanged).
4. The final contigs are annotated against the complete PanRes (D34; the default whenever seeds come from a mapstat).

**Implementation:**
- `--mapstat` replaces `--mapstat-filtered`; there is no filtered-seed option.
- ARGprofiler's filtered output is recognised by the columns `mapstatFilters.R` appends, not by its name, and is refused with a clear message.
- Every run writes `<prefix>.seeds.tsv` with the upstream statistics of each seed, recorded for transparency and never used to select:
  - reads, fragments, `readCountAln` and covered positions;
  - coverage, read and consensus identity, mean depth, and the spurious-coverage ratio, computed with the formulas of `mapstatFilters.R`.
- The manifest records the upstream KMA header (version, command, database) under `inputs.seed_source`.
- Tests:
  - every listed gene becomes a seed, including weakly supported ones;
  - filtered files are refused;
  - the statistics formulas;
  - workflow, CLI and the removed option;
  - targets recomputed from a run's seeds at evaluation.

The **filtered-seed results stay as historical benchmarks**: M3 runs, M-sg, the CAMI pilot 182030 and its evaluation, and Perl 182056. They were produced before this change; the commits are recorded in their job headers. The CAMI evaluation now takes the seeds from the runs themselves. With PanRes metadata it recomputes the targets from their clusters. For the 104-seed pilot this reproduces the frozen target labels exactly (2,056/2,056 loci), so the pending evaluation 182031 is unaffected.

## Verification on CAMI sample_4 (read only)

**How the entries are produced.** `kma -ipe R1 R2 -i S -t_db panres -ef -1t1 -nf -vcf -sam -matrix` (KMA 1.4.9, PanRes v2.1.0). Every read goes to one best template (`-1t1`), and every PanRes gene that receives reads gets a row. No `-ID` is set.

| Check | Result |
|---|---|
| rows | 519; all names in PanRes v2.1.0; no duplicates |
| reads in KMA's final alignment (`readCountAln`) | > 0 for all 519 |
| kept by `mapstatFilters.R` | 104 |
| the 415 others fail mainly on | depth ≤ 6× (377), coverage ≤ 90% (231); identity ≤ 90% only for 31 (read) / 30 (consensus) |
| median of the 415 | 17 reads, 87% coverage, 98.8% read identity, 2.9× depth |
| … failing only on depth (coverage and identity > 90%) | 176 |
| types of the 415 | antimicrobial 236, metal 106, biocide 21, none 35, mixed 17 |
| PanRes clusters among the 519 | 453 (41 clusters with more than one listed member) |

**Limitations** (reported, not filtered):
1. **Partial matches:** 74 entries cover less than half of their gene. The full PanRes sequence is still the seed.
2. **Divergent matches:** 31 entries have read identity below 90%. The sample's gene is a homolog of the reference, and with `legacy-match` its context is extended. This is the F6 off-target pattern.
3. **Near-duplicate seeds:** 41 clusters with several listed members (`-1t1` splits reads among close variants). Harmless for recruitment.
4. **Scope:** the whole-PanRes Perl run, of similar scope, gave 573 contigs instead of 122 at about 26% more runtime.
5. **Evaluation:** targets must follow the seeds. On the CAMI truth, the 519 seeds give 1,451 target loci (104 seeds: 427). Only 181 of these are recoverable at ≥ 5×, against 168, in 22 genomes. Most added seeds belong to low-abundance genomes.
6. **Upstream, for awareness:** 3 genes pass all five criteria with the PanRes v2.1.0 lengths but were removed upstream. The filter used `panres_lengths.tsv`, edited on 25 October (a backup exists). This does not affect unfiltered seeding.

## The 519-seed CAMI experiment (prepared, not submitted)

The same design as the 104-seed pilot except the seeds:
- A-graph, A-scaffold, B(3);
- 15 recruitment rounds, `legacy-match` anchors;
- KMA 1.6.18 and SPAdes 3.15.5, the same reads.

C is left out until the 104-seed C run has finished: its pool doubled every round, and 519 seeds would make that worse.

```bash
cd /hpc/projects/2026/unseenbio/ARGprofiler2
j=$(sbatch --parsable --array=0-2 --cpus-per-task=8 --mem=96G --time=24:00:00 slurm/cami_pilot.sbatch 15 sample_4)
# scored against its own targets (the 519 seeds' clusters):
sbatch --dependency=afterany:$j --mem=32G --time=04:00:00 slurm/cami_evaluate.sbatch $j 4 A-graph,A-scaffold,B3-graph own
# and against the 104-seed baseline's targets, for a like-for-like comparison with job 182030:
sbatch --dependency=afterany:$j --mem=32G --time=04:00:00 slurm/cami_evaluate.sbatch $j 4 A-graph,A-scaffold,B3-graph frozen
```

**Expected resources** (the probe and the Perl runs as reference):
- 18–20 GB peak (read handling);
- A-scaffold ≈ 25–35 min (whole-PanRes Perl: 36 min);
- A-graph and B(3) longer than with 104 seeds (40 and 79 min then), probably 1–3 h;
- each evaluation ≤ 2 h.

**Acceptance:**
- 15 rounds per arm, the same 519 seeds in every arm, `<prefix>.seeds.tsv` with 519 rows;
- both evaluations complete.

The results are compared with the 104-seed pilot on:
- correct flank and incorrect joins for the shared (104-seed) targets;
- additional targets recovered;
- off-target recruitment;
- cost.
