# M3 report: Python core, `compat` profile

2026-10-25 · Plan references: `docs/planning/02_development_plan.md` §12 (M3), P7, D2, D34, D47; `docs/planning/04_M3_plan.md`

**Result: M3 complete** (approved by the user 2026-10-25): every acceptance criterion is met (M3 plan §3). Python `compat` (schedule A, legacy scaffold targets) is identical to the stopping-corrected Perl comparator, both on KMA 1.6.18 and SPAdes 3.15.5, in every round and in the four outputs, on all 14 synthetic scenarios tested. Synthetic data only.

## What was built

| Component | Module |
|---|---|
| Input validation (FASTQ/gzip, R1/R2 counts and mate names, empty singletons) and internal mate-specific read IDs (D45) | `fastq.py` |
| Seeds from a FASTA (`--targets`, Perl-equivalent) or from ARGprofiler's `mapstat.filtered` + PanRes (D2) | `targets.py` |
| KMA recruitment and selection with the legacy flags; recruited names, Σ readCountAln, matchAsm | `recruit/kma.py` |
| Mate rescue by validated record position (D47); direct/rescued counters; read history | `orchestrator.py` |
| `Assembler` slot with the legacy SPAdes 3.15.5 call; `TargetExtractor` slot with the legacy scaffold selection | `assemble/spades.py`, `extract/scaffolds.py` |
| Explicit round accounting; `legacy-corrected` and `fixed-rounds` stop rules | `stop.py` |
| The four outputs from one round (D47); final annotation against complete PanRes in `--mapstat-filtered` mode (D34); `arg_hits.tsv`; `rounds.tsv`, `reads_history.tsv.gz`, `events.jsonl`, `tools.log`, `run_manifest.json` | `orchestrator.py`, `arg_hits.py`, `runio.py` |
| Checkpoint after every round and verified resume | `orchestrator.py` |
| CLI: `run`, `resume`, `validate-inputs` | `cli.py` |

## Real-tool parity (jobs 180826, 180829, 180838, 180839)

Compared per round: recruited read set, KMA mapstat, round targets, SPAdes scaffolds and assembly graph, selected contigs, selection `.frag`/`.frag_raw`; then the number of rounds, the stopping round, the four final outputs, and the FASTQ files given to SPAdes (the Perl side rebuilt with the script's own `extractFastqById`).

| Scenario | Rounds (Perl / Python) | Stop | Result |
|---|---|---|---|
| F1 single context | 26 / 26 | limit | identical |
| fixture #1 (20-gene DB) | 26 / 26 | limit | identical |
| F2 IS-flanked plasmid | 4 / 4 | **plateau** | identical |
| F3 two contexts | 26 / 26 | limit | identical (split ARG; same five scaffolds selected) |
| F4 near-identical alleles | 26 / 26 | limit | identical (same allele assignments) |
| F5 adjacent ARG | 26 / 26 | limit | identical |
| F1e 0.5% sequencing errors | 26 / 26 | limit | identical |
| F1n Illumina-comment names | 26 / 26 | limit | identical |
| F1n SRA names (mates share a name) | 26 / 26 | limit | identical |
| F6 homologs and paralogs | 26 / 26 | limit | identical |
| F7 decoys | 26 / 26 | limit | identical |
| F8 coverage 5× | 23 / 23 | **plateau** | identical |
| F8 coverage 15× | 26 / 26 | limit | identical |
| F8 coverage 50× | 26 / 26 | limit | identical |

SPAdes inputs were byte-identical in every round of every scenario. Run times: Python 110–189 s, Perl 100–200 s per run (1 thread, < 50 MB).

**Resume (task 14, job 180838):** a real run on F1 was killed by `timeout -s KILL` after 45 s, during round 9 (9 rounds completed); `argextender resume` discarded the partial round, redid it and finished all 26 rounds. The four outputs, `arg_hits.tsv`, the read history and `rounds.tsv` (without timings) are identical to an uninterrupted run; the manifest records both sessions. **Test correction:** the Slurm task reported failure, but not because of the resume. The acceptance script (`slurm/m3_resume_compare.py`) required the killed session's exit code to be 137, while GNU `timeout -s KILL` reports 124 when it has killed the command; that was the only check that failed (all output comparisons passed). The script now accepts 124 or 137 (commit `899e3f0`). It was re-applied, without rerunning the job, to the same outputs, and passes; the run records independently confirm the kill: session 1 completed 9 rounds and never reached `done`, `round_009` was discarded on resume, and the manifest lists two sessions of job 180838.

**Complete-PanRes annotation (task 15, job 180839; D34):** on F5, (a) the corrected comparator with the `pan_27`-only database, (b) Python `--targets pan_27`-only and (c) Python `--mapstat-filtered` (synthetic oracle detection of `pan_27`) + `--panres` 27-gene DB. (a) and (b) are identical. (b) and (c) are identical in every round, in the stopping round, `.fasta`, `.gfa`, `arg_hits.tsv` and the read history; **only `.frag.gz` and `.frag_raw.gz` differ**, as intended: (b) annotates `pan_27` only, (c) also the adjacent `pan_2`.

## Unit tests

181 tests pass, 5 skipped (the M1 SPAdes integration tests, run in their own Slurm job), in ~50 s. They cover: parsers on real KMA 1.6.18 output; mate rescue against the Perl script's own `extractFastqById` for three naming styles; legacy flags against the Perl source; stop rules, including the comparator's counting cases; the workflow with stand-in tools; `arg_hits.tsv` classes; seeds and D34 annotation; checkpoint/resume equivalence and refusals; the CLI.

## Intentional differences from targetAsm.pl (approved, D47)

1. Mates are paired by validated record position; out-of-sync R1/R2 are rejected.
2. An empty singletons file is accepted.
3. The four outputs always come from one round, recorded as `outputs_from_round`.

The Perl quirk of also extracting a singleton whose name equals a recruited pair's normalised name is not reproduced. None of these applied to the parity scenarios.

## Limitations

- **`arg_hits.tsv` uses a gapless aligner (synthetic testing only).** Indels inside genes, second copies of a gene on one contig, and identity outside the seeded stretch are not handled. Hits are reported at the candidate-hit criterion (≥ 90% identity over ≥ 100 bp); the plan's `low-identity` class therefore does not occur. An indel-aware, pinned aligner (minimap2 the primary candidate) is to be validated before CAMI evaluation: proposal in `docs/planning/05_minimap2_validation.md`.
- Parity was shown on synthetic fixtures with clean, consistently named reads, one KMA/SPAdes build, 1 thread and the 20- and 27-gene databases; not on real data, full PanRes or multi-threaded runs.
- Safety limits (D35) are M4. Single-end input is not supported (D5). Only the `compat` profile and schedule A exist; strain-graph targets and schedules B/C are later milestones.
- The `--mapstat-filtered` input was tested with a synthetic file in the pipeline's format, not with a real ARGprofiler output.
