# M3 implementation plan: Python core, `compat` profile

2026-10-24, updated 2026-10-25 · Status: **complete** (2026-10-25, `docs/reports/M3_report.md`); formerly active (approved 2026-10-25; parity reference = stopping-corrected comparator with KMA 1.6.18 and SPAdes 3.15.5, P7 decided) · Plan references: `02_development_plan.md` §6, §11, §12 (M3), D2–D45, P7

M3 builds the Python workflow that reproduces the legacy algorithm as **schedule A with legacy targets** (`compat`), on the architecture that schedules B and C (M4) and strain-graph targets (M-sg) will plug into. It ends when `compat` matches the stopping-corrected Perl comparator on the synthetic fixtures.

## 1. What `compat` reproduces and what it deliberately changes

The three changes marked **[D47]** below are **approved intentional improvements** (2026-10-25), not parity differences; parity is assessed on inputs where they do not apply. The Perl singleton-name quirk (a singleton whose name equals a recruited pair's normalised name is also extracted) is deliberately not reproduced.

| Component | Legacy behaviour (`targetAsm.pl`) | `compat` | Why |
|---|---|---|---|
| Recruitment command | `kma -mem_mode -1t1 -mrc 0.25 -ID 50 -na -nc -ef`, index `-m 14`, all reads against the current target | **Same** | The method under study |
| Recruited reads | first token of `.frag.gz` column 7, `sort \| uniq` | **Same set**, via internal mate-specific IDs (D45) mapped back to the original reads | Same reads; D45 adds direct/rescued provenance |
| Mate rescue **[D47]** | name-based extraction; R1 and R2 filtered independently (can desynchronise with odd names) | **Both mates always extracted together**, names normalised (`/1 /2`, Illumina comments), R1/R2 consistency checked at input (D26) | Robustness; the Perl desync is documented by a test, not reproduced |
| Assembly | `spades.py --only-assembler -k 21,33,55,87 --meta -1 -2 [-s]`, from scratch each cycle; `--sc` for single-end | **Same** command and version (3.15.5); single-end deferred (D5) | The method under study |
| Contig selection | `kma -ID 50 -na -nc -a -proxi -0.7` of the scaffolds against the selection database; every scaffold with a hit, its sequence taken from `.frag` column 1, first record per contig | **Same** rule (`TargetExtractor` "scaffolds") | The legacy rule is the A-scaffold reference arm (D40) |
| Selection database | the FASTA given on the command line (in the pipeline: all of PanRes) | parity: the same FASTA; production: seeds from `mapstat.filtered` (D2) | D2 |
| Saturation metric | Σ `readCountAln` (mapstat column 14) | **Same**, computed and logged every round (§8.2) | D20 |
| **Stopping** | intended: stop at the first iteration without improvement or after `iter` loop iterations; **actual: loops forever after a plateau when `iter > 0`** (01 §15) | **The intended rule, as in the stopping-corrected comparator**: stop at the first loop iteration without improvement, at an empty target, or after `iter` loop iterations; the round counter is authoritative, never a sign trick. Plus `fixed-rounds` (D33) and safety limits (D35); `stopped_by` recorded | The legacy loop cannot be a design target; parity is defined against the comparator (P7, revised) |
| Iteration counting | one `runIteration` before the loop (never compared; `$prev_matches` starts at 0), then loop iterations; "Total number of iterations" = loop iterations | **Same counting**, recorded as round 0 + loop rounds | Parity and comparable R |
| Final outputs **[D47]** | `.fasta` selected scaffolds, `.gfa` final graph, `.frag(_raw).gz` selection mappings; in abnormal last iterations files from different iterations (B13) | the four files with the **same formats and meaning** (D4, D34), always from **one** last valid assembly (D17); a run with no valid assembly writes empty outputs and says so | B13 is a defect; the pilot found no B13 case in completed runs |
| Empty singletons **[D47]** | KMA 1.4.9 fails, the run aborts | empty singletons file accepted (KMA 1.6.18 accepts it; validated at input) | M1/M2 finding |
| Provenance | none | per-read history (round, cycle, direct/rescued), counters (§8.2), manifest, checkpoints | D31, §11 |

## 2. Work packages (in order)

1. **Run infrastructure** (`config/`, `runio/`, `tools/`): pydantic config with legacy defaults (D12), run directory, manifest (as the legacy harness, schema 3), `events.jsonl`, `run.log`, subprocess runner with version capture, checkpoint after every round. *Tests:* config validation, manifest fields, resume from a checkpoint.
2. **Input validation and pairs** (`validate_inputs.py`, `recruit/mates.py`): FASTQ/gz detection, R1/R2 count and name consistency, empty singletons, name normalisation, internal mate-specific IDs and the back-mapping (D45, verified in V1 E7). *Tests:* desynced names, `/1 /2`, Illumina, SRA, gzip, empty files.
3. **Recruitment** (`recruit/kma.py`): index + legacy recruitment command, `.frag.gz` parsing, Σ `readCountAln` from the mapstat, direct/rescued classification, history update. *Tests:* on fixture #1 the recruited set equals the Perl run's snapshot (`iter_000/recruit.tmp.target.reads`, mapped back).
4. **Assembler and extractor slots** (`assemble/`, `extract/`): `Assembler` interface + legacy SPAdes; `TargetExtractor` interface + legacy scaffold selection. *Tests:* command lines; selection on stored scaffolds and `.frag.gz` snapshots equals `select.tmp.target.index.fasta`.
5. **Scheduler A and stop rules** (`orchestrator.py`, `stop/`): the loop of plan §6 with schedule A; `legacy-corrected` (above) and `fixed-rounds`; safety limits as hooks (values in M4, P10). *Tests:* the stall/limit/counting cases already used for the comparator (`tests/test_legacy_stopfix.py`) run against the Python rules.
6. **Outputs** (`outputs/`): the four legacy files, D34 annotation run, `rounds.tsv`, `reads_history.tsv.gz`, `arg_hits.tsv`. *Tests:* formats and file set as the legacy outputs.
7. **CLI** (`argextender run …`, `resume`, `validate-inputs`), §11 sketch.

## 3. Acceptance (M3)

- **Parity with the stopping-corrected comparator, both with KMA 1.6.18 and SPAdes 3.15.5, `threads = 1`** (P7, revised), on fixture #1 and the M2 pilot scenarios F2–F5: identical recruited read-ID sets per round, identical selected scaffolds per round, identical stopping round and identical final `.fasta`/`.frag(_raw).gz` content; the `.gfa` identical. Any difference is explained (e.g. mate desync) or fixed.
- Plateau runs (F2–F4) stop at the same round as the comparator; none runs past its limit.
- Kill during a round + resume gives the same result as an uninterrupted run.
- Input-validation tests (desynced names, empty singletons, gzip) pass.
- Unit tests in < 5 minutes; parity tests as a Slurm job.

## 4. Prerequisites and decisions before M3 starts

*Status 2026-10-25: all decided: comparator validated (12/12), P7 decided, the §1 improvements approved (D47), M3 approved.*

1. **Validation of the comparator** (`slurm/m2_stopfix.sbatch` + `m2_stopfix_analysis.sbatch`) reviewed: it must be identical to the vendored script wherever the vendored script terminated, and stop at the plateau where it looped.
2. **Approve P7 as revised**: `compat` parity against the comparator (not the vendored script, which does not terminate after a plateau).
3. **Approve the deliberate differences** in §1 (mate rescue with both mates, empty singletons accepted, outputs from one assembly).
4. M3 approval itself (D18).

## 5. Out of scope for M3

Schedules B and C, read-to-read templates, pool reset and saved pools (M4); strain-graph targets (M-sg); MEGAHIT; single-end mode; safety-limit values (P10, M4); containerisation (M6); any change of the KMA or SPAdes pins.

## 6. Progress (2026-10-25)

| Work package | Status | Where |
|---|---|---|
| 1. Run infrastructure | **Done except checkpoint/resume**: config (legacy defaults), work directory, `events.jsonl`, `tools.log`, `rounds.tsv`, `reads_history.tsv.gz`, `run_manifest.json` (tools with versions and checksums, inputs, host, Slurm job, git commit, resources) | `config.py`, `runio.py`, `orchestrator.py` |
| 2. Inputs and pairs | **Done**: FASTQ/gzip parsing and validation, R1/R2 count and name consistency, empty singletons, internal mate-specific IDs (D45) | `fastq.py` |
| 3. Recruitment | **Done**: legacy KMA index/recruitment, recruited names, Σ readCountAln, direct vs rescued, history | `recruit/kma.py`, `orchestrator.py` |
| 4. Assembler and extractor slots | **Done**: `Assembler` + `LegacySpades` (legacy input choice `--meta`/`--sc`), `TargetExtractor` + `LegacyScaffoldSelection` (matchAsm) | `assemble/spades.py`, `extract/scaffolds.py` |
| 5. Scheduler A and stop rules | **Done**: explicit rounds; `legacy-corrected` and `fixed-rounds`; safety-limit hooks not yet (values are M4) | `orchestrator.py`, `stop.py` |
| 6. Outputs | **Done** for the four legacy files from one round (D17), `rounds.tsv`, read history; `arg_hits.tsv` not yet | `orchestrator.py` |
| 7. CLI | **`argextender run` done**; `resume`, `validate-inputs` not yet | `cli.py` |

Tests (no real tools): parsers reproduce targetAsm.pl's results on real KMA 1.6.18 output (`tests/fixtures/data/kma_1.6.18_F5_round0`); mate rescue equals targetAsm.pl's name-based extraction for `/1 /2`, Illumina and SRA names; commands carry the legacy flags (checked against the Perl source); the workflow with stand-in tools (`tests/test_m3_workflow.py`). Real-tool parity: `slurm/m3_parity.sbatch` (prepared).

### Real-tool parity, F1 and fixture #1 (2026-10-25, job 180826)

Python `compat` vs the stopping-corrected comparator, both KMA 1.6.18 and SPAdes 3.15.5 (the same executables, checked by SHA-256), iter / max rounds 25, threads 1, identical reads and databases (F1: 27-gene fixture DB; fixture #1: 20-gene subset). **Identical in all 26 rounds of both runs**: recruited read sets, KMA mapstat (without date/path headers), target sequences, SPAdes scaffolds and assembly graph, selected contigs, selection `.frag`/`.frag_raw`; the same number of rounds (round 0 + 25 loop rounds, stopped at the limit, as Perl's 25 reported iterations); the four final outputs identical. Mate rescue added 16–31 mates per round on top of 170–2,731 directly recruited reads. Runtime ~130 s (Python) vs ~145 s (Perl), < 45 MB. F2–F5 (`--array=2-5`) pending review.

### Real-tool parity, F2–F5 (2026-10-25, job 180829) and SPAdes-input diagnostic

Python `compat` vs the job-180690 comparator runs (s5: KMA 1.6.18, 27-gene DB), same settings. **Identical in every round and in the four outputs for all four scenarios.** F2 stops at the plateau exactly as the comparator: round 0 + 3 loop rounds, `stopped_by = no_improvement`. F3 (two contexts) and F4 (near-identical alleles) run 25 loop rounds with identical selections in every round, including the five scaffolds KMA 1.6.18 selects around the split ARG and the same reference assignments in the selection `.frag` files; F5 runs 25 loop rounds.

**SPAdes inputs** (`slurm/m3_spades_inputs.py`, now also the last step of `slurm/m3_parity.sbatch`): the FASTQ files the Perl runs passed to SPAdes, rebuilt with the script's own `extractFastqById` (copied verbatim from the comparator at run time) from each round's recorded read list, are **byte-identical** to Python's `pool_1.fq` / `pool_2.fq` / `pool_s.fq` in every round of all six parity runs (F1, fixture #1, F2–F5; 4–26 rounds; up to 2,539 pairs per round). A unit test runs the same Perl sub against Python's pairing for `/1 /2`, Illumina and SRA names.

### Remaining functionality (2026-10-25, second increment)

| Component | Status | Where / tests |
|---|---|---|
| `arg_hits.tsv` (plan §9) | **Done**: one row per (final contig, seed) hit with identity, seed coverage, gene and contig coordinates, strand, 5'/3' truncation, upstream/downstream flank, class (`complete`, `partial-truncated`, `partial-internal`, `low-identity`; 0.90/0.90), best hit per contig. Local gapless hits (k-mer seeded best diagonal trimmed to its seeded stretch), reported down to 80% identity over 100 bp | `arg_hits.py`; `tests/test_m3_features.py` |
| Seeds from `mapstat.filtered` + PanRes (D2) | **Done**: data rows of ARGprofiler's filtered mapstat (format of `mapstatFilters.R`), matched to PanRes by full header or first token; any missing ID stops the run; nothing detected → four empty outputs without running KMA/SPAdes (as the pipeline). Seeds are the round-0 targets and the selection database | `targets.py`, `orchestrator.py` |
| Final annotation (D34) | **Done**: with an annotation database (default: PanRes with `mapstat.filtered`), the final contigs are mapped against it with the legacy selection flags for `.frag(_raw).gz`; with `--targets` (parity) the selection run's files are kept, as in Perl | `orchestrator.py` |
| CLI | **Done**: `run` (`--targets` or `--mapstat-filtered` + `--panres`, `--annotation-db`), `resume --work-dir`, `validate-inputs` (reads, pairing, seeds, tool versions; JSON summary) | `cli.py` |
| Checkpoint / resume | **Done**: `checkpoint.json` written atomically after setup and every completed round: config, tool versions and SHA-256, input and internal-read checksums, source commit, per-round counters, file checksums and provenance, stop state, sessions. `resume` refuses changed config, tools, inputs, internal reads, round files or code (override `--allow-code-change`), discards an interrupted round, rebuilds history and counters, continues. Tested: a run killed in round 2 and resumed gives the same outputs, `arg_hits.tsv`, read history and `rounds.tsv` as an uninterrupted run | `orchestrator.py`; `tests/test_m3_features.py` |

Prepared, not submitted: `slurm/m3_parity.sbatch` tasks 6–13 (F1e errors, F1n Illumina / SRA names, F6 paralogs/homologs, F7 decoys, F8 coverage 5/15/50×; comparator + Python) and task 14 (real-tool resume check on F1: SIGKILL after 45 s, resume, compare with an uninterrupted run; `slurm/m3_resume_compare.py`).

### Remaining parity, resume and annotation checks (2026-10-25, jobs 180838, 180839)

All identical: F1e (errors), F1n Illumina / SRA names, F6, F7, F8 5/15/50× (F8 5× stops at a plateau after 22 loop rounds in both). Real-tool resume on F1 (killed during round 9, resumed): identical outputs, history and rounds. Complete-PanRes annotation in `--mapstat-filtered` mode changes only `.frag(_raw).gz`. **All M3 acceptance criteria met; report `docs/reports/M3_report.md`.** `arg_hits.tsv` now reports at the candidate-hit criterion (≥ 90% / ≥ 100 bp); aligner limitations and the minimap2 proposal: `05_minimap2_validation.md`.

