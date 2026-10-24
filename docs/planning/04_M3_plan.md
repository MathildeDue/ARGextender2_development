# M3 implementation plan: Python core, `compat` profile

2026-10-24 · Status: **plan only, not started** (M3 needs explicit approval, D18) · Plan references: `02_development_plan.md` §6, §11, §12 (M3), D2–D45, P7

M3 builds the Python workflow that reproduces the legacy algorithm as **schedule A with legacy targets** (`compat`), on the architecture that schedules B and C (M4) and strain-graph targets (M-sg) will plug into. It ends when `compat` matches the stopping-corrected Perl comparator on the synthetic fixtures.

## 1. What `compat` reproduces and what it deliberately changes

| Component | Legacy behaviour (`targetAsm.pl`) | `compat` | Why |
|---|---|---|---|
| Recruitment command | `kma -mem_mode -1t1 -mrc 0.25 -ID 50 -na -nc -ef`, index `-m 14`, all reads against the current target | **Same** | The method under study |
| Recruited reads | first token of `.frag.gz` column 7, `sort \| uniq` | **Same set**, via internal mate-specific IDs (D45) mapped back to the original reads | Same reads; D45 adds direct/rescued provenance |
| Mate rescue | name-based extraction; R1 and R2 filtered independently (can desynchronise with odd names) | **Both mates always extracted together**, names normalised (`/1 /2`, Illumina comments), R1/R2 consistency checked at input (D26) | Robustness; the Perl desync is documented by a test, not reproduced |
| Assembly | `spades.py --only-assembler -k 21,33,55,87 --meta -1 -2 [-s]`, from scratch each cycle; `--sc` for single-end | **Same** command and version (3.15.5); single-end deferred (D5) | The method under study |
| Contig selection | `kma -ID 50 -na -nc -a -proxi -0.7` of the scaffolds against the selection database; every scaffold with a hit, its sequence taken from `.frag` column 1, first record per contig | **Same** rule (`TargetExtractor` "scaffolds") | The legacy rule is the A-scaffold reference arm (D40) |
| Selection database | the FASTA given on the command line (in the pipeline: all of PanRes) | parity: the same FASTA; production: seeds from `mapstat.filtered` (D2) | D2 |
| Saturation metric | Σ `readCountAln` (mapstat column 14) | **Same**, computed and logged every round (§8.2) | D20 |
| **Stopping** | intended: stop at the first iteration without improvement or after `iter` loop iterations; **actual: loops forever after a plateau when `iter > 0`** (01 §15) | **The intended rule, as in the stopping-corrected comparator**: stop at the first loop iteration without improvement, at an empty target, or after `iter` loop iterations; the round counter is authoritative, never a sign trick. Plus `fixed-rounds` (D33) and safety limits (D35); `stopped_by` recorded | The legacy loop cannot be a design target; parity is defined against the comparator (P7, revised) |
| Iteration counting | one `runIteration` before the loop (never compared; `$prev_matches` starts at 0), then loop iterations; "Total number of iterations" = loop iterations | **Same counting**, recorded as round 0 + loop rounds | Parity and comparable R |
| Final outputs | `.fasta` selected scaffolds, `.gfa` final graph, `.frag(_raw).gz` selection mappings; in abnormal last iterations files from different iterations (B13) | the four files with the **same formats and meaning** (D4, D34), always from **one** last valid assembly (D17); a run with no valid assembly writes empty outputs and says so | B13 is a defect; the pilot found no B13 case in completed runs |
| Empty singletons | KMA 1.4.9 fails, the run aborts | empty singletons file accepted (KMA 1.6.18 accepts it; validated at input) | M1/M2 finding |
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

1. **Validation of the comparator** (`slurm/m2_stopfix.sbatch` + `m2_stopfix_analysis.sbatch`) reviewed: it must be identical to the vendored script wherever the vendored script terminated, and stop at the plateau where it looped.
2. **Approve P7 as revised**: `compat` parity against the comparator (not the vendored script, which does not terminate after a plateau).
3. **Approve the deliberate differences** in §1 (mate rescue with both mates, empty singletons accepted, outputs from one assembly).
4. M3 approval itself (D18).

## 5. Out of scope for M3

Schedules B and C, read-to-read templates, pool reset and saved pools (M4); strain-graph targets (M-sg); MEGAHIT; single-end mode; safety-limit values (P10, M4); containerisation (M6); any change of the KMA or SPAdes pins.
