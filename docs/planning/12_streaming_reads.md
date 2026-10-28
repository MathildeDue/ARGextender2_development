# Streaming read handling (decided 2026-10-28; implement after the CAMI pilot evaluation)

**Why.** The Python workflow loads all input reads into memory (`fastq.load_reads`). On CAMI sample_4 (16.6 M read pairs) that is ≈ 18 GB of the 18–19 GB peak of every strategy (jobs 182013, 182030), plus ≈ 4.5 min of start-up. Memory therefore grows with sample size, which matters for larger samples and for many samples in parallel. The original Perl script never holds the reads. KMA reads the files, and each round `extractFastqById` keeps only the recruited names and streams the FASTQ files to write the pool.

**Decision.** Adopt the Perl approach while keeping the Python safeguards (D26 robust pairs, D45 internal mate IDs, D47 pairing by record position).

1. **One streaming pass at the start.** Read R1 and R2 together record by record: validate counts and mate names as now, write the internal renamed copies for KMA as now, and keep only the record count (and the singletons' count).
2. **Pools by streaming.** Each round's pool is already a set of record positions (pairs, singletons). The pool FASTQs are written by one sequential pass over the input files, keeping the records whose position is in the set. This is `extractFastqById` keyed on position instead of name, so R1 and R2 cannot desynchronise.
3. **The same pass supplies:**
   - the original names of newly recruited reads (history, `recruited_reads.txt`);
   - the pool read templates of schedules B and C.
4. **Resume:** unchanged. Checkpoints hold positions and history, not reads.

**Expected effect.**
- Memory: ≈ 18 GB → ≈ 1–2 GB, plus the tools.
- Start-up: ≈ 4.5 → ≈ 3 min.
- Per round: one sequential read of the inputs (≈ 10 GB for sample_4), measured against the Perl run (job 182056), which rescans the reads every round.
- An index of record offsets (≈ 270 MB) for direct seeks is a later option if rescans dominate.

**Acceptance.**
- All existing tests pass, including Perl parity, resume, schedules B/C and the evaluation tests.
- New tests check that the streamed pools, names and templates equal the in-memory ones on the fixtures, including desynchronised or invalid inputs (the same errors as now).
- A CAMI A-scaffold run of sample_4 reproduces job 182030 byte for byte: every round's pool and recruited reads, and the four final outputs. Peak memory, start-up and per-round time are recorded against 182030 and Perl 182056.

**Not changed:** recruitment, assembly, selection, targets, outputs, and any result of the A/B/C comparison (every strategy carries the same memory cost today).

## Implementation (2026-10-28; commit 2e5dd9d and later)

`argextender/readstore.py` defines two stores behind one interface. The workflow only asks a store for counts, original names, pool FASTQs and B/C read templates.

- **`memory`**: the M3 implementation, kept for comparison, and the default until the real-data validation passes.
- **`stream`**: holds only the file paths and the counts.
  - One pass at the start validates R1/R2 exactly as before (same errors) and writes the internal copies for KMA (D45).
  - Per round, one sequential pass over the original files writes the pool FASTQs (original records, record order) and returns the original names of new reads. Names already in the history are not looked up again.
  - A pass stops after the highest wanted record, and unwanted records are only stepped over (≈ 1 M pairs/s here, ≈ 18 s per full pass on sample_4).
  - Resume reopens the store from the checkpoint's counts; the inputs are verified by checksum as before.
  - `validate-inputs` also streams.

**What is not copied.** The input FASTQs are only read. The internal renamed copies (D45) remain: KMA's output must identify the exact record and mate whatever the naming style, and a name-to-record index would cost the memory being saved. Per-round pool FASTQs are the assembler's input. Both were already written by the in-memory store, so streaming adds no file.

**Deterministic tests (`tests/test_readstore.py`, 14 tests; full suite 290 passed, 5 skipped):**
- identical internal copies, names, pool FASTQs and templates for random subsets, with `/1 /2`, Illumina-comment and SRA names, plain and gzip;
- identical errors for out-of-step, uneven and empty-singleton inputs;
- byte-identical round files and outputs for A-scaffold, A-graph, B(3) and C with both stores;
- streamed runs resume to identical results;
- the comparison script detects a planted difference.

## Real-data validation (prepared; needs approval)

Pilot 182030 (in-memory, 104 seeds) is rerun with `--read-store stream` and exactly its inputs:
- its seeds as `--targets`, with the complete PanRes as annotation database;
- the same reads and tools;
- 15 rounds and `legacy-match` anchors.

Rounds are deterministic, so every file must be byte-identical.

```bash
j=$(sbatch --parsable --array=0-3 slurm/cami_stream_validate.sbatch 182030)   # A-scaffold, A-graph, B(3), C (6 rounds)
sbatch --dependency=afterany:$j slurm/stream_compare.sbatch $j 182030
```

- **Resources:** each task 8 CPU, 32 GB (instead of 96), 6 h. The comparison: 1 CPU, 8 GB, 1 h.
- **C:** its 15 rounds are not repeated (the pilot's C is still running after > 3.5 h). Its first 5 rounds are compared, and its later rounds are covered by the deterministic tests.

**Acceptance:**
- every compared file is identical: seeds, internal copies, and every round's targets, recruited names, pools, selections, next targets and history; the final outputs of A-scaffold, A-graph and B(3);
- peak memory, runtime and disk are tabulated against 182030 (in memory: 18.1–18.9 GB; 22, 40 and 79 min) and against Perl 182056 (0.46 GB, 29 min).

Any difference is investigated before anything else proceeds. If the validation passes, `stream` becomes the default.

## Five CAMI samples (prepared; after the validation; needs approval)

**Design:**
- samples 0, 2, 3, 4, 6;
- seeds = every gene of each sample's unfiltered `mapstat` (D52; 520 / 457 / 457 / 519 / 580 genes);
- `--read-store stream`;
- the same validated commit, settings and 15 recruitment rounds for every sample;
- arms A-graph, A-scaffold, B(3).

C is decided after the running 104-seed C finishes: its pool doubled every round, and its cost would dominate the experiment. The 104-seed pilot (182030, evaluation 182031) and the Perl runs stay as baselines.

1. **Truth for samples 0, 2, 3, 6** (sample_4 exists). Each sample needs preparation, ARG annotation and validation:
   ```bash
   for n in 0 2 3 6; do
     p=$(sbatch --parsable slurm/cami_truth_prepare.sbatch $n)
     a=$(sbatch --parsable --dependency=afterok:$p slurm/cami_truth_annotate.sbatch $n)
     sbatch --dependency=afterok:$a slurm/cami_validate.sbatch $n
   done
   ```
   Resources: 1 CPU / 8 GB / 2 h, then 8 / 32 GB / 3 h, then 8 / 32 GB / 2 h. Each validation must pass as sample_4's did before that sample is scored.
2. **Runs:** one array per sample. Memory is set from the validation's measured peak (expected ≤ 8 GB; requested 32 GB until measured).
   ```bash
   for n in 0 2 3 4 6; do
     j=$(sbatch --parsable --array=0-2 --cpus-per-task=8 --mem=32G --time=24:00:00 slurm/cami_pilot.sbatch 15 sample_$n stream)
     sbatch --dependency=afterany:$j --mem=32G --time=04:00:00 slurm/cami_evaluate.sbatch $j $n A-graph,A-scaffold,B3-graph own
   done
   ```
   15 runs and 5 evaluations; the evaluation of samples 0/2/3/6 also waits for that sample's truth validation.
3. **Storage:** ≈ 12–15 GB per run (internal copies + round files) ≈ 200 GB, plus ≈ 1–2 GB per truth directory. 349 TB are free.

**Acceptance per sample:**
- 15 rounds in every arm, the same seeds in every arm, `<prefix>.seeds.tsv` complete;
- the evaluation completes with the validated scorer.

The same commit is recorded in every job header.

## Implementation (2026-10-28, commit 2e5dd9d; `read_store`, default `memory` until validated)

- `argextender/readstore.py`:
  - `MemoryStore` is the M3 implementation, unchanged in behaviour.
  - `StreamStore` holds only file paths and counts. At the start, one pass validates R1/R2 exactly as before and writes the internal copies. Per round, one sequential pass over the original files writes the pool FASTQs (original records, record order) and returns the original names of new reads. The pass stops after the highest wanted record, and unwanted records are stepped over without parsing (≈ 1 M pairs/s).
  - B/C templates are streamed the same way.
- Read names already in the run's history are taken from it, so B/C rounds only scan for genuinely new reads.
- Resume reopens the store from the checkpoint's counts; inputs are verified by checksum, as before.
- `validate-inputs` streams too.
- **Copies:** the internal renamed copies remain; they are needed for mate-specific KMA identifiers (D45). No other copy of the inputs is made, and pools are written as before because SPAdes needs them.

**Tests** (`tests/test_readstore.py`, full suite 290 passed, 5 skipped):
- identical internal copies, names, pool FASTQs and templates for random subsets, with `/1 /2`, Illumina and SRA names, plain and gzip;
- identical errors for out-of-step, uneven and record-less inputs;
- byte-identical round files and outputs for A-scaffold, A-graph, B(3) and C with both stores;
- streamed runs resume to identical results;
- the comparison script detects a single changed byte.

## Real-data validation (prepared, not submitted)

The pilot's arms on sample_4 with `--read-store stream` and exactly the pilot's inputs:
- the 104 pilot seeds as `--targets`, with the complete PanRes as annotation database (what the pilot used);
- the same reads, tools and 15 rounds;
- C over 6 rounds; its rounds 1–5 must equal the pilot's C.

```bash
j=$(sbatch --parsable --array=0-3 slurm/cami_stream_validate.sbatch 182030)   # 4 x (8 CPU, 32 GB, 6 h)
sbatch --dependency=afterany:$j slurm/stream_compare.sbatch $j 182030           # 1 CPU, 8 GB, 1 h
```

**Acceptance:**
- every compared file is byte-identical to the in-memory pilot: rounds, pools, history, internal copies and seeds, and final outputs for A-scaffold, A-graph and B(3); C's rounds 1–5;
- peak memory, runtime and disk are tabulated against 182030 (A-scaffold memory: 18.1 GB, 22.5 min) and Perl 182056 (0.46 GB, 29 min).

Expected: ≈ 1–4 GB peak (SPAdes on the round pool), and ≈ 18 s more per round than in memory.

## Five-sample A/B/C experiment (after the validation; prepared, not submitted)

The same validated commit, settings and 15 rounds for every sample:
- unfiltered-`mapstat` seeds (D52): sample_0 520, sample_2 457, sample_3 457, sample_4 519, sample_6 580;
- `--read-store stream`;
- A-graph, A-scaffold and B(3); C pending the outcome of the 104-seed C run.

The 104-seed pilot (182030) and its evaluation stay as the baseline.

1. **Ground truth for samples 0, 2, 3, 6** (as for sample_4; CAMI raw data read only):
   ```bash
   for n in 0 2 3 6; do
     p=$(sbatch --parsable slurm/cami_truth_prepare.sbatch $n)                          # 1 CPU, 8 GB, 2 h
     a=$(sbatch --parsable --dependency=afterok:$p slurm/cami_truth_annotate.sbatch $n)   # 8 CPU, 32 GB, 3 h
     sbatch --dependency=afterok:$a slurm/cami_validate.sbatch $n                        # 8 CPU, 32 GB, 2 h
   done
   ```
2. **Runs** (5 arrays × 3 tasks; memory request set from the validation's peak, here assuming ≤ 16 GB):
   ```bash
   for n in 0 2 3 4 6; do
     j=$(sbatch --parsable --array=0-2 --cpus-per-task=8 --mem=16G --time=24:00:00 slurm/cami_pilot.sbatch 15 sample_$n stream)
     sbatch --dependency=afterany:$j --mem=32G --time=04:00:00 slurm/cami_evaluate.sbatch $j $n A-graph,A-scaffold,B3-graph own
   done
   ```

**Cost estimate** (from sample_4 and the probe):
- runs ≈ 25 min (A-scaffold) to 1.5–3 h (B(3)) each;
- ≈ 7–10 GB disk per run, so ≈ 150 GB for the 15 runs;
- truth builds ≈ 15 min each.

## Revised real-data validation (2026-10-28, submitted with approval)

Minimal, with the chosen design. A-scaffold on sample_4 with the **519 unfiltered-`mapstat` seeds** (D52), identical inputs and settings, once in memory and once streaming:
- jobs **182096** (memory) and **182097** (stream): `cami_pilot.sbatch 15 sample_4 {memory|stream}`, array task 1, 8 CPU, 32 GB, 6 h;
- comparison **182098** (`stream_compare.sbatch`).

The comparison checks, byte for byte:
- every round's recruited reads, pool FASTQs (the SPAdes inputs), targets and history;
- the internal copies and seeds;
- the final outputs (contigs, graph, `.frag`);
- peak memory, runtime and disk for both runs.

The earlier pilot-replay validation (104 seeds) was dropped.

## Five-sample benchmark (prepared; submitted only after the validation passes)

A-scaffold, A-graph and B(3) on sample_0, 2, 3, 4 and 6:
- unfiltered `mapstat` seeds, streaming, 15 rounds, `legacy-match`;
- one validated commit;
- `slurm/cami_benchmark.sbatch`: 15 tasks, **at most 5 running at once** (`%5`).

Resources per task:
- 8 CPU, 24 h;
- memory 32 GB as requested now, to be lowered to the validated streaming peak plus headroom (expected 8–16 GB);
- ≈ 7–12 GB disk per run, ≈ 150 GB in total.

```bash
cd /hpc/projects/2026/unseenbio/ARGprofiler2
# 1. ground truth for samples 0, 2, 3, 6 (sample_4 exists): extract, place ARGs, validate the scorer
for n in 0 2 3 6; do
  p=$(sbatch --parsable slurm/cami_truth_prepare.sbatch $n)                                  # 1 CPU, 8 GB, 2 h
  a=$(sbatch --parsable --dependency=afterok:$p slurm/cami_truth_annotate.sbatch $n); eval "A$n=$a"   # 8 CPU, 32 GB, 3 h
  sbatch --dependency=afterok:$a slurm/cami_validate.sbatch $n                               # 8 CPU, 32 GB, 2 h
done
# 2. the 15 runs, at most 5 at a time
j=$(sbatch --parsable --array=0-14%5 slurm/cami_benchmark.sbatch)
# 3. one evaluation per sample (own targets = the sample's seed clusters), after all runs and its truth
for n in 0 2 3 4 6; do
  dep=afterany:$j; [[ $n != 4 ]] && dep=$dep,afterok:$(eval echo \$A$n)
  sbatch --dependency=$dep --mem=32G --time=04:00:00 slurm/cami_evaluate.sbatch bench_$j $n A-scaffold,A-graph,B3-graph own
done
```

## Validation result (jobs 182096, 182097, comparison 182117; 2026-10-28) and decision D53

A-scaffold on sample_4 with the 519 unfiltered-`mapstat` seeds, in memory and streaming, otherwise identical:

| | memory | stream |
|---|---|---|
| peak memory (job) | 18.1 GB | **0.52 GB** (Perl 182056: 0.46 GB) |
| runtime | 33.8 min | 37.8 min (+12%; 90 → 111 s per round) |
| disk | 11.3 GB | 11.3 GB |

**Byte-identical in all 15 rounds:**
- internal read copies;
- recruited read names;
- pool FASTQs (the SPAdes inputs);
- SPAdes scaffolds;
- read history;
- final graph and targets table.

48 files differ **only in record order**: each round's selected scaffolds and the next targets, the final contigs, and `.frag`/`.frag_raw`. All 48 are identical as sets. The order comes from the multi-threaded KMA scaffold selection (`-t 8`; `matchAsm` keeps KMA's output order), as in the Perl script. It is unrelated to the read store, and it did not change recruitment: the recruited reads are identical in every round.

**Decision D53 (user, 2026-10-28):**
- streaming is the default read store (`memory` kept for comparison);
- KMA stays multi-threaded as in targetAsm.pl;
- order-only differences in outputs are accepted, and outputs are compared as sets where order is not meaningful.
