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
