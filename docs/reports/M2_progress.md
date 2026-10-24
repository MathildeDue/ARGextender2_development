# M2 progress report: SPAdes-independent parts

2026-10-21 · Plan reference: `docs/planning/02_development_plan.md` §12 (M2) · Evaluation spec: `docs/planning/03_evaluation_spec.md`

**Status:** the parts of M2 that do not need SPAdes are done and tested. Running and scoring the Perl baseline waits for the x86-64 environment (D41).

## Done

| Item | Where | Notes |
|---|---|---|
| **Fixture suite** F1–F8 plus an error variant and two naming variants (13 scenarios) | `tests/fixtures/suite.py` | Deterministic; output not committed (~51 MB); expected checksums in `tests/fixtures/suite_expected_sha256.json`. Covers: single context; IS-flanked ARG on a circular plasmid with origin-wrapping context and 3× copy number; the same ARG in two contexts; near-identical alleles; adjacent ARGs and ambiguous allele hits; a non-PanRes homolog and a paralogous flank (V1 limitation); decoy genes; 5/15/50× coverage; 0.5% errors; Illumina and SRA read names |
| **M2 fixture database** | `tests/fixtures/data/panres2_filtered_subset_m2.fasta` | The 20-gene subset plus 7 unmodified pan_27 alleles/homologs (87–99.9%); attribution updated; built by `make_db_subset.py --m2` |
| **Truth format** | spec §2 | reference, replicons (topology, coverage), ARG instances, features (repeats, paralogs), per-read origins |
| **Truth definitions** (P9) | spec §3–5 | Draft with every value marked [PROPOSAL] |
| **Evaluation module** | `src/argextender/eval/` | Gene location, flank agreement (windowed identity + banded alignment for indels), per-family contig assignment, correct/incorrect flank, flank precision, primary metric (capped), instance and context recall, recruitment precision/recall by window, paralog and homolog recruitment |
| **Metric unit tests** | `tests/test_eval_metrics.py` (14), `tests/test_fixture_suite.py` (34) | Hand-built contigs with known answers: perfect, reverse strand, chimeric, truncated gene, one vs two differences per window, 1 bp indel, circular wrap, context assignment, allele assignment, context groups, summary values, recruitment windows, circular distance, paralog counts. Suite: every read matches its recorded origin (25,000+ per scenario, incl. wrapping reads), instances hold their genes, determinism, ideal contigs score perfectly, seeded targets include alleles but not homologs or decoys |
| **V1 E7** (requested before M3) | `docs/reports/V1_report.md`, addendum | Internal mate-specific read identifiers are preserved by KMA and map back exactly for all naming styles; fallback not needed |

Test suite: **80 passed, 5 skipped** (the SPAdes-dependent integration tests) in about 3 s; ruff and mypy clean.

**Check of the metrics on ideal input:** with each scenario's whole replicons used as contigs, flank precision is 1.0, instance and context recall are 1.0 in every scenario (seed pan_27). F2's primary metric is 5,500 rather than 10,000 because a linearised plasmid starts 500 bp before the ARG: correct for a linear contig.

Two design points were found and fixed while testing (both now covered by tests and stated in the spec):

1. A contig can carry several different ARGs (F5, F7): contigs are assessed once per gene family, not once overall.
2. A run's targets must follow the allele rule: with seed pan_27, the 1-substitution allele pan_81 (F4) is a target, while the non-PanRes homolog (F6) and the decoy genes (F7) are off-target.

## Still depends on the x86-64 environment (HPC)

| Item | Needs |
|---|---|
| Run the Perl baseline on every fixture and score it with the evaluation module (controls 1 and 2: whole database vs detected references) | SPAdes 3.15.5 |
| Control 5: Perl with KMA 1.4.9 vs 1.6.18 on identical inputs, including F4/F5 (ambiguous and overlapping hits) | SPAdes 3.15.5 |
| Confirm or refute the legacy bug hypotheses (empty last-iteration output, B4 flank loss with two contexts, B13 mixed outputs, R1/R2 sync with odd mate names) | SPAdes 3.15.5 |
| Proposals for the fixed round limit R and the safety-limit values from observed runs | baseline runs |
| `-ef` timing check | baseline runs |
| The M1 integration tests (four outputs, instrumented = plain, empty singletons) | SPAdes 3.15.5 |
| PanRes v2.1.0 baseline | download approval + SPAdes |

Once the HPC check confirms x86-64, I will propose the small SPAdes 3.15.5 vs 4.3.0 compatibility comparison (commands and criteria) before running anything.

## Update after the user's review (2026-10-21)

- Evaluation values provisionally approved; specification revised to v2 (`03_evaluation_spec.md`): candidate ARG hits vs recovered ARGs; flanks colinear with the assigned source occurrence, counting stops at the first incorrect join; substitutions, indels, IUPAC codes, scaffold gaps (unscored) and ambiguous assignments (tied, counted) defined; the fixtures' allele rule uses known truth (PanRes gene cluster + `in_database`) instead of a raw 90% identity cut-off; a proposed best-hit/ambiguity rule for reference-based datasets; minimap2 as the evaluation aligner for real genomes (D46), with the same scoring code as the pure-Python backend.
- Code: cluster-based targets, candidate/recovered levels, gap handling, tie detection; PanRes clusters for the fixture database; instances carry `gene_cluster`. Tests: 84 passed, 5 skipped.

## Remaining decisions to finish M2

See the summary in the final section of this report.

## Decisions needed (superseded list, kept for the record)


1. **Approve the evaluation proposals (P9)**, or change them. The values are: ARG hit ≥ 90% identity over ≥ 100 bp; complete hit ≥ 90% gene coverage; flank agreement in 100 bp windows at ≥ 99% identity, breakpoint at the first difference of the first failing window; distinct contexts differ within 1 kb; recoverable at ≥ 5× coverage; targets = PanRes instances ≥ 90% identical to a seed; primary metric capped at 5 kb per side; context recovered with ≥ 500 bp; recruitment windows 1/5/10/20 kb.
2. **Evaluation aligner:** a small pure-Python aligner (no new dependency), adequate for synthetic data and conservative on real references (spec §8). Keep it, or add an external aligner (e.g. minimap2) for the T-ref datasets later?
3. **Commit** the M2 work (fixture suite generator and expected checksums, M2 database subset, evaluation module, spec, tests, reports, plan update)? Generated fixture data stays uncommitted.
4. The HPC check results, when available.


## Remaining decisions and work to finish M2 (2026-10-21)

**Scientific decisions (spec §3–7):**
1. **Recovered-ARG identity:** ≥ 99% to the source occurrence (proposal), on top of ≥ 90% coverage.
2. **Reference-dataset ambiguity rule** (spec §3.6): best PanRes hit per locus; ambiguous if the best and second-best hits are in different clusters within 1 percentage point; ambiguous loci excluded from the primary metric with a sensitivity analysis. Can be fixed when datasets are selected, but before any benchmark run.
3. **Guard margin:** flank precision no more than 2 percentage points below A (plan §10.4), still a proposal; and δ for non-inferiority (0.05 / 0.10 / 0.15), needed before M5.

**Technical decisions:**
4. **minimap2 parameters** (spec §7: `-x asm5 -N 50 -p 0.8 --secondary=yes -c --cs=long`) and when to add minimap2 to `argextender-dev` (proposal: when the first reference-based dataset is prepared, with the agreement check on the fixtures).

**Work that depends on the HPC (x86-64):** Perl baseline runs and scoring on the fixtures; KMA 1.4.9 vs 1.6.18 control incl. F4/F5; legacy bug confirmations; proposals for R and the safety limits; `-ef` timing; the M1 integration tests; the SPAdes 3.15.5 vs 4.3.0 comparison proposal.

## M2 pilot (2026-10-23) and stopping correction (2026-10-24)

Fixtures: all 13 scenarios generated and verified against the committed checksums (job 179681; 104 files). Pilot: F2, F3, F4, F5 × control 1 (27-gene fixture DB, KMA 1.4.9), control 2 (`pan_27` only, KMA 1.4.9) and control 5 (27-gene DB, KMA 1.6.18), plus the empty-singletons check (jobs 179902, 179903, 179904). Vendored script, iter = 25, threads = 1, instrumented, 1 CPU / 4 GB / 1 h per task.

| Run | Result |
|---|---|
| F5 × c1, c2, c5 | Completed (26 iterations, ~105 s, ~44 MB). One 12.9–14.1 kb contig; correct flank 6.1 kb up / 6.0–7.2 kb down (10 kb capped); flank precision 1.0; ARG recovered; B13 consistent. `pan_2` assembled in all three; in c2 not annotated by the legacy `.frag` because it was absent from the run's database (the independent annotation finds it) |
| F3 × c5, F4 × c5 | Completed (26 iterations, ~117 s, ~49 MB). 5 contigs, ~25 kb, but correct ARG flank 3 bp (F3) / 0 bp (F4): the flanks were assembled on scaffolds not joined to the ARG |
| F2 × c1, c2, c5; F3 × c1, c2; F4 × c1, c2 | **TIMEOUT** at 1 h, no final outputs: the legacy stop-rule bug (01 §15). 916–1,052 identical iterations each; directories kept read-only with all snapshots |
| Empty singletons | KMA 1.4.9 fails on the empty FASTQ; KMA 1.6.18 accepts it (same 210 recruited reads) and the Perl script completes with it |

Consequences: the four timed-out-run classes have no legacy outputs and are never scored as experiments (their snapshots are reported per iteration, labelled intermediate). A one-line stopping-corrected comparator (`legacy/corrected/`) is validated against the pilot runs by `slurm/m2_stopfix.sbatch` + `slurm/m2_stopfix_analysis.sbatch` (prepared, not yet submitted). The full M2 arrays stay on hold until that validation has been reviewed. Overview: `docs/PROJECT_STATUS.md`.


## Stopping-corrected comparator validation (2026-10-24, jobs 180690 + 180691)

The corrected comparator (`legacy/corrected/targetAsm_stopfix.pl`) on F2–F5 × three arms: s1 (KMA 1.4.9, 27-gene DB), s5 (KMA 1.6.18, 27-gene DB), s2 (KMA 1.4.9, `pan_27` only); SPAdes 3.15.5, iter = 25, threads = 1, instrumented. Compared iteration by iteration with the pilot runs (179902, 179903) and scored. Results: `runs/m2/stopfix_180690/{comparison,scores}/`.

**Acceptance: 12/12 pairs pass.** All 12 runs completed with the four outputs (13–155 s, 43–49 MB peak); every manifest names `human_microbiome_stopfix` ("corrected comparator") and the expected KMA version.

| Case | Pairs | Result |
|---|---|---|
| Original terminated (F5 × s1, s2, s5; F3, F4 × s5) | 5 | All 26 snapshots, the four final outputs and the iteration count (25) **identical** to the original |
| Original looped (F2 × s1, s2, s5; F3, F4 × s1, s2) | 7 | Stops at the predicted plateau (F2 after 3 loop iterations, F3/F4 after 2); every snapshot **identical** to the original's first 4 / 3 iterations |

**Scores of the corrected runs** (final selected scaffolds vs truth; the historical timed-out runs have no final scores):

| Scenario | Correct ARG flank (up / down) | Flank precision, incorrect joins | ARG recovery | Context recovery | Notes |
|---|---|---|---|---|---|
| F2 IS-flanked plasmid (all arms) | 900 / 300 bp | 1.0, 0 | recovered | 1 of 1 | extension ends exactly at the IS copies on both sides (repeat barrier) |
| F3 two contexts (all arms) | 0 / 3 bp | 1.0, 0 | 1 of 2 occurrences (bare gene, tie credited once) | 0 of 2 | with KMA 1.6.18 the assembly holds **all 20 kb** of both 5 kb contexts, on 4 separate scaffolds |
| F4 near-identical alleles (all arms) | 0 / 0 bp | –, 0 | `pan_27` yes, `pan_81` no | 0 of 2 | as F3: 20 kb of context assembled with KMA 1.6.18, not joined to the ARG |
| F5 adjacent ARG (all arms) | 6.1 kb / 6.0–7.2 kb | 1.0, 0 | recovered | 1 of 1 | `pan_2` assembled in all arms; not annotated by the legacy `.frag` in s2 (absent from the run database); the independent annotation finds it |

**F3/F4 mechanism (B4):** in every iteration the ARG's segment in the SPAdes graph has **two links at each end** (the two contexts, or the two alleles' contexts), so no scaffold continues from the ARG into either context. The legacy scaffold selection then keeps the bare ARG (KMA 1.4.9: recruitment repeats itself, plateau after 2 iterations) or the ARG plus the four flank scaffolds that overlap it by ~87 bp (KMA 1.6.18: recruitment keeps growing for all 25 iterations, but the flanks stay disconnected). Final-output scoring therefore credits no flank, correctly. KMA 1.4.9 with the corrected script and KMA 1.6.18 give the same final ARG-flank result on F2–F5; KMA 1.6.18 only changes how much disconnected context is recruited and assembled.
