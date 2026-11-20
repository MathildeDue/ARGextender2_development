# ARGextender 2.0: evaluation specification

Version 3 · 2026-10-21 · Status: **provisional** (values provisionally approved 2026-10-21; remain provisional until this specification is finalised during dataset preparation, before the benchmark; plan P9) · Implements plan `02_development_plan.md` §10

This document fixes how truth is represented and how the metrics are computed, before any benchmark run. Every threshold is a constant in `src/argextender/eval/metrics.py`, changed in one place. Labels: **[APPROVED-P]** = provisionally approved by the user; **[PROPOSAL]** = not yet approved. Nothing here is tuned on results.

## 1. Scope

- **Primary use:** the A/B/C strategy comparison (M5) and the baseline characterisation (M2), on datasets with truth (tiers T-full and T-ref).
- **Synthetic fixtures** (M2 suite, §8) check the correctness of ARGextender and of these metrics only, never for scientific claims (D15).
- **Real data without truth (T-none)** gets only the descriptive metrics of plan §10.2; nothing here applies to it.

## 2. Truth format

| File | Content | Needed for |
|---|---|---|
| `reference.fasta` | every source replicon | T-full, T-ref |
| `replicons.tsv` | `replicon`, `length`, `topology` (`linear` / `circular`), `coverage` (mean read depth; empty if unknown) | T-full, T-ref |
| `instances.tsv` | one row per ARG occurrence: `instance_id`, `gene_id` (PanRes ID), `gene_cluster` (PanRes gene cluster; empty for homologs that are not PanRes genes), `in_database`, `identity_to_gene`, `replicon`, `start`, `end` (1-based, inclusive), `strand`; for reference datasets also `ambiguous` (§3.6) | T-full, T-ref |
| `features.tsv` | other annotated regions: `feature` (`repeat`, `paralog`, …), `name`, `replicon`, `start`, `end`, `strand`, `detail` | optional |
| `reads_truth.tsv.gz` | origin of every read: `read`, `mate` (1, 2, 0 = singleton), `file`, `replicon`, `start`, `end` (1-based inclusive; `end` > replicon length = wraps a circular origin), `strand` | T-full only |

## 3. Definitions

### 3.1 Candidate ARG hit vs recovered ARG

Two distinct levels, reported separately:

| Level | Definition | Used for |
|---|---|---|
| **Candidate ARG hit** | an alignment of an ARG occurrence's sequence to a contig at **≥ 90% identity over ≥ 100 bp** [APPROVED-P] | finding contigs to assess; `candidate_rate` |
| **Recovered ARG** | a candidate hit that covers **≥ 90% of the gene** [APPROVED-P] at **≥ 99% identity to its assigned source-genome occurrence** [APPROVED-P] | instance recall |

The 99% identity is a measure of **assembly correctness** against the source occurrence. It is **not** a requirement that the recovered allele be ≥ 99% identical to the PanRes seed: an allele of the seed's cluster (e.g. a 97% allele) is fully recovered if the contig reproduces that allele at ≥ 99%.

A candidate hit that is truncated or divergent is still assessed for flanks on the sides where it reaches the gene's end; it does not count as a recovered ARG.

### 3.2 Assigning a contig to an ARG occurrence

- Occurrences are grouped into **gene families**: the same PanRes gene cluster (falling back to ≥ 90% sequence identity only where no cluster is known). A contig is assessed once **per family it carries**, so a contig with two different ARGs (F5, F7) is credited for both.
- Within a family the contig is assigned to the occurrence whose context it reproduces best: largest total correct flank, ties broken by hit identity. The flank is always compared with **that occurrence's** true context, so correctness means colinearity with the appropriate source-genome occurrence.
- **Ambiguous assignment:** if several occurrences score exactly the same (identical multi-copy contexts), the contig is credited **once**, to the first tied occurrence in instance-id order, a fixed rule independent of the strategy; the other occurrences are recorded as tied and are **not** credited (no double counting). The number of ambiguous assignments is reported, and a sensitivity analysis repeats the comparison without tied contigs. Two copies of the same family on one contig are credited once (limitation).
- The assignment rule is the same deterministic procedure for every strategy and is applied after all runs are finished; it is never tuned per strategy.

### 3.3 Correct and incorrect flank length

Each side (upstream of the gene's 5' end, downstream of its 3' end, in gene orientation) is compared with the assigned occurrence's true context, read outwards from the gene:

1. **Windows:** compare in **windows of 100 contig bases**; a window passes with **≤ 1 difference (≥ 99% identity)** [APPROVED-P]. **CAMI evaluation from 2026-11-13: ≤ 2 differences (≥ 98% identity)** [DECIDED, plan D60, after a sensitivity test of 1, 2, 3 and 5]; the synthetic-fixture scorer keeps ≤ 1.
2. **First incorrect join:** the breakpoint is the first difference inside the first failing window. **Correct flank** = contig bases before the breakpoint. Counting stops there: **incorrect flank** = all scored contig bases after it on that side, even if a later stretch would match again (a join to another context is not repaired).
3. **Differences:**
   - *substitution*: 1 difference;
   - *indel*: each inserted contig base, and each deleted reference base (attributed to the next contig base), is 1 difference. Indels are bridged by a banded alignment (±16 bp; pure-Python backend) or by minimap2's alignment (§7); an indel longer than the band, or a split alignment, is a breakpoint;
   - *ambiguous base* other than N (IUPAC code): 1 difference.
4. **Scaffold gaps:** scoring stops at the first `N`. Bases from the gap onwards are **unscored**, neither correct nor incorrect, because their distance to the ARG is not known; they are reported separately and excluded from flank precision.
5. **Replicon ends:** circular replicons wrap around the origin; contig bases beyond the end of a linear replicon are incorrect.

**Flank precision** (per sample) = Σ correct / Σ (correct + incorrect) over all assessed (contig, family) pairs.

### 3.4 Distinct contexts
Two occurrences of the same gene family share a context if **both 1 kb flanks agree** under rule 3.3 [APPROVED-P]. Groups are formed transitively.

### 3.5 Targets and the allele rule

A run's **targets** are the ARG occurrences it should recover, given its seed ARGs:

- **Synthetic fixtures (known truth):** targets are occurrences that **are PanRes genes** (`in_database`) **in the same PanRes gene cluster as a seed**. The generator records both facts, so real ARG alleles (F4: pan_81, same cluster as pan_27) are targets, while homologs that are not PanRes genes (F6, 90%) and PanRes genes of other clusters (F7 decoys; pan_1018, a different CTX-M at 93%) are off-target. No identity cut-off is involved.
- **Reference-based datasets** (e.g. CAMI or other mock and simulated communities with genomes): see §3.6. Every ≥ 90%-identical homolog is **not** automatically a target.
- A raw ≥ 90%-identity rule exists in the code only as an explicit fallback for data without PanRes cluster information, and is flagged in any report that uses it.

**Recoverable:** a target is recoverable if its replicon's coverage is **≥ 5×** [APPROVED-P]; unknown coverage counts as recoverable.

### 3.6 Ambiguous ARG occurrences in reference-based datasets [PROPOSAL]

Provisionally approved 2026-10-21; finalised during dataset preparation, before the scientific benchmark.

1. **Independence from the outputs.** The truth annotation is built **only from the source genomes**, before any A/B/C (or baseline) assembly is evaluated, and is frozen with a checksum. ARG occurrences and their identities come from this annotation, never from assembly outputs.
2. **Annotate the source genomes with the complete PanRes database**, not only the seeds, using the evaluation aligner (minimap2, §7). Overlapping hits are merged into one **locus**.
3. **Coverage requirement for cluster assignment:** a locus is assigned to a PanRes gene (and so a cluster) only by a hit with **≥ 90% identity over ≥ 90% of the PanRes gene length**, and the hit must span the locus (no assignment from partial hits).
4. Each assigned locus takes the PanRes gene and cluster of its **best hit** (highest identity × gene coverage).
5. **Unassigned loci:** PanRes hits that fail the coverage requirement (e.g. fragments, truncated genes at contig or replicon ends) give **unassigned loci**. They are neither targets nor off-target homologs and are **reported separately**.
6. A locus is a **target** of a run if its best-hit cluster is a seed's cluster; a **non-target homolog** if its best hit is in another cluster.
7. A locus is **ambiguous** if its best and second-best hits are in **different clusters and differ by < 1 percentage point** in identity × coverage, or if it lies in a region the dataset's reference assemblies cannot resolve (e.g. a collapsed repeat). Ambiguous loci are **excluded from the primary metric**, reported separately, and a sensitivity analysis repeats the main comparison counting them as targets.
8. **Ambiguous genomic contexts:** a contig compatible with several occurrences or contexts is credited at most once (§3.2, fixed tie rule); it never contributes to two occurrences, and the choice never depends on which strategy produced it.

## 4. Metrics

### 4.1 Primary metric (strategy selection, plan §10.4)
Per sample: the **mean over recoverable targets of min(correct upstream, 5 kb) + min(correct downstream, 5 kb)** [APPROVED-P]. Unrecovered targets contribute 0.

### 4.2 Guard metric
**Flank precision** (§3.3), compared with strategy A: no more than 2 percentage points lower [PROPOSAL, open].

### 4.2a Non-inferiority margin
δ ∈ {0.05, 0.10, 0.15} for the primary metric (plan §10.4) [OPEN; 0.10 a candidate]. The guard margin and δ are agreed **before M5**, after reviewing the primary metric and evaluation design, and never after seeing A/B/C results.

### 4.3 Secondary metrics
- **Instance recall:** fraction of recoverable targets with a **recovered ARG** (§3.1); **candidate rate**: fraction with at least a candidate hit.
- **Context recall:** fraction of distinct contexts (§3.4) of recoverable targets with **≥ 500 bp** correct flank on at least one side [APPROVED-P].
- **Ambiguous assignments** (§3.2) and **unscored bases** (§3.3, scaffold gaps).
- Per target: correct upstream and downstream flank, best contig, candidate / recovered.

## 5. Recruitment metrics (T-full)

- **Positive read:** origin within **W bp** of a target (distance 0 if overlapping; circular distances wrap), for **W ∈ {1, 5, 10, 20} kb** [APPROVED-P]. A name shared by both mates (SRA style) counts once, positive if either origin is.
- **Precision and recall** per round, overall and **separately for directly matched R1 reads, directly matched R2 reads and mate-rescued reads**, using the internal mate-specific identifiers (D45).
- **Paralog and homolog recruitment** (V1 limitation): recruited reads overlapping annotated `paralog` features, and reads from non-target homolog genes, as counts and fractions per strategy. Paralog-derived flank sequence in a contig is incorrect flank under §3.3, so its effect on final flank correctness is part of flank precision.

## 6. Reporting

Every evaluation report states: the truth tier; the target rule used (cluster / reference annotation / identity fallback); the number of ambiguous loci excluded; the number of ambiguous contig assignments; unscored bases; and the alignment backend (§7).

## 7. Alignment backends

| Backend | Use | Status |
|---|---|---|
| **Pure Python** (`src/argextender/eval/align.py`) | unit tests with hand-built contigs; synthetic fixtures | implemented |
| **minimap2** (approved, D46) | aligning assembled sequences against real source genomes (T-ref, T-full datasets); annotating source genomes with PanRes (§3.6) | **planned**; implemented with the agreement check, before the first reference-based dataset is evaluated |

**Consistency.** Both backends produce, for each flank, the same intermediate representation: a per-contig-base list of "agrees with the source / differs / gap", in gene orientation and outwards from the ARG. Windows, breakpoints, gaps, assignment and all metrics (§3–5) are computed by the same code from that representation, so the scoring rules are identical; only the alignment step differs.

**minimap2 use [PROPOSAL]:** `minimap2 -c --cs=long -x asm5 -N 50 -p 0.8 --secondary=yes SOURCE_GENOMES CONTIGS` (PAF with base-level differences; asm5 suits contigs expected at ≥ 99% identity to their source; secondary alignments kept for multimapping). Version pinned in the environment when added.

- A flank is scored along the alignment that contains both the contig's ARG hit and the assigned occurrence, in consistent orientation (colinear). The alignment's end on the contig is a join: contig bases beyond it are incorrect, even if another alignment continues elsewhere.
- **Multimapping:** all primary and secondary alignments overlapping a target occurrence are considered. Each (contig, family) pair is assigned to the alignment/occurrence pair with the most correct flank; exact ties are ambiguous assignments (§3.2), credited once and counted.
- **Agreement check and parameter validation** (approved 2026-10-21): the starting options (`-x asm5 -N 50 -p 0.8 --secondary=yes -c --cs=long`) are validated on synthetic fixtures with **repeated ARGs** (F2, F3), **indels** (an indel variant to be added to the suite with the check), **reverse-strand alignments** and **ambiguous contexts** (identical multi-copy contexts, F4/F5). The two backends must give identical correct/incorrect counts on substitution-only cases and differ by at most the band on cases with indels; any other difference is investigated, and parameters are changed only with a documented reason. This is a consistency test, not an aligner comparison. minimap2 is added to `argextender-dev` (pinned) when the first reference-based dataset is prepared or this check is run, whichever comes first.

## 8. Synthetic fixture suite (M2)

Generator `tests/fixtures/suite.py` (deterministic; output not committed; expected checksums in `tests/fixtures/suite_expected_sha256.json`). Database `tests/fixtures/data/panres2_filtered_subset_m2.fasta` (20-gene subset + 7 pan_27 alleles/homologs, 87–99.9%) with PanRes clusters in `panres2_filtered_subset_m2_clusters.tsv`. 30× unless stated; 2 × 150 bp pairs, insert 270 ± 20 bp, 200 singletons, error-free unless stated.

| Scenario | What it tests |
|---|---|
| F1_single_context | one ARG in one chromosomal context |
| F2_is_flanked_plasmid | ARG between two copies of a 1.3 kb synthetic IS on a circular plasmid (3× coverage); a third IS copy on the chromosome; ARG 500 bp from the origin (wrapping context) |
| F3_two_contexts | the same ARG in a chromosome and on a plasmid of another host |
| F4_near_identical_alleles | pan_27 and pan_81 (1 substitution, same PanRes cluster) in different contexts; database holds further alleles |
| F5_ambiguous_overlapping_hits | pan_27 directly followed by another ARG (pan_2); reads span two references; pan_27 reads match several alleles |
| F6_homologs_and_paralogs | a 90%-identity homolog of pan_27 that is not a PanRes gene, and a 90%-identity copy of pan_27's downstream 3 kb |
| F7_decoy | a decoy chromosome with four PanRes genes of other clusters |
| F8_coverage_{5,15,50}x | F1 at three coverages |
| F1e_errors | F1 with 0.5% substitution errors |
| F1n_{illumina,sra}_names | F1 with Illumina-comment and SRA-style read names (D26, D45) |

## 9. Tests

- `tests/test_eval_metrics.py`: perfect, reverse strand, chimeric (stops at the first incorrect join), truncated gene, one vs two differences per window, 1 bp indel, circular wrap, assignment to the matching context, allele assignment, ambiguous ties, scaffold gap (unscored), candidate vs recovered, cluster rule vs identity fallback, context groups, summary values, recruitment windows, circular distance, paralog counts.
- `tests/test_fixture_suite.py`: every read matches its recorded origin (incl. origin-wrapping reads); every occurrence holds its gene or the stated homolog; determinism; whole replicons as contigs score perfectly; seeded targets include same-cluster alleles but not non-PanRes homologs or other clusters; a contig with two different ARGs is credited for both.

## 10. Known limitations

- The pure-Python aligner uses one diagonal per gene hit and a ±16 bp band for flanks: adequate for synthetic data; for real genomes minimap2 is used (§7).
- Misassembly counts (relocations, inversions; plan §10.2) are not separate metrics: a misjoin is a breakpoint and incorrect flank, which the primary and guard metrics use.
- The assemblability ceiling (plan §10.2) is not implemented.
- Two copies of the same gene family on one contig are credited once.

## 11. Scoring the legacy baseline runs (M2)

Implemented in `src/argextender/eval/legacy_score.py` (run by `slurm/m2_score.py` / `slurm/m2_score.sbatch`); tests in `tests/test_legacy_score.py`. Synthetic fixtures only (§8), pure-Python backend (§7).

- **Scored sequences:** the run's final selected scaffolds, `<prefix>.fasta`, against the fixture's ground truth. Targets by the cluster rule (§3.5) with the run's seed (`pan_27`; the control-2 oracle seed approximation, plan §10.5), so same-cluster alleles (F4 `pan_81`) are targets and other PanRes genes (F5 `pan_2`, F7 decoys) are not.
- **No combining across contexts:** each contig is assigned to one source occurrence per gene family and both of its flanks are compared with that occurrence's context only (§3.2–3.3); an occurrence's correct upstream and downstream flank come from one contig (its best). A chimeric contig is credited with its better single context; the other side is an incorrect join.
- **Per run:** the §4 metrics plus correct and incorrect flank bp, **incorrect joins** (flank sides with any incorrect bases, i.e. one first-incorrect-join each), unscored bp (after N), ambiguous assignments, resources and recruitment rounds from the run manifest.
- **Independent post-assembly annotation:** every final contig against one complete database (on fixtures the 27-gene fixture database), identical for every control, with the candidate rule (≥ 90% identity over ≥ 100 bp; complete at ≥ 90% coverage). It does not use or change the legacy `.frag` files.
- **Non-target PanRes ARGs** (e.g. F5 `pan_2`): `not_assembled`, `partially_assembled`, `assembled_and_annotated` (in the legacy `.frag.gz`), `assembled_not_annotated_absent_from_run_database` (control 2) or `assembled_not_annotated_although_in_run_database` (unexpected; investigated).
- **B13 provenance:** each final output is compared (gz decompressed) with every instrumented iteration snapshot; `consistent` = all four equal the last iteration's selection/assembly snapshots, `mixed` = some come from another iteration or stage.
- **Per iteration (B4 trajectory):** the §4 metrics of each iteration's selected scaffolds.

