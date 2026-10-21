# V1 report: KMA with read templates and short graph-segment templates

2026-10-21 · Plan reference: `docs/planning/02_development_plan.md` §7.1 · KMA 1.6.18 (bioconda, linux-aarch64), 1 thread · synthetic data only

**Conclusions**

| Template type | Decision | One-line reason |
|---|---|---|
| **Read templates** (recruited reads as KMA references, D29) | **Qualified GO** (accepted by the user 2026-10-21) | 100% recall of reads overlapping a template by ≥ 38 bp without errors, ≥ 99.1% at ≥ 50 bp with 1% errors; no zero-overlap off-target; the significance gate never removed a supported read; 10⁶ templates fit easily in memory |
| **Short graph-segment templates** (50–500 bp, M-sg) | **GO** (accepted 2026-10-21) | Tiled segments recruit the same reads as one contig over the same region (recall 99.8–100%); segments < 200 bp also admit reads overlapping by only 20–37 bp (about +1%); no zero-overlap off-target |

**Why "qualified":** the planned criterion was recall ≥ 99% for reads overlapping a template by ≥ 38 bp. With sequencing errors it was missed in one condition (1% errors: 465 / 470 = 98.9%); at 0.5% errors it was 99.3%. The criterion is **not** changed retrospectively: the misses stay reported as they are (E1 tables), all in the 38–49 bp overlap band.

Further findings (not failures): (1) KMA recruits reads from paralogous regions down to about 85% identity, for every template type including the legacy contig templates; (2) with Illumina-comment or SRA-style read names, KMA's output cannot tell which mate matched, which matters for the direct/rescued counts (D31). Both are listed under "Consequences".

## Setup

- Script: `experiments/v1/v1_kma.py` (committed); results: `runs/v1/results/*.tsv` (not committed; the script regenerates them, and a second full run gave byte-identical tables). Truth checks of the simulation: `tests/test_v1_helpers.py`.
- Every KMA call is the legacy recruitment command: `kma index -i T -o DB -m 14`, then `kma -i R1 R2 -o OUT -tmp -t_db DB -mem_mode -1t1 -mrc 0.25 -ID 50 -na -nc -ef -t 1`. Recruited reads = first whitespace token of `.frag.gz` column 7, as in `targetAsm.pl`. Mate rescue is not applied: V1 measures KMA alone.
- Synthetic data: uniform random genomes, error-free or with uniform substitution errors (0.5%, 1%), 2 × 150 bp pairs, insert 270 ± 20 bp, 30×.
- **Eligible** read: overlaps one template by ≥ 38 bp (25% of 150 bp, KMA's `-mrc 0.25`). Reads that are themselves templates are excluded from recall. **Off-target**: a recruited read with zero overlap.
- Flag variants: `legacy`; `no_ID` (without `-ID 50`); `no_1t1`; `no_gate` (`-oa`: neither KMA's p-value test nor its relative-score test per template).

## Results

### E1. Read templates: recall by overlap, errors, flags

Ten 3 kb "pool" regions in a 500 kb genome; templates = the 5,657–5,828 reads lying wholly inside them; queries = all 100,000 reads.

| Error rate | Variant | Eligible reads | Recall (≥ 38 bp) | Off-target | Min. overlap recruited |
|---|---|---|---|---|---|
| 0 | legacy, no_ID, no_gate | 437 | **1.000** | 0 | 38 |
| 0 | no_1t1 | 437 | 1.000 | 0 | 38 |
| 0.5% | legacy, no_ID, no_gate | 430 | **0.993** | 0 | 38 |
| 0.5% | no_1t1 | 430 | 0.981 | 0 | 38 |
| 1% | legacy, no_ID, no_gate | 470 | **0.989** | 0 | 39 |
| 1% | no_1t1 | 470 | 0.975 | 0 | 39 |

Recall by overlap (legacy flags):

| Overlap (bp) | 0.5% errors | 1% errors |
|---|---|---|
| 1–37 | 0 / 137 | 0 / 150 |
| 38–49 | 41 / 44 (0.93) | 41 / 45 (0.91) |
| 50–74 | 88 / 88 (1.00) | 111 / 112 (0.99) |
| 75–149 | 298 / 298 (1.00) | 313 / 313 (1.00) |

- Every miss is a borderline read: a substitution near the end of a 38–49 bp overlap shortens the alignment below KMA's 25% rule. The ≥ 38 bp recall with 1% errors (98.9%) is just under the plan's 99% go threshold; for reads with ≥ 50 bp overlap it is 99.1–100%. In iterative recruitment a missed borderline read is normally picked up one round later through its overlapping neighbours, so this does not block the approach.
- `-ID 50` and the significance gate change nothing (confirms the source reading in 01 §12.4).
- **Without `-1t1` recall is 1–1.5 percentage points lower** (unexplained; observed, not investigated further). The legacy command uses `-1t1`, so the go decision is unaffected.
- All template reads re-recruit themselves (the pool cannot shrink between cycles, as designed).

### E2. Significance gate with minimal support

One 150 bp read template, supported by k = 1, 2 or 5 reads overlapping it by 40, 75 or 110 bp, among 0, 1,000 or 100,000 unrelated 150 bp templates, plus 10,000 unrelated query reads.

- **Every supporting read with ≥ 38 bp overlap was recruited in every configuration**, including a single 40 bp read among 100,000 background templates. `legacy` and `no_gate` gave identical results.
- With k = 5 at 40 bp only 3 reads were recruited: the supporting reads were offset by 0–4 bp, so they overlapped by 40, 39, 38, 37 and 36 bp; exactly the three ≥ 38 bp were recruited. This pins KMA's effective cut-off at 25% of the read.
- No background read was ever recruited.
- Source reading (KMA 1.6.19 `kma.c`): a template passes if *either* its p-value test *or* the relative-score test (score ≥ 0.5 × template length) holds, which a 150 bp template supported by one alignment of about 75 bp or more meets; the p-value test also passed for every weaker case tested.

### E3. Competing templates

**Near-identical copies.** Adding a copy of every template with two substitutions: recall unchanged (36/36 eligible; 258 reads assigned to the copies). Reads are split between copies, not lost.

**Paralogous regions** (a copy of one 3 kb pool region at the given identity, elsewhere; fraction of the copy's reads recruited):

| Identity | Read templates | One contig template (legacy-like) |
|---|---|---|
| 99% | 0.99 | 1.00 |
| 95% | 0.99 | 0.99 |
| 90% | 0.91 | 0.86 |
| 85% | 0.59 | 0.49 |
| 80% | 0.10 | 0.05 |

KMA's legacy recruitment has no read-level identity threshold, so reads from homologous regions down to about 85–90% identity are recruited. This is a property of the original method (contig templates show it too); read templates are slightly more permissive (+5–10 points at 85–90%).

### E4. Read headers and paired-end identifiers

The same reads under four naming styles; templates with spaces in their FASTA headers.

| Style | Example header | Mates share first token | Same reads recruited as `/1 /2` style |
|---|---|---|---|
| `/1` `/2` | `q0/1` | no (`q0/1`, `q0/2`) | (reference) |
| Illumina with comment | `A00123:8:HABCDEFXX:1:1101:0:1000 1:N:0:ACGTACGT` | **yes** | yes |
| SRA | `SRR0000001.0 0 length=150` | **yes** (full headers identical) | yes (336 fragments in every style) |
| `/1` `/2` with comment | `q0/1 BC:Z:ACGT extra=1` | no | yes |

- `.frag.gz` column 7 holds the **full** query header, comments included; template names with spaces are kept whole in column 6. Header style does not change what KMA recruits.
- With `/1` `/2` names the mate suffix must be normalised for mate rescue (as the human-microbiome script does).
- With Illumina-comment names the matching mate is identifiable only from the comment (`1:N:` / `2:N:`); with SRA-style names **both mates have identical full headers, so KMA's output cannot say which mate matched**.

### E5. Short graph-segment-like templates

One 3 kb region represented as: one 3 kb contig; non-overlapping tiles of 50–500 bp; tiles of 100–500 bp overlapping by 87 bp (as adjacent segments in a k = 87 de Bruijn graph); a single segment of 50–500 bp; a 1 kb sequence with 100 bp tiles on both sides. Queries include reads from paralogous copies at 95% and 90% identity.

| Templates | Recall over the region (0% / 1% errors) | Extra reads vs contig (0% errors) | Min. overlap recruited | Paralog 90% recruited (0% errors) |
|---|---|---|---|---|
| contig 3,000 bp | 1.000 / 1.000 | (reference: 675) | 38 | 0.78 |
| tiles 50 bp | 1.000 / 1.000 | +7 | 20 | 0.63 |
| tiles 100 bp | 1.000 / 1.000 | +6 | 27 | 0.78 |
| tiles 200 / 300 / 500 bp | 1.000 / 1.000 | 0 | 38 | 0.76–0.82 |
| tiles 100 bp, 87 bp overlap | 1.000 / 1.000 | +6 | 27 | 0.85 |
| tiles 200–500 bp, 87 bp overlap | 1.000 / 0.998–1.000 | 0–1 | 32–38 | 0.78–0.79 |
| 1 kb + 100 bp tiles | 1.000 / 1.000 | +6 | 27 | 0.78 |

- Segments ≥ 200 bp behave like one contig over the same region. Segments of 50–100 bp additionally admit reads overlapping by only 20–37 bp, because KMA's 25% rule also applies to the template ("25% of the read *or* of the template"); the excess is about 1% of the recruited reads and all of them truly overlap the region (zero off-target).
- A single isolated segment recruits every read overlapping it by ≥ 38 bp (and, for 50–100 bp segments, some with 21–30 bp).
- In SPAdes with k = 87 (the legacy last k), graph segments are at least 88 bp long, so the 50 bp case cannot occur in strain graphs from the legacy command.

### E6. Scaling (index and mapping, 1 thread)

Templates sampled from 1,000,000 reads of a 5 Mb genome; 200,000 query reads.

| Templates | Sequence | Index time | Index peak RSS | Index on disk | Mapping time | Mapping peak RSS |
|---|---|---|---|---|---|---|
| 10³ | 0.15 Mb | 0.03 s | 15 MB | 5 MB | 0.1 s | 8 MB |
| 10⁴ | 1.5 Mb | 0.26 s | 57 MB | 10 MB | 0.7 s | 27 MB |
| 10⁵ | 15 Mb | 3.5 s | 319 MB | 58 MB | 3.9 s | 57 MB |
| 10⁶ | 150 Mb | 22 s | **852 MB** | 255 MB | 7.6 s | **208 MB** |

Memory and index size grow roughly linearly with template sequence; 10⁶ read templates fit well within the VM's 7.7 GiB. Mapping time per query read grows with template count; extrapolated linearly, a round over a whole sample of 20 million reads would take about 13 minutes per thread against 10⁶ templates (KMA is multithreaded; not measured). Pool sizes from M2 will show which end of this range applies.

## Consequences and open points for later milestones

1. **Paralog recruitment (all template types): an explicit limitation.** Reads from homologous regions down to ~85–90% identity are recruited, as in the original. For B and C (no assembly between rounds) this can grow the pool through homologous gene families. Its effect on **recruitment specificity** and on **final ARG-flank correctness** is measured in the A/B/C comparison (plan §10.2); fixtures with paralogous regions are part of M2.
2. **Mate identity with shared names (D26, D31).** For Illumina-comment and SRA-style names, KMA's first-token output cannot separate direct from rescued mates. **Decided direction (user, 2026-10-21):** internal, reversible, mate-specific identifiers, after verifying that KMA preserves them in `.frag.gz` and that they map back to the original reads; fallback: map R1 and R2 separately. Original FASTQ identifiers and mate relationships are preserved. Mate rescue itself is unaffected.
3. **`-1t1` matters.** Keep it (legacy). The lower recall without it is unexplained; not needed for any planned variant.
4. **Short segments (M-sg).** No minimum segment length is required for recruitment correctness. A minimum length of ~150–200 bp would remove the 20–37 bp admissions if M-sg finds them harmful; this is one of the neighbourhood-rule values to set once on fixtures (§7.2).

## Limitations

Random genomes without repeats or low-complexity sequence; substitution errors only (no indels); uniform coverage; one KMA version (1.6.18), single-threaded, on aarch64; no mate rescue; no real data. Timings are from a VM and indicative only.

## Addendum (2026-10-21): E7, internal mate-specific identifiers (D45)

Requested before M3: do internal, reversible, mate-specific read identifiers survive KMA and map back exactly?

**Method.** Fixture-like data (30×, 10,000 reads) in three naming styles (`/1` `/2`, Illumina comment, SRA). Each FASTQ record's header was replaced by an internal identifier `x<record index>_<mate>`, with a table internal ID → (mate file, record index, original header). Legacy KMA recruitment (1.6.18) was run on the renamed files, plain and gzipped, and on the original files.

| Check | `/1` `/2` | Illumina | SRA |
|---|---|---|---|
| `.frag.gz` column 7 holds exactly the internal IDs | yes | yes | yes |
| Every recruited ID maps back to one original read | 645 / 645 | 645 / 645 | 645 / 645 |
| Same recruited reads as the run with original names | yes | yes | yes |
| Recruited mates that themselves overlap a template | 100% | 100% | 100% |
| Direct recruitment split by mate (R1 / R2) | 321 / 324 | 321 / 324 | 321 / 324 |
| Original FASTQ rebuilt byte-identically from the internal copy and the table | yes | yes | yes |
| Same results with gzipped input | yes | yes | yes |

**Conclusion: the internal-identifier approach works** for every naming style tested, including SRA style, where the original names cannot distinguish mates at all. The fallback (mapping R1 and R2 separately) is not needed. Implementation remains M3 work (D45); the cost is writing one renamed copy of the input reads per run (or per round), to be measured in M3.
