# Which graph segments should be the next recruitment targets? (investigation)

2026-10-26 · Status: **investigation of existing synthetic graphs; no implementation change, no new jobs** · Related: `06_Msg_plan.md`; plan §6–7 (D29–D31, D38–D40)

**Question (user hypothesis).** Selecting only ARG scaffolds or one-link graph neighbours might discard useful genomic information too early; keeping *all* graph segments as separate recruitment references might preserve more alternative contexts.

**Method.** `slurm/msg_graph_inventory.py` (reads files only; < 2 s per scenario in the interactive allocation). For every round of the existing schedule-A runs with scaffold targets (the M3 controls: F1, F2, F3, F4, F6, F7, F1e, F8 5×; 4–26 rounds each), the round's `strain_graph.gfa` was split into connected components, and every segment, and every selected scaffold, was placed on the fixture's true source genomes (31-mers sampled every 10 bp on both strands). Each sample is classified as: inside a target ARG (the seed's PanRes cluster); genuine flank (≤ 5 kb, 5–20 kb or further from a target occurrence on its replicon); paralogous region; non-target homolog gene; unrelated replicon; multi-locus (repeats such as IS copies, or an ARG present in two contexts); or unmapped. The four target rules were applied to the **same** graph:

- **A** the round's selected scaffolds (the existing control);
- **B** ARG segments + one-link neighbours (the M-sg rule);
- **C** all segments of ARG-containing components;
- **D** all segments, including disconnected components.

ARG segments for B/C were found with the run's actual seeds (the whole 27-gene fixture database, as the runs used), with the gapless aligner (synthetic data only). Results: `runs/msg/graph_inventory/<scenario>/{components,rules}.tsv`.

## 1. Graph connectivity

| Scenario | Components per round | % of assembled bp in ARG components | Disconnected components |
|---|---|---|---|
| F1 single context | 1 | 100% | none |
| F2 IS-flanked plasmid | 1 | 100% | none |
| F3 two contexts | 1 (5 segments) | 100% | none |
| F4 near-identical alleles | 1 (8 segments) | 100% | none |
| F8 5× coverage | 1 | 100% | none |
| F6 homologs and paralogs | 2–3 | 49% (round 0) → 75% (round 25) | **only off-target**: the 90% homolog gene on another chromosome (917 bp + ~400 bp of its surroundings) and the 90% paralogous region, growing to its full 3 kb (2,972 bp) by round 25 |
| F1e 0.5% errors | 1, twice 2 | 98% in the two rounds with an extra component | two small fragments (266 and 243 bp), **genuine flank just beyond the current end of the main component** (by ~100 and ~80 bp), disconnected by an error; the control's next assembly already covered both |
| F7 decoys | up to 5 | — | the decoy chromosome's components (41 kb by round 25); they carry database ARGs, so with the runs' whole-database seeds they are ARG components under every rule |

## 2. What each rule keeps from the same graph (last round; bp)

| Scenario | A scaffolds | B one-link | C ARG components | D all segments |
|---|---|---|---|---|
| F1 | 13,126 genuine | = A | = A | = A |
| F2 | 2,076 genuine | 2,138 genuine + 369 multi-locus (the IS-repeat segment) | = B | = B |
| F3 | 23,967 genuine + 1,109 multi-locus (the ARG in two contexts) | ≈ A | = B | = B |
| F4 | 24,658 genuine + 1,075 multi-locus | + the allele-bubble segments (24,687 + 1,395) | = B | = B |
| F6 | 12,942 genuine | = A | = A | **+ 4,366 off-target** (2,972 paralog, 917 homolog gene, 477 unrelated) |
| F1e | 12,843 genuine | = A | = A | = A (in 2 earlier rounds + ~240 bp frontier fragment) |
| F7 | 13,045 genuine + 41,160 decoy-gene contexts | = A | = A | = A |
| F8 5× | 5,423 genuine | = A | = A | = A |

## 3. The hypothesis, point by point

- **Does D preserve genuine flank that the other rules exclude?** Hardly. Genuine flank in a disconnected component occurred only in F1e: two fragments of ~250 bp, each lying just past the current end of the flank and covered by the control's next assembly anyway. Everywhere else every piece of genuine flank was already in the ARG component.
- **Does D recruit reads further from the ARG?** Not from these graphs: the farthest genuine sequence is in the ARG component, which B/C (and here even A with KMA 1.6.18) already keep. Only the F1e fragments are further out, by ~100 bp for one round.
- **Does D retain alternative contexts across rounds?** Alternative contexts are not lost by any rule on these fixtures. In F3/F4 both contexts' flanks stay in the one ARG component in every round and are kept by A, B, C and D alike (about 24 kb by round 25). The F3/F4 **flank loss is not a target-selection problem**: the final assembly branches at the ARG (two links at each end), so no scaffold continues from the gene into either context. With 270 bp inserts and an 876 bp gene, no read pair can span the gene, so short reads cannot tell which upstream flank belongs to which downstream flank; keeping more segments cannot change that.
- **Does D cause off-target recruitment?** Yes, where off-target DNA was recruited at all. In F6 the disconnected components are 100% off-target (paralog, homolog, unrelated), 25% of the assembled sequence by round 25, and the paralog component grows every round. As targets, these would feed their own recruitment round after round. Rules A–C exclude them. Repeats (F2's IS copy) are equally in B, C and D.
- **Runtime/memory:** at fixture size, D adds at most ~4.4 kb of templates (F6: +33% template bp), negligible for KMA (V1: cost roughly linear in template bp). On real samples, disconnected components can hold whole off-target genomes recruited via homologs or mate rescue, so D's template set can grow without bound; that cost is not measured here.

**What graph inspection alone shows:** what each rule would keep from the graphs that the scaffold-target trajectory produced, and how those graphs are composed. **What it cannot show:** how each rule changes the trajectory itself. Under D, off-target targets recruit more off-target reads, which assemble into larger off-target components (a feedback loop); under B/C, recruitment could differ from A's in later rounds. That needs recruitment experiments.

## 4. Relation to the assembly schedules A/B/C

- Under every schedule a round is a full KMA pass over **all** input reads against the current targets (plan §6). A read excluded in one round is not lost: it is recruited again as soon as the targets reach it. "Premature discarding" therefore means a target set that stops covering a region, not a read deleted from the pool.
- **Schedules B and C already retain everything recruited between assemblies:** the templates of a round without assembly are the cycle-start targets plus the **whole active pool** (both mates, direct and rescued; D29), reset only after an assembly cycle (D30), and the history of every read is kept (D31). C is the extreme: no selection at all until the final assembly, so every recruited read and every context it supports reaches the final assembly. That is the read-level version of "keep everything", with the same off-target risk as D (paralog and homolog reads in the pool recruit their own neighbours).
- **The graph rule only acts at assembly cycles** (every round in A, every N rounds in B, never in C). The cleanest design keeps the two questions separate: the A/B/C comparison with one fixed target rule at assembly cycles, and the target rule (A-scaffold vs B vs C vs D) measured under schedule A (D40). Comparing A with graph targets against C shows directly how much selection at assembly cycles helps or harms context recovery and off-target control.
- To keep alternative contexts until the final assembly without premature filtering, the existing design suffices: keep the pool between assemblies (B/C), make the target rule at assembly cycles component-scoped rather than scaffold-scoped, and keep the final outputs from the final assembly (D39). The open problem for F3/F4-type cases is not retention but **resolution** of the branch, which short reads cannot provide when the ARG is longer than the insert.

## 5. Recommendation

- **Do not use all segments (D)** as the default: on these fixtures it adds only off-target DNA (F6) or nothing (all others), and it removes the one safeguard against homolog/paralog feedback. If wanted, run it only as a negative control to measure that feedback.
- **B (one-link) and C (ARG components) are indistinguishable on these fixtures** (graphs of 1–8 segments, where one link reaches the whole component). Keep **B as the primary rule** for the M-sg experiment, which limits how far a repeat-mediated link can pull targets on real, larger graphs, and **add C as an arm** to measure the difference where graphs are larger.
- For the F3/F4 flank loss, neither a wider target rule nor a different assembly frequency is expected to help with short reads; it needs evidence that spans the ARG (read pairs with inserts longer than the gene, long reads), or reporting one-sided contexts (the `arg_contexts.fasta` option set aside on 2026-10-25).

## 6. Optional experiment (needs a small implementation change and approval)

Two more target sources, `strain-graph-component` (C) and `strain-graph-all` (D), next to the existing B (`strain-graph`), with the same provenance and fallbacks; run under schedule A with settings identical to the M3 controls on F2, F3, F4, F6, F7, F1e: 3 rules × 6 scenarios = **18 tasks, 1 CPU, 4 GB, 30 min each**, plus the existing analysis job (`msg_compare.py`, extended by per-round off-target bp and template bp). **Acceptance (validity):** all runs complete with the four outputs; settings identical to the controls; every round's target source recorded. **Reported:** per round, genuine vs off-target template bp and recruited reads (paralog/homolog growth across rounds), recruitment precision/recall, final flank metrics, wall time and template size.
