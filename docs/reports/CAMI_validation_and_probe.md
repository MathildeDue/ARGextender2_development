# CAMI sample_4: scorer validation (job 1) and resource probe (job 2)

2026-10-28 · Validation jobs 182012, 182018, 182022, **182024 (final, passed)** · Probe job 182013 · Upstream ARGprofiler outputs, CAMI raw data, the Perl scripts and historical results were only read.

## Job 1: validation against the real sample_4 genomes (`runs/cami/validation_182024/`)

| Check | Result |
|---|---|
| (a) GSA windows (≤ 10 kb each side, cut inside the GSA contig) around every recoverable target | **187/187** exact: whole flank correct, 0 incorrect, 0 unscored |
| (b) contigs cut from the genomes around every recoverable target (random flank lengths and orientation): exact / chimera (600 foreign bp) / two substitutions in one window / N gap | **180/180** each, exact to the base |
| … of these, credited to an identical copy with exactly the same values | 111–114 per type (63%), as expected from the truth: 153 of 188 targets have identical copies |
| (c) read placement, 100,000 pairs | **99.97%** of placed non-human reads with MAPQ > 0 agree with CAMI's genome of origin (153,805 vs 40); **21.7% MAPQ 0** (ambiguous, labelled, never attributed); 1.3% human |
| resources | 3 min 13 s, 4.7 GB peak, 1.2 GB on disk (minimap2 index 1.6 GB apparent) |

**Corrections made during validation.** Each is tested and documented in `planning/11_CAMI_evaluation.md` §5.
1. **Tandem same-family genes on one contig are now each assessed.** Before, one was credited per contig and family, the fixture rule. This affected 82 GSA windows and about 44 cases per type in the first run.
2. **Expected values derived per base from the construction.** This covers foreign bases that happen to continue the genome, Ns in draft genomes, and flanks running past a draft sequence end. The scorer's definitions did not change.
3. **Tie-break for equal correct flank between identical copies.** The order is now: longer alignment on the contig (evidence of origin), then fewer incorrect bases, then identity, then locus order. A first version that put "fewer incorrect" first rewarded copies whose draft sequence ends early; the 3rd run showed this and it was corrected.

**Can placements be evaluated reliably?**
- **Contigs: yes.** Correct flank, incorrect joins, N gaps and draft-sequence ends are reproduced exactly on the real genomes. With identical copies, the credit can go to any copy that scores identically; values are unaffected, and the unique-distance column says how much of a flank is attributable to one genome.
- **Reads: yes for the 78% with a unique placement.** 21.7% of reads are ambiguous (MAPQ 0) and must be reported as a separate category: precision computed on all recruited reads counts them as neither on- nor off-target.
- **Recall:** only *relative* recall is available (to the union of on-target reads recruited by any arm). **Absolute recall** (of all reads in the sample within 5 kb of a target) is not computed, because it would need all 33 M reads placed.

## Job 2: resource probe, A-scaffold, 2 recruitment rounds (`runs/cami/182013/`)

| | |
|---|---|
| wall time | **7 min 10 s** (job); 6 min 30 s in the workflow |
| … reading and validating 16.6 M read pairs | ≈ 3.5 min |
| … writing the renamed read copies | ≈ 1 min |
| … per recruitment round (KMA pass over all reads + SPAdes on the pool + selection) | **≈ 48 s** each (rounds 1 and 2) |
| … final outputs (D34 annotation against complete PanRes, tables) | 41 s |
| **peak memory** | **17.9 GB** (the Python process holding the reads; KMA and SPAdes stayed below it) |
| CPU use | 290 CPU s in tools over 390 s wall with 16 CPUs: tools barely parallel at this size |
| **storage** | **6.4 GB** (renamed read copies, 9.5 GB apparent) + **14–20 MB per round** |
| read pool | round 1: 43,899 direct + 5,193 rescued = 49,092 reads (104 seeds, 85 kb); round 2: 63,064 + 6,080 = 69,144 (targets 127.6 kb); 69,716 distinct reads recruited |
| assemblies | 176 → 244 scaffolds; 129 → 123 selected (127.6 → 157.1 kb) |

**What the probe does and does not tell** (A-scaffold is not representative of every arm):
- **Fixed costs:** read loading (≈ 18 GB, ≈ 4.5 min) and storage (≈ 6.4 GB) are the same for every arm.
- **A-graph:** whole-component targets can grow round by round (F2: 13 kb → 24 kb), giving larger pools and assemblies than A-scaffold.
- **B(3):** in rounds without assembly, the KMA templates include the whole active pool as reads (≈ 50–70 k reads now, possibly hundreds of thousands later). Each pass then indexes and maps against a much larger template set.
- **C:** its pool never resets. Templates grow with every round, and the single final SPAdes assembly gets the largest pool of all arms. Both are unmeasured: memory and runtime of C carry the most uncertainty.

## Proposed adjustments

| | Was | Proposed | Reason |
|---|---|---|---|
| A-graph, A-scaffold, B(3) | 16 CPU, 96 GB, 24 h | **8 CPU, 64 GB, 12 h** | 17.9 GB fixed + pools of 10⁵ reads; tools use < 2 CPUs at this size; 15 rounds ≈ 20–60 min for A-scaffold, generous headroom for A-graph/B |
| C | 16 CPU, 96 GB, 24 h | **8 CPU, 96 GB, 24 h** | unmeasured growth of templates and of the final assembly |
| Evaluation (job 4) | 8 CPU, 48 GB, 6 h | **8 CPU, 32 GB, 4 h** | validation used 4.7 GB for 100 k pairs; the evaluation places only recruited reads |

No pipeline setting needs to change. The scorer changes above are made and tested.

## Ready for the 15-round pilot?

**Yes**, subject to your approval. The ground truth, contig scoring and read placement are validated on the real sample. The workflow ran on the full 16.6 M-pair sample within the probe's limits.

Pilot commands (A-graph and B(3) with `legacy-match` anchors):

```bash
j=$(sbatch --parsable --array=0-2 --cpus-per-task=8 --mem=64G --time=12:00:00 slurm/cami_pilot.sbatch 15 sample_4)
c=$(sbatch --parsable --array=3 --cpus-per-task=8 --mem=96G --time=24:00:00 slurm/cami_pilot.sbatch 15 sample_4)
# evaluation after both (writes runs/cami/evaluation_<j>/; reads the C run from the second job):
#   prepared as a follow-up once both job IDs are known (the evaluation script reads one runs directory)
```

**Note for the evaluation.** `cami_evaluate.py` reads all arms from one directory (`runs/cami/<job>/`). With two submissions (different resources for C), the C run lands under its own job ID. Before job 4, either:
- the evaluation takes a second runs directory for C (a small code change), or
- all four tasks are submitted in one array with the larger request (8 CPU, 96 GB, 24 h).

**Recommendation:** one array with 8 CPU, 96 GB, 24 h for all four arms. It is simpler, the evaluation needs no change, and the cost is only a larger reservation.
