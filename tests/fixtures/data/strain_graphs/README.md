# Real SPAdes 3.15.5 graphs for the M-sg parser tests

Copied unchanged from the M3 parity runs (Slurm job 180829; Python `compat`, KMA 1.6.18, SPAdes 3.15.5 `--meta --only-assembler -k 21,33,55,87`, 27-gene fixture database), synthetic data only.

| File | Source round | Content |
|---|---|---|
| `F3_round000_strain_graph.gfa` | F3 two contexts, round 0 | ARG segment (879 bp) with two links at each end: the two contexts |
| `F4_round000_strain_graph.gfa` | F4 near-identical alleles, round 0 | ARG split into 4 segments: shared 376 + 499 bp, and a 175 bp bubble (one branch per allele); flanks of both contexts attach to the shared parts |
| `F4_round000_assembly_graph.gfa` | same round, final graph | the bubble collapsed: one 876 bp ARG segment |
| `F2_round003_strain_graph.gfa` | F2 IS-flanked plasmid, round 3 | the plateau round: a 2,250 bp ARG segment and a 258 bp segment linked to **both** of its ends (`3+ 5+`, `3+ 5-`), consistent with the IS repeat on both sides |
| `F4_round000_segments_vs_pan27_pan81.kma1.6.18.sam` | the 8 segments of `F4_round000_strain_graph.gfa` aligned by KMA 1.6.18 against `pan_27` + `pan_81` with the legacy selection flags and `-sam` (`kma -i segs.fa -o out -tmp -t_db seeds -ID 50 -na -nc -a -proxi -0.7 -t 1 -sam`) | parser fixture for KMA-based ARG-segment detection |
| `F6_round025_strain_graph.gfa` | F6 homologs and paralogs, round 25 (job 180838, task 9) | three components: the ARG context (13 kb) and two disconnected off-target ones, the 90% paralogous region and the 90% homolog gene (classified with `slurm/msg_graph_inventory.py`) |
