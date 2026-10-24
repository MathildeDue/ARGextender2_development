# Vendored ARGextender baseline

These files are **unmodified copies** of the original Perl ARGextender. They are the scientific baseline for ARGextender 2.0 and must never be edited. `tests/test_legacy_vendored.py` checks them against `checksums.sha256`. The instrumented variant is produced at run time from `patches/keep_intermediates.patch` in a separate work directory.

| File | Source repository | Path in source | Commit that last changed the file | SHA-256 |
|---|---|---|---|---|
| `human_microbiome/targetAsm.pl` (primary baseline) | https://github.com/MathildeDue/ARGprofiler_human_microbiome | `prerequisites/ARGextender/targetAsm.pl` | `d1b6a1529540ec01488da730dfd4f58b65878464` (2026-05-06, "Changed the fqgrep command to a perl function") | `585a3b1986f9890b5cc7d5bedc5118a8ad8a3aa442276a34396d3fa7f4d5ed8a` |
| `original/targetAsm.pl` (secondary reference) | https://github.com/genomicepidemiology/ARGprofiler | `prerequisites/ARGextender/targetAsm.pl` | `8922646ef36d4a701fed612bc8a7ed355b9ae213` (2023-12-07, "Add possibilty to provide number of threads to ARGextender") | `257eeac6877b536b87f48123aac6436343c0d50d1252a18f5cba2d093a0e9443` |

Copied on 2026-10-21 from the repository heads `fcb575fba5e9e39ff0e6fcb378992e655acb4880` (human microbiome) and `221865b59d1a1356563ff8bc9b0033ad7bf184e9` (original).

**Licence:** both repositories are licensed under the Apache License 2.0; the licence text is in `LICENSE` (copied from `genomicepidemiology/ARGprofiler`; identical in both repositories).

**Tool versions pinned by the human-microbiome pipeline** (`env/argextender.yaml`): `kma=1.4.9`, `spades=3.15.5`, `perl` (unpinned). The original script additionally needs the DTU `fqgrep` 0.0.3 (genomicepidemiology channel), which is not installed; running it is out of scope for M1.

**Pipeline invocation** (`rules/analysis_paired_read.smk`, rule `ARG_extender_paired_reads`):

```
perl prerequisites/ARGextender/targetAsm.pl 25 {threads} {out_prefix} prerequisites/db_panres/panres_genes.fa R1.dedup.fastq R2.dedup.fastq singleton.dedup.fastq
```

**Not vendored:** `corrected/targetAsm_stopfix.pl` is a separately named comparator derived from `human_microbiome/targetAsm.pl` by the one-line stopping correction in `patches/stop_rule_fix.patch` (see `corrected/README.md`). It has its own checksum file (`corrected/checksums.sha256`) and is never used as the baseline.

