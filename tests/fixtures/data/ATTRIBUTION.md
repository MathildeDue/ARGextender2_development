# Attribution

`panres2_filtered_subset20.fasta` contains 20 unmodified gene sequences (`pan_27` and 19 decoys); `panres2_filtered_subset_m2.fasta` contains the same 20 plus a panel of 7 unmodified pan_27 alleles and homologs (87–99.9% identity) from `panres2_filtered_gene_sequences.fasta` (11,478 genes; SHA-256 `c8dd6a93b1a479eb58e3bfcc2ade8368d6235ce8cd78fde5905cf29f556d12ab`). That file is in `prerequisites/manual_panres/` of https://github.com/MathildeDue/ARGprofiler_human_microbiome (Apache License 2.0; repository head `fcb575fba5e9e39ff0e6fcb378992e655acb4880`). It is PanRes v2.0 without E. coli homologs.

PanRes is published on Zenodo (concept DOI [10.5281/zenodo.8055115](https://doi.org/10.5281/zenodo.8055115)) and described at https://panres.rambio.dk/. Its releases are distributed under CC BY 4.0.

The selection rule is in `../make_db_subset.py`. The subset is used only for synthetic development fixtures, never for scientific claims.

`oracle_pan_27.mapstat.filtered`: a synthetic file in the format of ARGprofiler's `<sample>.mapstat.filtered` (KMA mapstat header, column header and derived columns of `mapstatFilters.R`) that lists only `pan_27`, the M2 fixtures' seed ARG. It stands in for upstream detection, which the fixtures do not have (oracle seed approximation, plan §10.5); the counts are copied from a KMA 1.6.18 mapstat row and carry no meaning.
