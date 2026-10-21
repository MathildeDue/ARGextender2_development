"""Build the 20-gene PanRes subset used by the synthetic test fixtures.

The subset is committed (tests/fixtures/data/panres2_filtered_subset20.fasta);
this script documents how it was made and can rebuild it from the full
`panres2_filtered` files of the ARGprofiler_human_microbiome repository
(prerequisites/manual_panres/).

Selection (deterministic):
* the fixture ARG, pan_27 (blaCTX-M-15, gene cluster pan_cl2493);
* 19 decoys: in order of increasing pan number, the first genes of length
  500-2500 bp whose gene cluster differs from pan_cl2493 and from every decoy
  already chosen.

Usage: python make_db_subset.py FASTA METADATA_TSV OUT_FASTA
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

ARG_ID = "pan_27"
N_DECOYS = 19
MIN_LEN, MAX_LEN = 500, 2500


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = ""
    with path.open() as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif line:
                seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def select(seqs: dict[str, str], clusters: dict[str, str]) -> list[str]:
    used = {clusters[ARG_ID]}
    chosen = [ARG_ID]
    for gene in sorted(seqs, key=lambda g: int(g.split("_")[1])):
        if len(chosen) == N_DECOYS + 1:
            break
        if gene == ARG_ID or clusters[gene] in used:
            continue
        if MIN_LEN <= len(seqs[gene]) <= MAX_LEN:
            chosen.append(gene)
            used.add(clusters[gene])
    return chosen


def main(fasta: str, metadata: str, out: str) -> None:
    seqs = read_fasta(Path(fasta))
    with open(metadata, newline="") as handle:
        clusters = {row["Gene_Name"]: row["Gene_Cluster"] for row in csv.DictReader(handle, delimiter="\t")}
    with open(out, "w") as handle:
        for gene in select(seqs, clusters):
            handle.write(f">{gene}\n")
            seq = seqs[gene]
            for i in range(0, len(seq), 60):
                handle.write(seq[i : i + 60] + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:4])
