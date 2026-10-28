"""The frozen CAMI truth directory (slurm/cami_truth_prepare.py, cami_truth_annotate.py) as scoring input."""

from __future__ import annotations

import gzip
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, replace
from pathlib import Path

from argextender.eval.annotate import Hit, parse_paf
from argextender.eval.refscore import FLANK_CAP, Locus


@dataclass
class CamiTruth:
    directory: Path
    loci: list[Locus]
    seq_genome: dict[str, str]  # accession -> CAMI genome ID (ASV)
    seq_length: dict[str, int]
    genome_files: list[Path]


def rows(path: Path) -> list[dict[str, str]]:
    lines = path.read_text().splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, x.split("\t"), strict=True)) for x in lines[1:]]


def load_truth(
    directory: Path, seeds: Iterable[str] | None = None, clusters: Mapping[str, str] | None = None
) -> CamiTruth:
    """The frozen truth, with each locus's identity to its closest seed (if `seeds` are given).

    With `clusters` (PanRes gene -> cluster) the targets are recomputed for these seeds: a locus is a
    target if it is assigned or ambiguous and its cluster is a seed's cluster (spec §3.6), so runs with
    different seeds are each scored against their own targets. Without it, the frozen `target` labels
    of the annotation (made with the seeds of the truth build) are used.
    """
    seqs = rows(directory / "sequences.tsv")
    loci = []
    for r in rows(directory / "annotation" / "loci.tsv"):
        loci.append(
            Locus(
                r["locus"],
                r["accession"],
                int(r["start"]),
                int(r["end"]),
                r["strand"],
                r["cluster"],
                r["status"],
                r["target"] == "1",
                r["recoverable"] == "1",
                int(r["gsa_up_bp"]),
                int(r["gsa_down_bp"]),
                int(r["unique_up_bp"] or FLANK_CAP),
                int(r["unique_down_bp"] or FLANK_CAP),
                shared_context=int(r.get("identical_copies") or 0) > 0
                or bool(r.get("shared_up") or r.get("shared_down")),
            )
        )
    if seeds is not None:
        seed_set = {s.split()[0] for s in seeds}
        loci = with_seed_identity(loci, directory, seed_set)
        if clusters is not None:
            seed_clusters = {clusters[s] for s in seed_set if s in clusters}
            loci = [replace(lc, target=lc.status != "unassigned" and lc.cluster in seed_clusters) for lc in loci]
    return CamiTruth(
        directory,
        loci,
        {r["accession"]: r["asv"] for r in seqs},
        {r["accession"]: int(r["length"]) for r in seqs},
        sorted((directory / "genomes").iterdir()),
    )


def with_seed_identity(loci: list[Locus], directory: Path, seeds: set[str]) -> list[Locus]:
    """Each locus's identity to its closest detected seed (whole-gene hits, >= 90% gene coverage)."""
    by_acc: dict[str, list[Hit]] = {}
    with gzip.open(directory / "annotation" / "panres_vs_genomes.paf.gz", "rt") as h:
        for hit in parse_paf(h):
            if hit.gene in seeds and hit.gene_coverage >= 0.9:
                by_acc.setdefault(hit.sequence, []).append(hit)
    out = []
    for lc in loci:
        ids = [x.identity for x in by_acc.get(lc.accession, []) if x.start <= lc.end and x.end >= lc.start]
        out.append(replace(lc, seed_identity=round(max(ids), 4) if ids else None))
    return out
