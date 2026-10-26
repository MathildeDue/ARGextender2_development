"""ARG loci in reference genomes from minimap2 alignments of PanRes genes (evaluation spec §3.6).

The genes (queries) are aligned to the genomes (targets); every alignment is a hit. Overlapping hits on
one genome sequence and strand-independent are merged into a **locus**. A locus is *assigned* to the
PanRes gene of its best hit (highest identity x gene coverage) if that hit has >= 90% identity over
>= 90% of the gene and covers >= 90% of the locus; otherwise it is *unassigned* (fragments, truncated
copies, divergent homologs) and reported separately. An assigned locus is *ambiguous* if the best hit
of another PanRes cluster scores within 1 percentage point of the best.

Identity is minimap2's BLAST-like identity: matching bases / alignment block length (gaps included).
Coordinates are 1-based inclusive, as in the evaluation truth files.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field

ASSIGN_IDENTITY = 0.90
ASSIGN_GENE_COVERAGE = 0.90
ASSIGN_LOCUS_COVERAGE = 0.90
AMBIGUITY_MARGIN = 0.01  # identity x coverage, between the best hits of two clusters
# minimap2 options for genes (queries) against genomes (targets): asm20 tolerates ~80% identity;
# -p 0.1 / -N 1000 keep the weaker copies of a gene in other places (a 90% homolog scores far below the
# exact copy and is dropped at minimap2's default -p 0.8); -c gives base-level identity.
MINIMAP2_ANNOTATE = ("-c", "-x", "asm20", "-p", "0.1", "-N", "1000", "--secondary=yes")


@dataclass(frozen=True)
class Hit:
    gene: str
    gene_length: int
    gene_start: int  # 0-based, half-open (PAF)
    gene_end: int
    strand: str
    sequence: str
    sequence_length: int
    start: int  # 1-based inclusive on the genome sequence
    end: int
    matches: int
    block: int

    @property
    def identity(self) -> float:
        return self.matches / self.block if self.block else 0.0

    @property
    def gene_coverage(self) -> float:
        return (self.gene_end - self.gene_start) / self.gene_length if self.gene_length else 0.0

    @property
    def score(self) -> float:
        return self.identity * self.gene_coverage


@dataclass
class Locus:
    id: str
    sequence: str
    start: int
    end: int
    hits: list[Hit] = field(default_factory=list)
    status: str = "unassigned"  # assigned | ambiguous | unassigned
    best: Hit | None = None
    cluster: str | None = None
    runner_up_cluster: str | None = None
    runner_up_score: float | None = None
    reason: str = ""

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def parse_paf(lines: Iterable[str]) -> list[Hit]:
    out = []
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        out.append(
            Hit(
                f[0],
                int(f[1]),
                int(f[2]),
                int(f[3]),
                f[4],
                f[5],
                int(f[6]),
                int(f[7]) + 1,
                int(f[8]),
                int(f[9]),
                int(f[10]),
            )
        )
    return out


def build_loci(hits: Iterable[Hit], clusters: Mapping[str, str], prefix: str = "L") -> list[Locus]:
    """Merge overlapping hits per genome sequence into loci and classify each locus."""
    by_seq: dict[str, list[Hit]] = {}
    for h in hits:
        by_seq.setdefault(h.sequence, []).append(h)
    loci: list[Locus] = []
    for seq in sorted(by_seq):
        current: Locus | None = None
        for h in sorted(by_seq[seq], key=lambda x: (x.start, x.end)):
            if current is not None and h.start <= current.end:
                current.end = max(current.end, h.end)
                current.hits.append(h)
            else:
                current = Locus(f"{prefix}{len(loci) + 1}", seq, h.start, h.end, [h])
                loci.append(current)
    for locus in loci:
        classify(locus, clusters)
    return loci


def classify(locus: Locus, clusters: Mapping[str, str]) -> None:
    ranked = sorted(locus.hits, key=lambda h: (-h.score, h.gene))
    best = ranked[0]
    locus.best = best
    locus.cluster = clusters.get(best.gene)
    spans = (min(best.end, locus.end) - max(best.start, locus.start) + 1) / locus.length
    if best.identity < ASSIGN_IDENTITY or best.gene_coverage < ASSIGN_GENE_COVERAGE:
        locus.status, locus.reason = (
            "unassigned",
            (f"best hit {best.gene}: identity {best.identity:.4f}, gene coverage {best.gene_coverage:.4f}"),
        )
        return
    if spans < ASSIGN_LOCUS_COVERAGE:
        locus.status, locus.reason = "unassigned", f"best hit covers {spans:.2f} of the locus"
        return
    other = next((h for h in ranked if clusters.get(h.gene) != locus.cluster), None)
    if other is not None:
        locus.runner_up_cluster, locus.runner_up_score = clusters.get(other.gene), other.score
    if other is not None and best.score - other.score < AMBIGUITY_MARGIN:
        locus.status, locus.reason = (
            "ambiguous",
            (f"{locus.cluster} {best.score:.4f} vs {locus.runner_up_cluster} {other.score:.4f}"),
        )
        return
    locus.status = "assigned"
