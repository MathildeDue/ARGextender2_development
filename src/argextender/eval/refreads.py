"""Recruited-read evaluation against reference genomes (CAMI): on/off-target recruitment and the frontier.

Two independent sources of truth per read:
  * the genome of origin from CAMI's `reads_mapping.tsv.gz` (`genome_id`, e.g. ASV213.6 or the human hASV1.0);
  * the position from minimap2 placement of the recruited reads only (`MINIMAP2_READS`), primary
    alignment; mapping quality 0 (equally good elsewhere) is labelled ambiguous.

Categories (first that applies):
  human               CAMI genome is the excluded human genome
  unplaced            no alignment to the sample's microbial genomes
  ambiguous           primary alignment with mapping quality 0
  target_5kb          within 5 kb of a recoverable target ARG locus
  target_20kb         within 5-20 kb of one
  target_genome_far   on a sequence of a genome that carries a recoverable target, farther away
  nontarget_arg_5kb   within 5 kb of a non-target ARG locus (homolog, other cluster, unassigned)
  other               elsewhere in the sample's genomes

Precision at W = reads within W of a recoverable target / recruited reads. The frontier is the reach of
recruited reads into each target's flanks: from the gene end outwards, consecutive reads at most 500 bp
apart (as for the fixtures), on the target's own sequence.
"""

from __future__ import annotations

import gzip
from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path

from argextender.eval.refscore import Locus

MINIMAP2_READS = ("-x", "sr", "--secondary=no")
HUMAN_PREFIX = "hASV"
NEAR_BP = 5_000
FAR_BP = 20_000
FRONTIER_GAP = 500
CATEGORIES = (
    "target_5kb",
    "target_20kb",
    "target_genome_far",
    "nontarget_arg_5kb",
    "other",
    "ambiguous",
    "unplaced",
    "human",
)


@dataclass(frozen=True)
class Placement:
    accession: str
    start: int  # 1-based inclusive
    end: int
    mapq: int


def read_placements(paf_lines: Iterable[str]) -> dict[str, Placement]:
    """Primary alignment per read from minimap2 PAF (tp:A:P)."""
    out: dict[str, Placement] = {}
    for line in paf_lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12 or "tp:A:P" not in f[12:]:
            continue
        out.setdefault(f[0], Placement(f[5], int(f[7]) + 1, int(f[8]), int(f[11])))
    return out


def read_origins(mapping: Path, names: set[str]) -> dict[str, str]:
    """CAMI genome of each named read (streams reads_mapping.tsv.gz once)."""
    out = {}
    with gzip.open(mapping, "rt") as h:
        for line in h:
            if line.startswith("#"):
                continue
            rid, genome = line.split("\t", 2)[:2]
            if rid in names:
                out[rid] = genome
    return out


def distance(p: Placement, lc: Locus) -> int:
    return max(0, max(p.start, lc.start) - min(p.end, lc.end))


class ReadClassifier:
    def __init__(self, loci: list[Locus], seq_genome: Mapping[str, str]) -> None:
        self.targets = [lc for lc in loci if lc.target and lc.recoverable and lc.status == "assigned"]
        self.others = [lc for lc in loci if not lc.target]
        self.by_acc_t: dict[str, list[Locus]] = {}
        self.by_acc_o: dict[str, list[Locus]] = {}
        for lc in self.targets:
            self.by_acc_t.setdefault(lc.accession, []).append(lc)
        for lc in self.others:
            self.by_acc_o.setdefault(lc.accession, []).append(lc)
        self.target_genomes = {seq_genome.get(lc.accession, "") for lc in self.targets}
        self.seq_genome = seq_genome

    def category(self, name: str, p: Placement | None, cami_genome: str | None) -> str:
        if cami_genome is not None and cami_genome.startswith(HUMAN_PREFIX):
            return "human"
        if p is None:
            return "unplaced"
        if p.mapq == 0:
            return "ambiguous"
        d = min((distance(p, lc) for lc in self.by_acc_t.get(p.accession, [])), default=None)
        if d is not None and d <= NEAR_BP:
            return "target_5kb"
        if d is not None and d <= FAR_BP:
            return "target_20kb"
        if self.seq_genome.get(p.accession) in self.target_genomes:
            return "target_genome_far"
        if any(distance(p, lc) <= NEAR_BP for lc in self.by_acc_o.get(p.accession, [])):
            return "nontarget_arg_5kb"
        return "other"

    def frontier(self, reads: Iterable[Placement]) -> dict[tuple[str, str], int]:
        """Reach (bp beyond the gene end) of chained reads into each target's flanks (gene orientation)."""
        by_acc: dict[str, list[Placement]] = {}
        for p in reads:
            if p.accession in self.by_acc_t and p.mapq > 0:
                by_acc.setdefault(p.accession, []).append(p)
        out = {}
        for lc in self.targets:
            mine = by_acc.get(lc.accession, [])
            for direction in ("right", "left"):
                spans = sorted(
                    (max(0, p.start - lc.end), p.end - lc.end)
                    if direction == "right"
                    else (max(0, lc.start - p.end), lc.start - p.start)
                    for p in mine
                )
                reach = 0
                for d0, d1 in spans:
                    if d1 <= 0:
                        continue
                    if d0 > reach + FRONTIER_GAP:
                        break
                    reach = max(reach, d1)
                side = (
                    ("down" if direction == "right" else "up")
                    if lc.strand == "+"
                    else ("up" if direction == "right" else "down")
                )
                out[(lc.id, side)] = reach
        return out


def read_set_metrics(
    names: set[str],
    placements: Mapping[str, Placement],
    origins: Mapping[str, str],
    cls: ReadClassifier,
    prefix: str,
) -> dict[str, object]:
    """Counts per category, precision at 5 / 20 kb, placement consistency with the CAMI genome, frontier."""
    cats = Counter(cls.category(n, placements.get(n), origins.get(n)) for n in names)
    n = len(names)
    out: dict[str, object] = {f"{prefix}_reads": n}
    out.update({f"{prefix}_{c}": cats.get(c, 0) for c in CATEGORIES})
    near = cats.get("target_5kb", 0)
    out[f"{prefix}_precision_5kb"] = round(near / n, 4) if n else ""
    out[f"{prefix}_precision_20kb"] = round((near + cats.get("target_20kb", 0)) / n, 4) if n else ""
    placed = [x for x in names if x in placements and x in origins and placements[x].mapq > 0]
    agree = sum(1 for x in placed if cls.seq_genome.get(placements[x].accession) == origins[x])
    out[f"{prefix}_placement_agrees_with_cami"] = round(agree / len(placed), 4) if placed else ""
    fr = cls.frontier(placements[x] for x in names if x in placements)
    vals = list(fr.values())
    out[f"{prefix}_frontier_mean_bp"] = round(sum(vals) / len(vals), 1) if vals else 0
    out[f"{prefix}_frontier_mean_capped_bp"] = round(sum(min(v, 5000) for v in vals) / len(vals), 1) if vals else 0
    out[f"{prefix}_targets_reached_1kb_both_sides"] = sum(
        1 for lc in cls.targets if min(fr.get((lc.id, "up"), 0), fr.get((lc.id, "down"), 0)) >= 1000
    )
    return out
