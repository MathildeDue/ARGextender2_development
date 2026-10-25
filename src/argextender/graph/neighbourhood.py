"""ARG segments of an assembly graph and their one-link neighbourhood (M-sg, plan §7.2).

**ARG segments.** A segment is an ARG segment if a seed reference aligns to
it at the candidate-hit criterion (>= 90% identity, spec §3.1) over at least
`min_bp` (100) bases **and** more than the graph's link overlap (87 bp for
k = 87). The second condition matters: neighbouring segments share one
overlap (k-mer) with the ARG segment, so every neighbour carries up to 87 bp
of gene sequence; those must not count as ARG segments. Partial overlaps are
kept (a gene split over several segments, e.g. an allele bubble, gives
several ARG segments, each recording which part of the gene it holds).
Alignment: the local gapless aligner of `arg_hits` (synthetic testing only;
the indel-aware aligner for real data is decided before CAMI, see
docs/planning/05_minimap2_validation.md).

**Neighbourhood.** The ARG segments plus every segment within `depth` links
(default 1). Each is written **as its own sequence**, exactly as in the graph:
no joining across links, so contexts that meet at a branch are never combined
into one sequence. The report records where combining would have been
ambiguous: branching ends (more than one neighbour at an ARG-segment end),
allele bubbles (parallel ARG segments with the same neighbours), segments
linked to both ends of an ARG segment (repeats), disconnected ARG segments,
and segments carrying more than one seed.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from argextender.arg_hits import local_hit
from argextender.eval.metrics import CANDIDATE_IDENTITY, MIN_HIT_BP
from argextender.graph.gfa import Graph


@dataclass(frozen=True)
class ArgSegment:
    segment: str
    seed: str
    identity: float
    aligned_bp: int
    gene_start: int  # 0-based, half-open, gene coordinates
    gene_end: int
    gene_length: int
    strand: str

    @property
    def gene_coverage(self) -> float:
        return (self.gene_end - self.gene_start) / self.gene_length

    @property
    def partial(self) -> bool:
        return self.gene_end - self.gene_start < self.gene_length


@dataclass
class Neighbourhood:
    arg_segments: list[ArgSegment]
    segments: list[str]  # ARG segments first, then neighbours, each once
    roles: dict[str, str]  # segment -> "arg" | "neighbour"
    branching_ends: dict[str, dict[str, int]] = field(default_factory=dict)  # ARG segment -> {end: neighbours}
    bubbles: list[tuple[str, ...]] = field(default_factory=list)
    repeats: list[str] = field(default_factory=list)  # segments linked to both ends of one ARG segment
    disconnected: list[str] = field(default_factory=list)
    multi_seed_segments: list[str] = field(default_factory=list)

    @property
    def ambiguous(self) -> bool:
        """Whether any join across the neighbourhood would be ambiguous (branch, bubble or repeat)."""
        branched = any(n > 1 for ends in self.branching_ends.values() for n in ends.values())
        return branched or bool(self.bubbles) or bool(self.repeats)


def find_arg_segments(
    graph: Graph,
    seeds: list[tuple[str, str]],
    min_identity: float = CANDIDATE_IDENTITY,
    min_bp: int = MIN_HIT_BP,
) -> list[ArgSegment]:
    """Segments carrying (part of) a seed: >= min_identity over >= min_bp and more than one link overlap."""
    floor = max(min_bp, graph.max_overlap + 1)
    out = []
    for name in sorted(graph.segments, key=_natural):
        seq = graph.segments[name].sequence
        for seed_name, gene in seeds:
            hit = local_hit(seq, gene, min_identity, floor)
            if hit is None or hit.contig_end - hit.contig_start < floor:
                continue
            out.append(
                ArgSegment(
                    name,
                    seed_name.split()[0],
                    round(hit.identity, 4),
                    hit.contig_end - hit.contig_start,
                    hit.gene_start,
                    hit.gene_end,
                    len(gene),
                    hit.strand,
                )
            )
    return out


def neighbourhood(graph: Graph, arg_segments: list[ArgSegment], depth: int = 1, min_length: int = 0) -> Neighbourhood:
    """ARG segments and the segments within `depth` links of them (neighbours shorter than min_length dropped)."""
    args = sorted({a.segment for a in arg_segments}, key=_natural)
    roles = {s: "arg" for s in args}
    frontier = set(args)
    for _ in range(depth):
        nxt = set()
        for s in frontier:
            nxt |= graph.neighbours(s)
        nxt -= set(roles)
        for s in nxt:
            if len(graph.segments[s].sequence) >= min_length:
                roles[s] = "neighbour"
        frontier = {s for s in nxt if s in roles}
    result = Neighbourhood(
        arg_segments, [*args, *sorted((s for s in roles if roles[s] == "neighbour"), key=_natural)], roles
    )
    for s in args:
        ends = graph.ends(s)
        result.branching_ends[s] = {end: len(ends[end]) for end in ("left", "right")}
        if not ends["left"] and not ends["right"]:
            result.disconnected.append(s)
        both = {n for n, _ in ends["left"]} & {n for n, _ in ends["right"]}
        result.repeats.extend(sorted(both - {s}, key=_natural))
    # allele bubbles: ARG segments with identical neighbour sets (parallel branches of one gene)
    by_neighbours: dict[frozenset[str], list[str]] = {}
    for s in args:
        by_neighbours.setdefault(frozenset(graph.neighbours(s)), []).append(s)
    result.bubbles = [tuple(v) for k, v in by_neighbours.items() if len(v) > 1 and k]
    seeds_per_segment: dict[str, set[str]] = {}
    for a in arg_segments:
        seeds_per_segment.setdefault(a.segment, set()).add(a.seed)
    result.multi_seed_segments = sorted((s for s, v in seeds_per_segment.items() if len(v) > 1), key=_natural)
    return result


def write_targets(graph: Graph, hood: Neighbourhood, path: Path) -> None:
    """The neighbourhood as KMA templates: one record per segment, its sequence unchanged (never joined)."""
    path.write_text("".join(f">seg_{s}_{hood.roles[s]}\n{graph.segments[s].sequence}\n" for s in hood.segments))


def _natural(name: str) -> tuple[int, str]:
    return (int(name), "") if name.isdigit() else (1 << 30, name)
