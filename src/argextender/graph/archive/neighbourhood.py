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

**Target policies.** `component` (the default, decided 2026-10-26, plan D48):
every segment of every connected component that contains an ARG segment,
with all branches and orientations, so newly extended regions can recruit
reads further out in the next round. `one-link` (control): the ARG segments
plus every segment within `depth` links (default 1). Components without an
ARG segment are excluded and counted. Each segment is written **as its own
sequence**, exactly as in the graph:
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
    policy: str = "one-link"
    distance: dict[str, int] = field(default_factory=dict)  # selected segment -> links from the nearest ARG segment
    components_included: list[dict[str, int]] = field(default_factory=list)  # per ARG component: segments, bp, ...
    excluded_components: int = 0  # components without an ARG segment (or, one-link: segments beyond depth)
    excluded_segments: int = 0
    excluded_bp: int = 0
    branching_segments: list[str] = field(default_factory=list)  # selected segments with > 1 link at an end
    max_end_degree: int = 0
    repeat_suspects: list[str] = field(default_factory=list)  # selected non-ARG segments with depth >= 2x median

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


def components(graph: Graph) -> list[set[str]]:
    """Connected components (links in either direction), largest first, ties by first segment name."""
    parent = {s: s for s in graph.segments}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for link in graph.links:
        parent[find(link.a)] = find(link.b)
    groups: dict[str, set[str]] = {}
    for s in graph.segments:
        groups.setdefault(find(s), set()).add(s)
    return sorted(
        groups.values(),
        key=lambda c: (-sum(len(graph.segments[s].sequence) for s in c), min(_natural(s) for s in c)),
    )


def link_distances(graph: Graph, sources: set[str], limit: int | None = None) -> dict[str, int]:
    """Breadth-first number of links from the nearest source segment (up to `limit` links)."""
    dist = {s: 0 for s in sources}
    frontier = sorted(sources, key=_natural)
    while frontier and (limit is None or dist[frontier[0]] < limit):
        nxt = []
        for s in frontier:
            for n in sorted(graph.neighbours(s), key=_natural):
                if n not in dist:
                    dist[n] = dist[s] + 1
                    nxt.append(n)
        frontier = nxt
    return dist


def neighbourhood(
    graph: Graph, arg_segments: list[ArgSegment], depth: int = 1, min_length: int = 0, policy: str = "one-link"
) -> Neighbourhood:
    """Target segments for one policy: `one-link` (within `depth` links) or `component` (whole ARG components).

    Order: ARG segments, then by link distance from the nearest ARG segment, then by segment name
    (deterministic). `min_length` drops short non-ARG segments (one-link only; 0 keeps all).
    """
    if policy not in ("one-link", "component"):
        raise ValueError(f"unknown graph policy {policy!r}")
    args = sorted({a.segment for a in arg_segments}, key=_natural)
    arg_set = set(args)
    dist = link_distances(graph, arg_set, None if policy == "component" else depth)
    roles = {s: "arg" for s in args}
    other = "component" if policy == "component" else "neighbour"
    for s in dist:
        if s not in roles and (policy == "component" or len(graph.segments[s].sequence) >= min_length):
            roles[s] = other
    ordered = [*args, *sorted((s for s in roles if s not in arg_set), key=lambda s: (dist[s], _natural(s)))]
    result = Neighbourhood(arg_segments, ordered, roles, policy=policy, distance={s: dist[s] for s in ordered})
    chosen = set(ordered)
    for comp in components(graph):
        if comp & arg_set:
            kept = comp & chosen
            result.components_included.append(
                {
                    "segments": len(comp),
                    "bp": sum(len(graph.segments[s].sequence) for s in comp),
                    "arg_segments": len(comp & arg_set),
                    "selected_segments": len(kept),
                    "links": sum(1 for lk in graph.links if lk.a in comp),
                }
            )
            left_out = comp - kept
        else:
            result.excluded_components += 1
            left_out = comp
        result.excluded_segments += len(left_out)
        result.excluded_bp += sum(len(graph.segments[s].sequence) for s in left_out)
    for s in ordered:
        ends = graph.ends(s)
        degree = max(len(ends["left"]), len(ends["right"]))
        result.max_end_degree = max(result.max_end_degree, degree)
        if degree > 1:
            result.branching_segments.append(s)
    depths = sorted(graph.segments[s].depth or 0.0 for s in ordered if s not in arg_set)
    if depths:
        median = depths[len(depths) // 2]
        result.repeat_suspects = [
            s for s in ordered if s not in arg_set and median > 0 and (graph.segments[s].depth or 0.0) >= 2 * median
        ]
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
