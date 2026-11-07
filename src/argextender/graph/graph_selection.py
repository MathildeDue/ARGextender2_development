"""Next-round recruitment targets from an assembly graph: Bandage anchors + NetworkX components (D56).

After each round's assembly the legacy scaffold selection still runs (it gives the four final outputs,
D39). In graph-target mode (profile `msg`) the **next round's targets** come from the round's
`strain_graph.gfa` (or `assembly_graph_with_scaffolds.gfa`, target source `final-graph`):

1. **Anchors.** `Bandage reduce --scope aroundblast --distance 0` BLASTs the seeds against the graph's
   segments (`argextender.graph.bandage`, default filters identity >= 90%, alignment >= 100 bp, D55);
   the segments with a hit are the ARG anchors.
2. **Components.** The GFA becomes an undirected `networkx.Graph`: one node per segment, one edge per
   link (orientation ignored). `nx.connected_components()` gives the components; **every component
   holding at least one anchor is kept whole**, with all its segments regardless of length or distance
   from the anchor. Components without an anchor are excluded (and counted).
3. **Targets.** Each kept segment is written unchanged as its own record (`>seg_<name>_<role>`, role
   `arg` for anchors, `component` for the rest), never joined, so contexts meeting at a branch are not
   combined. Order: anchors, then by link distance from the nearest anchor, then by segment name.

Diagnostics are recorded, never used to remove segments: branching ends at each anchor, allele bubbles
(anchors with identical neighbours), repeats (a segment linked to both ends of an anchor), anchors
without links, branching segments and the largest end degree, repeat suspects (non-anchor segments
with depth >= 2x the selection's median) and link distances.

If the graph is missing (SPAdes in `--sc` mode, or no assembly), malformed, or holds no anchor, the
round falls back to the scaffold targets and records why. Every round writes `next_targets.fasta` and
`targets_provenance.json`.
"""

from __future__ import annotations

import json
import shutil
from collections.abc import Iterable
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import networkx as nx

from argextender.assemble.spades import Assembly
from argextender.errors import ToolError
from argextender.extract.scaffolds import Selection
from argextender.graph.bandage import BandageReduce
from argextender.graph.gfa import Graph, GraphError, parse_gfa
from argextender.targets import read_fasta_records
from argextender.tools import sha256_file

TARGET_SOURCES = ("scaffolds", "strain-graph", "final-graph")
CONTIG_END_BP = 400  # schedule T: bases recruited to at each end of a selected contig
GRAPH_FILES = {"strain-graph": "strain_graph.gfa", "final-graph": "assembly_graph_with_scaffolds.gfa"}
Ends = dict[str, dict[str, set[tuple[str, str]]]]


# --- component selection -----------------------------------------------------------------------------


def natural(name: str) -> tuple[int, str]:
    """Segment names in numeric order (SPAdes names are numbers), other names after them."""
    return (int(name), "") if name.isdigit() else (1 << 30, name)


def to_networkx(graph: Graph) -> nx.Graph:
    """The GFA as an undirected graph: segments are nodes, links are edges (orientation ignored)."""
    g = nx.Graph()
    g.add_nodes_from(graph.segments)
    g.add_edges_from((link.a, link.b) for link in graph.links)
    return g


def end_index(graph: Graph) -> Ends:
    """Neighbours at each end of every segment: {segment: {'left'|'right': {(other, other end)}}}."""
    ends: Ends = {s: {"left": set(), "right": set()} for s in graph.segments}
    for link in graph.links:
        ends[link.a][link.a_end].add((link.b, link.b_end))
        ends[link.b][link.b_end].add((link.a, link.a_end))
    return ends


@dataclass
class ComponentSelection:
    anchors: list[str]  # the Bandage anchors, in name order
    segments: list[str]  # anchors first, then by link distance, then by name; each once
    roles: dict[str, str]  # segment -> "arg" | "component"
    distance: dict[str, int] = field(default_factory=dict)  # segment -> links from the nearest anchor
    components_included: list[dict[str, int]] = field(default_factory=list)  # per kept component
    excluded_components: int = 0
    excluded_segments: int = 0
    excluded_bp: int = 0
    branching_ends: dict[str, dict[str, int]] = field(default_factory=dict)  # anchor -> {end: neighbours}
    bubbles: list[tuple[str, ...]] = field(default_factory=list)
    repeats: list[str] = field(default_factory=list)
    disconnected: list[str] = field(default_factory=list)
    branching_segments: list[str] = field(default_factory=list)
    max_end_degree: int = 0
    repeat_suspects: list[str] = field(default_factory=list)

    @property
    def ambiguous(self) -> bool:
        """Whether joining across the selection would be ambiguous (branch, bubble or repeat at an anchor)."""
        branched = any(n > 1 for ends in self.branching_ends.values() for n in ends.values())
        return branched or bool(self.bubbles) or bool(self.repeats)


def select_components(graph: Graph, anchors: Iterable[str]) -> ComponentSelection:
    """Every connected component holding an anchor, whole; the rest excluded and counted."""
    anchor_set = set(anchors)
    unknown = sorted(anchor_set - set(graph.segments))
    if unknown:
        raise ValueError(f"anchors not in the graph: {', '.join(unknown[:5])}")
    g = to_networkx(graph)
    length = {s: len(seg.sequence) for s, seg in graph.segments.items()}
    components = sorted(
        nx.connected_components(g), key=lambda c: (-sum(length[s] for s in c), min(natural(s) for s in c))
    )
    kept = [c for c in components if c & anchor_set]
    chosen: set[str] = set().union(*kept)
    ordered_anchors = sorted(anchor_set, key=natural)
    dist: dict[str, int] = (
        {s: int(d) for s, d in nx.multi_source_dijkstra_path_length(g, anchor_set).items()} if anchor_set else {}
    )
    rest = sorted(chosen - anchor_set, key=lambda s: (dist[s], natural(s)))
    ordered = [*ordered_anchors, *rest]
    sel = ComponentSelection(
        ordered_anchors,
        ordered,
        {s: "arg" if s in anchor_set else "component" for s in ordered},
        {s: dist[s] for s in ordered},
    )
    for c in components:
        if c & anchor_set:
            sel.components_included.append(
                {
                    "segments": len(c),
                    "bp": sum(length[s] for s in c),
                    "arg_segments": len(c & anchor_set),
                    "links": sum(1 for link in graph.links if link.a in c),
                }
            )
        else:
            sel.excluded_components += 1
            sel.excluded_segments += len(c)
            sel.excluded_bp += sum(length[s] for s in c)
    ends = end_index(graph)
    for s in ordered:
        degree = max(len(ends[s]["left"]), len(ends[s]["right"]))
        sel.max_end_degree = max(sel.max_end_degree, degree)
        if degree > 1:
            sel.branching_segments.append(s)
    depths = sorted(graph.segments[s].depth or 0.0 for s in rest)
    if depths:
        median = depths[len(depths) // 2]
        sel.repeat_suspects = [s for s in rest if median > 0 and (graph.segments[s].depth or 0.0) >= 2 * median]
    by_neighbours: dict[frozenset[str], list[str]] = {}
    for s in ordered_anchors:
        left, right = {n for n, _ in ends[s]["left"]}, {n for n, _ in ends[s]["right"]}
        sel.branching_ends[s] = {"left": len(ends[s]["left"]), "right": len(ends[s]["right"])}
        if not left and not right:
            sel.disconnected.append(s)
        sel.repeats.extend(sorted((left & right) - {s}, key=natural))
        by_neighbours.setdefault(frozenset(g.neighbors(s)), []).append(s)
    # allele bubbles: anchors with the same (non-empty) neighbours, parallel branches of one gene
    sel.bubbles = [tuple(v) for k, v in by_neighbours.items() if len(v) > 1 and k]
    return sel


def write_targets(graph: Graph, sel: ComponentSelection, path: Path) -> None:
    """The selection as KMA templates: one record per segment, its sequence unchanged (never joined)."""
    path.write_text("".join(f">seg_{s}_{sel.roles[s]}\n{graph.segments[s].sequence}\n" for s in sel.segments))


# --- per-round targets -------------------------------------------------------------------------------


@dataclass(frozen=True)
class RoundTargets:
    path: Path  # the next round's targets (next_targets.fasta)
    source: str  # scaffolds | strain-graph | final-graph | scaffolds (fallback)
    fallback_reason: str | None
    records: int
    bp: int
    arg_segments: int = 0
    neighbour_segments: int = 0  # the other segments of the kept components
    ambiguous: bool = False
    arg_components: int = 0
    excluded_components: int = 0
    excluded_segments: int = 0
    excluded_bp: int = 0
    branching_segments: int = 0
    max_end_degree: int = 0
    max_link_distance: int = 0
    repeat_suspects: int = 0


def fasta_counts(path: Path) -> tuple[int, int]:
    n = bp = 0
    for line in path.read_text().splitlines() if path.is_file() else []:
        if line.startswith(">"):
            n += 1
        else:
            bp += len(line.strip())
    return n, bp


def write_contig_ends(contigs: Path, out: Path, end_bp: int) -> None:
    """Schedule T's recruitment targets: the first and the last `end_bp` bases of every contig, as
    `<name>_left` and `<name>_right`; a contig of at most 2 x `end_bp` (its ends would overlap) is kept whole."""
    with out.open("w") as handle:
        for header, seq in read_fasta_records(contigs):
            if len(seq) <= 2 * end_bp:
                handle.write(f">{header}\n{seq}\n")
            else:
                name = header.split()[0]
                handle.write(f">{name}_left\n{seq[:end_bp]}\n>{name}_right\n{seq[-end_bp:]}\n")


@dataclass
class GraphTargets:
    """Builds each round's next targets for one target source (graph sources need Bandage and the seeds)."""

    source: str
    bandage: BandageReduce | None = None
    seeds_fasta: Path | None = None  # the BLAST queries
    end_bp: int | None = None  # schedule T: scaffold targets are the contig ends (CONTIG_END_BP), not whole contigs

    def __post_init__(self) -> None:
        if self.source not in TARGET_SOURCES:
            raise ValueError(f"unknown target source {self.source!r}; choose one of {TARGET_SOURCES}")
        if self.source != "scaffolds" and (self.bandage is None or self.seeds_fasta is None):
            raise ValueError("graph targets need a Bandage runner and the seeds FASTA")

    def build(self, rd: Path, assembly: Assembly | None, selection: Selection) -> RoundTargets:
        out = rd / "next_targets.fasta"
        provenance: dict[str, Any] = {"requested_source": self.source}
        if self.source == "scaffolds":
            return self._scaffolds(out, selection, None, provenance, rd)
        if assembly is None or assembly.mode is None:
            return self._scaffolds(out, selection, "no assembly in this round", provenance, rd)
        graph_file = assembly.directory / GRAPH_FILES[self.source]
        if not graph_file.is_file() or graph_file.stat().st_size == 0:
            reason = f"{GRAPH_FILES[self.source]} missing (SPAdes mode {assembly.mode})"
            return self._scaffolds(out, selection, reason, provenance, rd)
        try:
            graph = parse_gfa(graph_file)
        except GraphError as exc:
            return self._scaffolds(out, selection, f"unusable graph: {exc}", provenance, rd)
        provenance.update(
            {
                "graph": str(graph_file),
                "graph_sha256": sha256_file(graph_file),
                "graph_segments": len(graph.segments),
                "graph_links": len(graph.links),
            }
        )
        anchors = self._bandage_anchors(graph, graph_file, rd, provenance)
        if not anchors:
            return self._scaffolds(out, selection, "no recruitment anchor in the graph", provenance, rd)
        sel = select_components(graph, anchors)
        write_targets(graph, sel, out)
        chosen = set(sel.segments)
        provenance.update(
            {
                "source": self.source,
                "fallback_reason": None,
                "selection": f"networkx {nx.__version__} connected components holding a Bandage anchor",
                "segments": [
                    {
                        "segment": s,
                        "role": sel.roles[s],
                        "length": len(graph.segments[s].sequence),
                        "depth": graph.segments[s].depth,
                    }
                    for s in sel.segments
                ],
                "links": [asdict(link) for link in graph.links if link.a in chosen and link.b in chosen],
                "link_distance": sel.distance,
                "components_included": sel.components_included,
                "excluded": {
                    "components": sel.excluded_components,
                    "segments": sel.excluded_segments,
                    "bp": sel.excluded_bp,
                },
                "branching_ends": sel.branching_ends,
                "bubbles": sel.bubbles,
                "repeats": sel.repeats,
                "disconnected": sel.disconnected,
                "ambiguous": sel.ambiguous,
                "branching_segments": sel.branching_segments,
                "max_end_degree": sel.max_end_degree,
                "repeat_suspects": sel.repeat_suspects,
            }
        )
        (rd / "targets_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
        n, bp = fasta_counts(out)
        return RoundTargets(
            out,
            self.source,
            None,
            n,
            bp,
            len(sel.anchors),
            n - len(sel.anchors),
            sel.ambiguous,
            len(sel.components_included),
            sel.excluded_components,
            sel.excluded_segments,
            sel.excluded_bp,
            len(sel.branching_segments),
            sel.max_end_degree,
            max(sel.distance.values(), default=0),
            len(sel.repeat_suspects),
        )

    def _bandage_anchors(self, graph: Graph, graph_file: Path, rd: Path, provenance: dict[str, Any]) -> list[str]:
        """The segments with a (filtered) BLAST hit of a seed, by Bandage reduce (distance 0)."""
        assert self.bandage is not None and self.seeds_fasta is not None
        names, no_hits = self.bandage.anchors(graph_file, self.seeds_fasta, rd)
        unknown = sorted(set(names) - set(graph.segments))
        if unknown:
            raise ToolError(f"Bandage named segments not in the graph: {', '.join(unknown[:5])}")
        anchors = sorted(set(names), key=natural)
        provenance["bandage"] = {
            "command": self.bandage.calls[-1],
            "filters": dict(self.bandage.filters),
            "no_blast_hit": no_hits,
            "anchors": anchors,
        }
        return anchors

    def _scaffolds(
        self, out: Path, selection: Selection, reason: str | None, provenance: dict[str, Any], rd: Path
    ) -> RoundTargets:
        if self.end_bp is None:
            shutil.copyfile(selection.targets, out)
        else:
            write_contig_ends(selection.targets, out, self.end_bp)
        source = "scaffolds" if reason is None else "scaffolds (fallback)"
        provenance.update({"source": source, "fallback_reason": reason, "end_bp": self.end_bp})
        (rd / "targets_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
        n, bp = fasta_counts(out)
        return RoundTargets(out, source, reason, n, bp)
