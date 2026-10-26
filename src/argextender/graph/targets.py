"""Next-round recruitment targets from an assembly graph (M-sg; profile `msg`).

After each round's assembly the legacy scaffold selection still runs (it
gives the four final outputs, D39). In graph-target mode the **next round's
targets** are instead taken from the round's `strain_graph.gfa` (or, as a
control, `assembly_graph_with_scaffolds.gfa`): by default every segment of
every ARG-connected component (policy `component`, plan D48), or, as a
control, the ARG segments and their one-link neighbours (policy `one-link`);
each segment is written unchanged as its own sequence (never joined, so
contexts meeting at a branch are not combined). ARG segments are found with
the pinned KMA (`argextender.graph.kma_segments`); only **recruitment anchors**
(seed-consistent segments, `anchor_call`) drive the targets. Segments that are
only *candidate* ARG hits (a >= 90% local window, e.g. a divergent homolog) are
recorded in the provenance but recruit nothing.

If the graph is missing (e.g. SPAdes ran in `--sc` mode, or no assembly),
unusable (malformed), or holds no recruitment anchor, the round falls back to the
scaffold targets and records why. Every round writes `next_targets.fasta`
and `targets_provenance.json` (source, graph checksum, segment IDs, roles,
lengths and depths, the links among the chosen segments with orientations,
the KMA alignments with strands, and the branch/bubble/repeat flags).
"""

from __future__ import annotations

import json
import shutil
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from argextender.assemble.spades import Assembly
from argextender.extract.scaffolds import Selection
from argextender.graph.gfa import GraphError, parse_gfa
from argextender.graph.kma_segments import ANCHOR_IDENTITY, DETECTION_FLAGS, anchor_call, parse_sam
from argextender.graph.neighbourhood import ArgSegment, neighbourhood, write_targets
from argextender.recruit.kma import Kma
from argextender.tools import sha256_file

TARGET_SOURCES = ("scaffolds", "strain-graph", "final-graph")
GRAPH_FILES = {"strain-graph": "strain_graph.gfa", "final-graph": "assembly_graph_with_scaffolds.gfa"}


@dataclass(frozen=True)
class RoundTargets:
    path: Path  # the next round's targets (next_targets.fasta)
    source: str  # scaffolds | strain-graph | final-graph | scaffolds (fallback)
    fallback_reason: str | None
    records: int
    bp: int
    arg_segments: int = 0
    neighbour_segments: int = 0
    ambiguous: bool = False
    policy: str = ""
    arg_components: int = 0
    excluded_components: int = 0
    excluded_segments: int = 0
    excluded_bp: int = 0
    branching_segments: int = 0
    max_end_degree: int = 0
    max_link_distance: int = 0
    repeat_suspects: int = 0
    candidate_only_segments: int = 0  # candidate ARG hits that are not recruitment anchors (not targeted)


def fasta_counts(path: Path) -> tuple[int, int]:
    n = bp = 0
    for line in path.read_text().splitlines() if path.is_file() else []:
        if line.startswith(">"):
            n += 1
        else:
            bp += len(line.strip())
    return n, bp


@dataclass
class GraphTargets:
    """Builds each round's next targets for one target source."""

    source: str
    kma: Kma
    seeds_db: Path  # KMA index of the seeds (the selection database)
    seed_lengths: dict[str, int]
    depth: int = 1
    min_length: int = 0
    policy: str = "component"
    anchor_identity: float = ANCHOR_IDENTITY

    def __post_init__(self) -> None:
        if self.source not in TARGET_SOURCES:
            raise ValueError(f"unknown target source {self.source!r}; choose one of {TARGET_SOURCES}")

    def build(self, rd: Path, assembly: Assembly | None, selection: Selection) -> RoundTargets:
        out = rd / "next_targets.fasta"
        provenance: dict[str, Any] = {"requested_source": self.source}
        if self.source == "scaffolds":
            return self._scaffolds(out, selection, None, provenance, rd)
        graph_file = assembly.directory / GRAPH_FILES[self.source] if assembly is not None else None
        if assembly is None or assembly.mode is None:
            return self._scaffolds(out, selection, "no assembly in this round", provenance, rd)
        if graph_file is None or not graph_file.is_file() or graph_file.stat().st_size == 0:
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
        segments_fasta = rd / "graph_segments.fasta"
        segments_fasta.write_text("".join(f">{n}\n{s.sequence}\n" for n, s in graph.segments.items()))
        sam = self.kma.align_sam(segments_fasta, self.seeds_db, rd / "graph_vs_seeds", DETECTION_FLAGS)
        # raw alignments: anchor_call does its own windowing (relatedness, then substitution identity)
        calls = [(a, anchor_call(a, graph.max_overlap, self.anchor_identity)) for a in parse_sam(sam, local=False)]
        anchor_segments = {a.query for a, c in calls if c.anchor}
        candidates = [
            {"segment": a.query, "seed": a.template, "strand": a.strand(graph.segments[a.query].sequence), **asdict(c)}
            for a, c in calls
            if c.candidate and a.query not in anchor_segments
        ]
        provenance.update({"anchor_identity": self.anchor_identity, "candidate_only": candidates})
        args = [
            ArgSegment(
                a.query,
                a.template,
                c.substitution_identity,
                c.related_bp,
                c.related_start,
                c.related_end,
                self.seed_lengths.get(a.template, c.related_end),
                a.strand(graph.segments[a.query].sequence),
            )
            for a, c in calls
            if c.anchor
        ]
        if not args:
            reason = "no recruitment anchor in the graph"
            if candidates:
                reason += f" ({len({c['segment'] for c in candidates})} candidate-only segment(s))"
            return self._scaffolds(out, selection, reason, provenance, rd)
        hood = neighbourhood(graph, args, self.depth, self.min_length, self.policy)
        write_targets(graph, hood, out)
        chosen = set(hood.segments)
        provenance.update(
            {
                "source": self.source,
                "fallback_reason": None,
                "segments": [
                    {
                        "segment": s,
                        "role": hood.roles[s],
                        "length": len(graph.segments[s].sequence),
                        "depth": graph.segments[s].depth,
                    }
                    for s in hood.segments
                ],
                "links": [asdict(link) for link in graph.links if link.a in chosen and link.b in chosen],
                "links_leaving": [asdict(link) for link in graph.links if (link.a in chosen) != (link.b in chosen)],
                "arg_alignments": [asdict(a) for a in args],
                "branching_ends": hood.branching_ends,
                "bubbles": hood.bubbles,
                "repeats": hood.repeats,
                "disconnected": hood.disconnected,
                "multi_seed_segments": hood.multi_seed_segments,
                "ambiguous": hood.ambiguous,
                "policy": hood.policy,
                "depth": self.depth if hood.policy == "one-link" else None,
                "min_length": self.min_length,
                "link_distance": hood.distance,
                "components_included": hood.components_included,
                "excluded": {
                    "components": hood.excluded_components,
                    "segments": hood.excluded_segments,
                    "bp": hood.excluded_bp,
                },
                "branching_segments": hood.branching_segments,
                "max_end_degree": hood.max_end_degree,
                "repeat_suspects": hood.repeat_suspects,
            }
        )
        (rd / "targets_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
        n, bp = fasta_counts(out)
        n_args = sum(1 for s in hood.segments if hood.roles[s] == "arg")
        return RoundTargets(
            out,
            self.source,
            None,
            n,
            bp,
            n_args,
            n - n_args,
            hood.ambiguous,
            hood.policy,
            len(hood.components_included),
            hood.excluded_components,
            hood.excluded_segments,
            hood.excluded_bp,
            len(hood.branching_segments),
            hood.max_end_degree,
            max(hood.distance.values(), default=0),
            len(hood.repeat_suspects),
            len({c["segment"] for c in candidates}),
        )

    def _scaffolds(
        self, out: Path, selection: Selection, reason: str | None, provenance: dict[str, Any], rd: Path
    ) -> RoundTargets:
        shutil.copyfile(selection.targets, out)
        source = "scaffolds" if reason is None else "scaffolds (fallback)"
        provenance.update({"source": source, "fallback_reason": reason})
        (rd / "targets_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
        n, bp = fasta_counts(out)
        return RoundTargets(out, source, reason, n, bp)
