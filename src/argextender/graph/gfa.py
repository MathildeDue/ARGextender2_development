"""GFA 1 parsing for SPAdes assembly graphs (strain_graph.gfa, assembly_graph_with_scaffolds.gfa).

SPAdes 3.15.5 writes GFA 1.0 without a header line: `S` records (name,
sequence, `DP:f` mean k-mer depth, `KC:i` k-mer count), `L` records (from,
orientation, to, orientation, overlap `87M` = one k-mer of the last k), and in
the final graph only `P` records (scaffold paths). The strain graph has
segments and links only (investigation §11.3, §13.2; checked on the M3
synthetic runs).

Ends are named in a segment's forward orientation: the `right` end follows
its last base, the `left` end precedes its first base. A link `A o1 B o2`
connects A's exit end (right if o1 is `+`, left if `-`) to B's entry end
(left if o2 is `+`, right if `-`).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

from argextender.errors import ArgExtenderError

OVERLAP_RE = re.compile(r"^(\d+)M$")


class GraphError(ArgExtenderError):
    exit_code = 2


@dataclass(frozen=True)
class Segment:
    name: str
    sequence: str
    depth: float | None  # DP:f
    kmer_count: int | None  # KC:i


@dataclass(frozen=True)
class Link:
    a: str
    a_orient: str
    b: str
    b_orient: str
    overlap: int

    @property
    def a_end(self) -> str:
        return "right" if self.a_orient == "+" else "left"

    @property
    def b_end(self) -> str:
        return "left" if self.b_orient == "+" else "right"


@dataclass
class Graph:
    segments: dict[str, Segment]
    links: list[Link]
    paths: dict[str, list[str]] = field(default_factory=dict)
    header: list[str] = field(default_factory=list)

    def ends(self, name: str) -> dict[str, set[tuple[str, str]]]:
        """Neighbours at each end of a segment: {'left'|'right': {(other segment, other end)}}."""
        out: dict[str, set[tuple[str, str]]] = {"left": set(), "right": set()}
        for link in self.links:
            if link.a == name:
                out[link.a_end].add((link.b, link.b_end))
            if link.b == name:
                out[link.b_end].add((link.a, link.a_end))
        return out

    def neighbours(self, name: str) -> set[str]:
        e = self.ends(name)
        return {n for n, _ in e["left"] | e["right"]}

    @property
    def max_overlap(self) -> int:
        return max((link.overlap for link in self.links), default=0)


def parse_gfa(path: Path) -> Graph:
    """Parse a GFA 1 file; GraphError on unknown record types, bad links or links to missing segments."""
    if not path.is_file():
        raise GraphError(f"Graph file not found: {path}")
    segments: dict[str, Segment] = {}
    links: list[Link] = []
    paths: dict[str, list[str]] = {}
    header: list[str] = []
    for n, line in enumerate(path.read_text().splitlines(), start=1):
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split("\t")
        kind = f[0]
        if kind == "H":
            header.append(line)
        elif kind == "S":
            if len(f) < 3 or not f[1] or f[1] in segments:
                raise GraphError(f"{path}:{n}: bad or duplicate segment record")
            tags = {}
            for tag in f[3:]:
                parts = tag.split(":", 2)
                if len(parts) == 3:
                    tags[parts[0]] = parts[2]
            segments[f[1]] = Segment(
                f[1],
                f[2],
                float(tags["DP"]) if "DP" in tags else None,
                int(tags["KC"]) if "KC" in tags else None,
            )
        elif kind == "L":
            if len(f) < 6 or f[2] not in "+-" or f[4] not in "+-":
                raise GraphError(f"{path}:{n}: bad link record")
            m = OVERLAP_RE.match(f[5])
            if m is None:
                raise GraphError(f"{path}:{n}: unsupported overlap '{f[5]}' (expected <n>M)")
            links.append(Link(f[1], f[2], f[3], f[4], int(m.group(1))))
        elif kind == "P":
            paths[f[1]] = f[2].replace(";", ",").split(",") if len(f) > 2 else []
        else:
            raise GraphError(f"{path}:{n}: unsupported GFA record type '{kind}'")
    missing = sorted({x for link in links for x in (link.a, link.b) if x not in segments})
    if missing:
        raise GraphError(f"{path}: links refer to missing segments {missing[:5]}")
    return Graph(segments, links, paths, header)
