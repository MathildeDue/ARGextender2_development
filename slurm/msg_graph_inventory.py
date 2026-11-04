"""M-sg investigation: what do the strain graphs contain, and what would each target rule keep? (reads files only)

For each round of an existing schedule-A run (scaffold targets, M3 control),
the round's `strain_graph.gfa` is split into connected components and every
segment (and every selected scaffold) is placed on the fixture's true source
genomes: a 31-mer is sampled every 10 bp and looked up on both strands of
`reference.fasta`; each sample is classified by where it comes from:

  ARG            inside a target ARG occurrence (PanRes cluster of the seed)
  flank<=5kb     same replicon, within 5 kb of a target occurrence (circular distance)
  flank5-20kb    within 5-20 kb
  far            same replicon as a target, > 20 kb away
  paralog        inside an annotated paralogous region (features.tsv)
  homolog        inside a non-target homolog gene (instances.tsv, not in the database)
  multi-locus    the k-mer occurs at several loci (repeats such as IS copies)
  off-replicon   a replicon without any target occurrence (unrelated DNA)
  unmapped       no exact k-mer match (assembly errors, junctions)

Target rules compared on the same graph: A the round's selected scaffolds
(the control), B ARG segments + one-link neighbours, C all segments of
ARG-containing components, D all segments. Every segment is kept as its own
sequence; nothing is joined. ARG segments: the gapless aligner at the
candidate criterion over more than the link overlap (synthetic data only).

Writes components.tsv, rules.tsv; prints a summary.
Usage: python msg_graph_inventory.py --run PREFIX --fixture DIR --db DB --clusters TSV --out DIR
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path
from typing import Any

from argextender.eval.align import revcomp
from argextender.eval.legacy_score import read_clusters
from argextender.eval.metrics import circular_distance, target_instances
from argextender.eval.truth import Truth, load_truth, read_fasta
from argextender.graph.archive.neighbourhood import find_arg_segments, neighbourhood
from argextender.graph.gfa import Graph, parse_gfa

K = 31
STEP = 10
CLASSES = ("ARG", "flank<=5kb", "flank5-20kb", "far", "paralog", "homolog", "multi-locus", "off-replicon", "unmapped")


class Locator:
    """Classifies sequence positions by their origin in the fixture's source genomes."""

    def __init__(self, truth: Truth, seed: str, clusters: dict[str, str]) -> None:
        self.truth = truth
        self.targets = target_instances(truth, [seed], clusters)
        self.index: dict[str, list[tuple[str, int]]] = {}
        for rid, rep in truth.replicons.items():
            g = rep.sequence + (rep.sequence[: K - 1] if rep.circular else "")
            for i in range(len(g) - K + 1):
                kmer = g[i : i + K]
                self.index.setdefault(kmer, []).append((rid, i))
                self.index.setdefault(revcomp(kmer), []).append((rid, i))
        self.paralogs = [(f.replicon, f.start, f.end) for f in truth.features if f.feature == "paralog"]
        self.homologs = [(i.replicon, i.start, i.end) for i in truth.instances if not i.in_database]
        self.target_replicons = {t.replicon for t in self.targets}

    def classify_position(self, rid: str, pos: int) -> str:
        rep = self.truth.replicons[rid]
        p0, p1 = pos + 1, pos + K  # 1-based inclusive
        if any(r == rid and s <= p1 and e >= p0 for r, s, e in self.paralogs):
            return "paralog"
        if any(r == rid and s <= p1 and e >= p0 for r, s, e in self.homologs):
            return "homolog"
        if rid not in self.target_replicons:
            return "off-replicon"
        d = min(
            circular_distance(p0, p1, t.start, t.end, len(rep.sequence), rep.circular)
            for t in self.targets
            if t.replicon == rid
        )
        if d == 0 and any(t.replicon == rid and t.start <= p0 and p1 <= t.end for t in self.targets):
            return "ARG"
        if d <= 5000:
            return "flank<=5kb"
        return "flank5-20kb" if d <= 20000 else "far"

    def classify(self, seq: str) -> Counter[str]:
        """bp per class (each sampled k-mer stands for STEP bases)."""
        out: Counter[str] = Counter()
        s = seq.upper()
        for i in range(0, max(len(s) - K + 1, 1), STEP):
            hits = self.index.get(s[i : i + K], [])
            loci = {(r, p) for r, p in hits}
            if not loci:
                out["unmapped"] += STEP
            elif len({r for r, _ in loci}) > 1 or len(loci) > 2:  # a k-mer and its reverse complement count once
                out["multi-locus"] += STEP
            else:
                rid, pos = min(loci)
                out[self.classify_position(rid, pos)] += STEP
        scale = len(seq) / max(sum(out.values()), 1)
        return Counter({k: round(v * scale) for k, v in out.items()})


def components(graph: Graph) -> list[set[str]]:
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
    return sorted(groups.values(), key=lambda c: -sum(len(graph.segments[s].sequence) for s in c))


def add(a: Counter[str], b: Counter[str]) -> Counter[str]:
    a.update(b)
    return a


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", type=Path, required=True, help="output prefix of a Python compat run")
    parser.add_argument("--fixture", type=Path, required=True)
    parser.add_argument("--db", type=Path, required=True)
    parser.add_argument("--clusters", type=Path, required=True)
    parser.add_argument(
        "--seed", default="pan_27", help="the scientific target (its PanRes cluster) for classification"
    )
    parser.add_argument(
        "--segment-seeds",
        choices=("seed", "database"),
        default="database",
        help="references that make a segment an ARG segment for rules B/C: the seed only, or the whole database "
        "(as the runs, whose targets are the whole fixture database)",
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    truth = load_truth(args.fixture)
    loc = Locator(truth, args.seed, read_clusters(args.clusters))
    db = read_fasta(args.db)
    seeds = [(args.seed, db[args.seed])] if args.segment_seeds == "seed" else sorted(db.items())
    work = Path(f"{args.run}.argx_work")
    comp_rows: list[dict[str, Any]] = []
    rule_rows: list[dict[str, Any]] = []
    for rd in sorted(work.glob("round_*")):
        rnd = int(rd.name.split("_")[1])
        gfa = rd / "spades" / "strain_graph.gfa"
        if not gfa.is_file():
            continue
        g = parse_gfa(gfa)
        seg_class = {s: loc.classify(seg.sequence) for s, seg in g.segments.items()}
        args_ = find_arg_segments(g, seeds)
        arg_set = {a.segment for a in args_}
        comps = components(g)
        for ci, comp in enumerate(comps):
            cls: Counter[str] = Counter()
            for s in comp:
                add(cls, seg_class[s])
            comp_rows.append(
                {
                    "round": rnd,
                    "component": ci,
                    "segments": len(comp),
                    "bp": sum(len(g.segments[s].sequence) for s in comp),
                    "arg_component": int(bool(comp & arg_set)),
                    **{c: cls.get(c, 0) for c in CLASSES},
                }
            )
        rules: dict[str, set[str] | None] = {
            "B_one_link": set(neighbourhood(g, args_).segments),
            "C_arg_components": set().union(*[c for c in comps if c & arg_set]) if arg_set else set(),
            "D_all_segments": set(g.segments),
        }
        selected = read_fasta(rd / "selected.fasta") if (rd / "selected.fasta").stat().st_size else {}
        a_cls: Counter[str] = Counter()
        for seq in selected.values():
            add(a_cls, loc.classify(seq))
        rule_rows.append(
            {
                "round": rnd,
                "rule": "A_scaffolds",
                "sequences": len(selected),
                "bp": sum(len(s) for s in selected.values()),
                **{c: a_cls.get(c, 0) for c in CLASSES},
            }
        )
        for name, segs in rules.items():
            cls = Counter()
            for s in segs or set():
                add(cls, seg_class[s])
            rule_rows.append(
                {
                    "round": rnd,
                    "rule": name,
                    "sequences": len(segs or ()),
                    "bp": sum(len(g.segments[s].sequence) for s in segs or ()),
                    **{c: cls.get(c, 0) for c in CLASSES},
                }
            )
    args.out.mkdir(parents=True, exist_ok=True)
    for name, rows in (("components.tsv", comp_rows), ("rules.tsv", rule_rows)):
        cols = list(rows[0]) if rows else []
        (args.out / name).write_text(
            "\t".join(cols) + "\n" + "".join("\t".join(str(r[c]) for c in cols) + "\n" for r in rows)
        )
    print(f"{args.fixture.name}: {len({r['round'] for r in rule_rows})} rounds; tables in {args.out}")


if __name__ == "__main__":
    sys.exit(main())
