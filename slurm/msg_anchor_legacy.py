"""Original-compatible graph anchors (`legacy-match`) vs the D49 rule and the earlier local-90% rule.

A. The stored fixture strain graphs (tests/fixtures/data/strain_graphs): per segment, legacy-match
   (targetAsm.pl's selection flags + matchAsm) and seed-consistent >= 0.97 (D49), against the expected
   labels of slurm/msg_anchor_criteria.py.
B. Every round's strain graph of existing M-sg runs (read only): the legacy-match anchors computed on
   that graph with that run's selection database, against the anchors the run recorded. Job 181041
   used D49 (seed-consistent), job 181007 the local-90% rule. A run is deterministic given its anchors,
   so where legacy-match agrees with a run's anchors in every round, a legacy-match run reproduces that
   run (targets, recruitment, off-target reads) exactly.

Writes OUT/fixture_segments.tsv, OUT/rounds.tsv, OUT/summary.tsv. Usage:
  python msg_anchor_legacy.py --kma KMA --db DB --graphs DIR --runs runs --out DIR
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from msg_anchor_criteria import GRAPH_SEGMENTS  # noqa: E402

from argextender.graph.archive.kma_segments import DETECTION_FLAGS, anchor_call, parse_sam  # noqa: E402
from argextender.graph.gfa import parse_gfa  # noqa: E402
from argextender.recruit.kma import Kma, match_asm  # noqa: E402

SCENARIOS = (
    "F1_single_context",
    "F2_is_flanked_plasmid",
    "F3_two_contexts",
    "F4_near_identical_alleles",
    "F5_ambiguous_overlapping_hits",
    "F6_homologs_and_paralogs",
)
RUNS = [
    ("181041", arm, sc)
    for arm in ("strain-graph-component", "strain-graph-one-link")
    for sc in SCENARIOS
    if sc[:2] in ("F2", "F3", "F4", "F6")
]
RUNS += [("181007", arm, sc) for arm in ("strain-graph-component", "strain-graph-one-link") for sc in SCENARIOS]


def legacy(kma: Kma, gfa: Path, db: Path, out: Path) -> tuple[list[str], dict[str, str]]:
    g = parse_gfa(gfa)
    out.mkdir(parents=True, exist_ok=True)
    segs = out / "segments.fasta"
    segs.write_text("".join(f">{n}\n{s.sequence}\n" for n, s in g.segments.items()))
    kma.select(segs, db, out / "select")
    frag = out / "select.frag.gz"
    sel = [n for n, _ in match_asm(frag)] if frag.is_file() else []
    sam = kma.align_sam(segs, db, out / "sam", DETECTION_FLAGS)
    sub = {}
    for a in parse_sam(sam, local=False):
        c = anchor_call(a, g.max_overlap)
        sub[a.query] = f"{a.template}:{c.substitution_identity}:{c.related_bp}bp"
    return sel, sub


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--kma", required=True)
    p.add_argument("--db", type=Path, required=True, help="the 27-gene fixture database (FASTA)")
    p.add_argument("--graphs", type=Path, required=True)
    p.add_argument("--runs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    out = a.out.resolve()
    a.db, a.graphs, a.runs = a.db.resolve(), a.graphs.resolve(), a.runs.resolve()
    out.mkdir(parents=True, exist_ok=False)
    kma = Kma(a.kma, 1, out / "kma.log")
    kma.index(a.db, out / "db")

    # A. fixture graphs
    with (out / "fixture_segments.tsv").open("w") as h:
        h.write("graph\tsegment\texpected\tlegacy_match\tseed_consistent_0.97\tsam_detail\n")
        for gfa in sorted({k[0] for k in GRAPH_SEGMENTS}):
            sel, sub = legacy(kma, a.graphs / gfa, out / "db", out / "fixtures" / gfa.removesuffix(".gfa"))
            g = parse_gfa(a.graphs / gfa)
            sam = parse_sam(out / "fixtures" / gfa.removesuffix(".gfa") / "sam.sam", local=False)
            d49 = {x.query for x in sam if anchor_call(x, g.max_overlap).anchor}
            for seg in g.segments:
                exp = GRAPH_SEGMENTS.get((gfa, seg), "")
                h.write(f"{gfa}\t{seg}\t{exp}\t{int(seg in sel)}\t{int(seg in d49)}\t{sub.get(seg, '')}\n")

    # B. every round of the existing runs
    rows, summary = [], []
    for job, arm, sc in RUNS:
        prefix = a.runs / "msg" / job / arm / sc / sc
        mf = Path(f"{prefix}.run_manifest.json")
        if not mf.is_file():
            continue
        work = Path(json.loads(mf.read_text())["work_dir"])
        diff_rounds = []
        for rd in sorted(work.glob("round_*")):
            gfa = rd / "spades" / "strain_graph.gfa"
            prov_file = rd / "targets_provenance.json"
            if not gfa.is_file() or not prov_file.is_file():
                continue
            prov = json.loads(prov_file.read_text())
            recorded = sorted({x["segment"] for x in prov.get("arg_alignments", [])})
            sel, sub = legacy(kma, gfa, work / "db" / "selection", out / "rounds" / job / arm / sc / rd.name)
            lm = sorted(sel)
            same = lm == recorded
            if not same:
                diff_rounds.append(rd.name)
            extra, missing = sorted(set(lm) - set(recorded)), sorted(set(recorded) - set(lm))
            rows.append(
                [
                    job,
                    arm,
                    sc,
                    rd.name,
                    ",".join(recorded),
                    ",".join(lm),
                    int(same),
                    ";".join(f"{s}={sub.get(s, 'no SAM hit')}" for s in extra),
                    ";".join(f"{s}={sub.get(s, 'no SAM hit')}" for s in missing),
                ]
            )
        summary.append(
            [
                job,
                arm,
                sc,
                len([r for r in rows if r[:3] == [job, arm, sc]]),
                len(diff_rounds),
                diff_rounds[0] if diff_rounds else "",
            ]
        )
    with (out / "rounds.tsv").open("w") as h:
        h.write(
            "job\tarm\tscenario\tround\trecorded_anchors\tlegacy_match_anchors\tsame\t"
            "legacy_only (SAM: template:sub_identity:bp)\trecorded_only\n"
        )
        h.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    with (out / "summary.tsv").open("w") as h:
        h.write("job\tarm\tscenario\trounds_compared\trounds_differing\tfirst_differing_round\n")
        h.writelines("\t".join(map(str, r)) + "\n" for r in summary)
    print((out / "summary.tsv").read_text())


if __name__ == "__main__":
    main()
