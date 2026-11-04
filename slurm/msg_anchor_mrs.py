"""Graph anchors: targetAsm.pl's selection with KMA's default -mrs vs the same with -mrs 0, vs D49 (>= 0.97).

Rules (all against the same seed database, KMA 1.6.18):
  legacy       kma -ID 50 -na -nc -a -proxi -0.7 (default -mrs 0.5), then matchAsm (in .frag = anchor)
  legacy-mrs0  the same plus -mrs 0, then matchAsm
  d49          kma ... -mrs 0 -sam, seed-consistent substitution identity >= 0.97 (anchor_call)

A. the 50 labelled cases (tests/fixtures/data/anchor_criteria);
B. the stored fixture strain graphs, per segment;
C. every round's strain graph of the M-sg runs 181041 and 181007 (read only): anchors per rule and the
   resulting target segments under the component and one-link policies.

Writes OUT/cases.tsv, OUT/fixture_segments.tsv, OUT/rounds.tsv, OUT/summary.tsv. Usage:
  python msg_anchor_mrs.py --kma KMA --db DB --cases DIR --graphs DIR --runs runs --out DIR
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from msg_anchor_criteria import GRAPH_SEGMENTS  # noqa: E402

from argextender.graph.archive.kma_segments import DETECTION_FLAGS, anchor_call, parse_sam  # noqa: E402
from argextender.graph.archive.neighbourhood import ArgSegment, neighbourhood  # noqa: E402
from argextender.graph.gfa import parse_gfa  # noqa: E402
from argextender.recruit.kma import SELECT_FLAGS, Kma, match_asm  # noqa: E402

RULES = ("legacy", "legacy-mrs0", "d49")
SCEN = ("F1", "F2", "F3", "F4", "F5", "F6")
NAMES = {
    "F1": "F1_single_context",
    "F2": "F2_is_flanked_plasmid",
    "F3": "F3_two_contexts",
    "F4": "F4_near_identical_alleles",
    "F5": "F5_ambiguous_overlapping_hits",
    "F6": "F6_homologs_and_paralogs",
}


def anchors(kmas: dict[str, Kma], fasta: Path, db: Path, out: Path, overlap: int) -> dict[str, set[str]]:
    out.mkdir(parents=True, exist_ok=True)
    res = {}
    for rule in ("legacy", "legacy-mrs0"):
        kmas[rule].select(fasta, db, out / rule)
        frag = out / f"{rule}.frag.gz"
        res[rule] = {n for n, _ in match_asm(frag)} if frag.is_file() else set()
    sam = kmas["legacy"].align_sam(fasta, db, out / "d49", DETECTION_FLAGS)
    res["d49"] = {a.query for a in parse_sam(sam, local=False) if anchor_call(a, overlap).anchor}
    return res


def targets(graph: object, names: set[str], policy: str) -> frozenset[str]:
    segs = [ArgSegment(n, "pan_27", 1.0, 100, 0, 100, 876, "+") for n in sorted(names)]
    return frozenset(neighbourhood(graph, segs, 1, 0, policy).segments) if segs else frozenset()  # type: ignore[arg-type]


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("--db", "--cases", "--graphs", "--runs", "--out"):
        p.add_argument(x, type=Path, required=True)
    p.add_argument("--kma", required=True)
    a = p.parse_args()
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    kmas = {
        "legacy": Kma(a.kma, 1, out / "kma.log", select_flags=SELECT_FLAGS),
        "legacy-mrs0": Kma(a.kma, 1, out / "kma.log", select_flags=(*SELECT_FLAGS, "-mrs", "0")),
    }
    kmas["legacy"].index(a.db.resolve(), out / "db")

    # A. labelled cases
    exp = dict(x.split("\t") for x in (a.cases / "expected.tsv").read_text().splitlines()[1:])
    res = anchors(kmas, (a.cases / "cases.fasta").resolve(), out / "db", out / "cases", 87)
    with (out / "cases.tsv").open("w") as h:
        h.write("case\texpected\t" + "\t".join(RULES) + "\n")
        for c, e in exp.items():
            h.write(f"{c}\t{e}\t" + "\t".join("anchor" if c in res[r] else "-" for r in RULES) + "\n")
    summ = ["rule\tanchors kept\trejects rejected\tundecided selected\terrors"]
    for r in RULES:
        kept = sum(c in res[r] for c, e in exp.items() if e == "anchor")
        rej = sum(c not in res[r] for c, e in exp.items() if e == "reject")
        und = sum(c in res[r] for c, e in exp.items() if e == "undecided")
        err = [c for c, e in exp.items() if (e == "anchor" and c not in res[r]) or (e == "reject" and c in res[r])]
        summ.append(f"{r}\t{kept}/27\t{rej}/21\t{und}/2\t{', '.join(err) or '-'}")
    (out / "cases_summary.tsv").write_text("\n".join(summ) + "\n")

    # B. fixture graphs
    with (out / "fixture_segments.tsv").open("w") as h:
        h.write("graph\tsegment\tlength\texpected\t" + "\t".join(RULES) + "\n")
        for gfa in sorted({k[0] for k in GRAPH_SEGMENTS}):
            g = parse_gfa(a.graphs / gfa)
            d = out / "fixtures" / gfa.removesuffix(".gfa")
            d.mkdir(parents=True)
            (d / "segments.fasta").write_text("".join(f">{n}\n{s.sequence}\n" for n, s in g.segments.items()))
            res = anchors(kmas, d / "segments.fasta", out / "db", d, g.max_overlap)
            for seg, s in g.segments.items():
                e = GRAPH_SEGMENTS.get((gfa, seg), "")
                h.write(f"{gfa}\t{seg}\t{len(s.sequence)}\t{e}\t" + "\t".join(str(int(seg in res[r])) for r in RULES))
                h.write("\n")

    # C. every round of the M-sg runs
    rows = []
    for job in ("181041", "181007"):
        for arm in ("strain-graph-component", "strain-graph-one-link"):
            for sc in SCEN:
                mf = a.runs / "msg" / job / arm / NAMES[sc] / f"{NAMES[sc]}.run_manifest.json"
                if not mf.is_file():
                    continue
                work = Path(json.loads(mf.read_text())["work_dir"])
                policy = "component" if arm.endswith("component") else "one-link"
                for rd in sorted(work.glob("round_*")):
                    gfa = rd / "spades" / "strain_graph.gfa"
                    if not gfa.is_file():
                        continue
                    g = parse_gfa(gfa)
                    d = out / "rounds" / job / arm / sc / rd.name
                    d.mkdir(parents=True)
                    (d / "segments.fasta").write_text("".join(f">{n}\n{s.sequence}\n" for n, s in g.segments.items()))
                    res = anchors(kmas, d / "segments.fasta", work / "db" / "selection", d, g.max_overlap)
                    tg = {r: targets(g, res[r], policy) for r in RULES}
                    rows.append(
                        {
                            "job": job,
                            "arm": arm,
                            "scenario": sc,
                            "round": rd.name,
                            **{f"anchors_{r}": ",".join(sorted(res[r], key=int)) for r in RULES},
                            **{f"targets_{r}": len(tg[r]) for r in RULES},
                            "mrs0_vs_legacy_targets": "same" if tg["legacy-mrs0"] == tg["legacy"] else "differ",
                            "mrs0_vs_d49_targets": "same" if tg["legacy-mrs0"] == tg["d49"] else "differ",
                            "legacy_vs_d49_targets": "same" if tg["legacy"] == tg["d49"] else "differ",
                            "mrs0_extra_target_segments": ",".join(sorted(tg["legacy-mrs0"] - tg["d49"], key=int)),
                            "mrs0_missing_target_segments": ",".join(sorted(tg["d49"] - tg["legacy-mrs0"], key=int)),
                        }
                    )
    cols = list(rows[0])
    with (out / "rounds.tsv").open("w") as h:
        h.write("\t".join(cols) + "\n")
        h.writelines("\t".join(str(r[c]) for c in cols) + "\n" for r in rows)
    agg: Counter[tuple[str, ...]] = Counter()
    for r in rows:
        for key in ("mrs0_vs_legacy_targets", "mrs0_vs_d49_targets", "legacy_vs_d49_targets"):
            agg[(r["job"], r["arm"], r["scenario"], key, r[key])] += 1
    with (out / "summary.tsv").open("w") as h:
        h.write("job\tarm\tscenario\tcomparison\tresult\trounds\n")
        h.writelines("\t".join(k) + f"\t{v}\n" for k, v in sorted(agg.items()))
    print((out / "cases_summary.tsv").read_text())


if __name__ == "__main__":
    main()
