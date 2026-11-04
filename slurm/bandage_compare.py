"""Graph anchors: KMA legacy-match (D50) vs Bandage, on the strain graphs of a CAMI A-graph run.

For every round's strain_graph.gfa of the run (read only), with the run's own seeds as queries:

  kma        the run's legacy-match anchors (targets_provenance.json)
  reduce     Bandage `reduce --scope aroundblast --distance 0`: segments with any BLAST hit
             (Bandage defaults: no hit filters)
  querypaths Bandage `querypaths`: segments on accepted query paths (Bandage defaults: path covers >= 90%
             of the query, hits cover >= 90%, mean identity >= 0.5, <= 6 segments, length 0.95-1.05x)

For each anchor set: the whole ARG-connected components (the D48 policy, our traversal); for `reduce`
also Bandage's own neighbourhood (`--distance 100`) as a check of the traversal. Segments anchored by
some methods but not all are placed on the sample's genomes (minimap2 -x asm5) and labelled with the
frozen truth: target ARG (a locus in a seed's cluster), other ARG locus, or no ARG locus.

Writes OUT/rounds.tsv (per round and method: anchors, component segments and bp, overlap with kma) and
OUT/disagreements.tsv (each segment anchored by a subset of methods, with its truth label).

Usage: python bandage_compare.py --run PREFIX --truth DIR --bandage BIN --minimap2 BIN --panres-meta TSV --out DIR
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
from pathlib import Path

from argextender.eval.cami import load_truth
from argextender.graph.archive.neighbourhood import ArgSegment, neighbourhood
from argextender.graph.gfa import parse_gfa

METHODS = ("kma", "reduce", "querypaths")


def bandage(binary: str, args: list[str]) -> None:
    env = {**os.environ, "QT_QPA_PLATFORM": "offscreen"}
    subprocess.run([binary, *args], check=True, capture_output=True, text=True, env=env)


def gfa_segments(path: Path) -> set[str]:
    return {line.split("\t")[1] for line in path.read_text().splitlines() if line.startswith("S\t")}


def path_segments(tsv: Path) -> set[str]:
    out: set[str] = set()
    if not tsv.is_file():
        return out
    for row in csv.DictReader(tsv.open(), delimiter="\t"):
        # e.g. "(6071) 7+ (6946)" or "13-, 17-, 11-, 9+ (87)": segment names with an orientation sign
        out |= set(re.findall(r"(\S+?)[+-](?=,|\s|$)", re.sub(r"\(\d+\)", " ", row["Path"])))
    return out


def components(graph: object, anchors: set[str]) -> set[str]:
    segs = [ArgSegment(n, "seed", 1.0, 100, 0, 100, 876, "+") for n in sorted(anchors)]
    return set(neighbourhood(graph, segs, 1, 0, "component").segments) if segs else set()  # type: ignore[arg-type]


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("--run", "--truth", "--panres-meta", "--out"):
        p.add_argument(x, type=Path, required=True)
    p.add_argument("--bandage", required=True)
    p.add_argument("--minimap2", required=True)
    p.add_argument("--threads", type=int, default=1)
    a = p.parse_args()
    out = a.out
    out.mkdir(parents=True, exist_ok=False)
    m = json.loads(Path(f"{a.run}.run_manifest.json").read_text())
    work = Path(m["work_dir"])
    seeds = work / "seeds.fasta"
    clusters = {
        r["PanGene"]: r["member_of_PanGeneCluster"] for r in csv.DictReader(a.panres_meta.open(), delimiter="\t")
    }
    truth = load_truth(a.truth, m["inputs"]["seeds"], clusters)
    by_acc: dict[str, list] = {}
    for lc in truth.loci:
        by_acc.setdefault(lc.accession, []).append(lc)

    rows, disagreements = [], []
    to_place: dict[str, str] = {}
    for rd in sorted(work.glob("round_*")):
        gfa = rd / "spades" / "strain_graph.gfa"
        prov_file = rd / "targets_provenance.json"
        if not gfa.is_file() or not prov_file.is_file():
            continue
        g = parse_gfa(gfa)
        d = out / rd.name
        d.mkdir()
        bandage(
            a.bandage,
            [
                "reduce",
                str(gfa),
                str(d / "hits.gfa"),
                "--scope",
                "aroundblast",
                "--query",
                str(seeds),
                "--distance",
                "0",
            ],
        )
        bandage(
            a.bandage,
            [
                "reduce",
                str(gfa),
                str(d / "d100.gfa"),
                "--scope",
                "aroundblast",
                "--query",
                str(seeds),
                "--distance",
                "100",
            ],
        )
        bandage(a.bandage, ["querypaths", str(gfa), str(seeds), str(d / "qp")])
        prov = json.loads(prov_file.read_text())
        anchors = {
            "kma": {x["segment"] for x in prov.get("legacy_match", [])},
            "reduce": gfa_segments(d / "hits.gfa"),
            "querypaths": path_segments(d / "qp.tsv") & set(g.segments),
        }
        comps = {k: components(g, v) for k, v in anchors.items()}
        bandage_d100 = gfa_segments(d / "d100.gfa")
        lengths = {n: len(x.sequence) for n, x in g.segments.items()}
        for k in METHODS:
            rows.append(
                {
                    "round": rd.name,
                    "method": k,
                    "anchors": len(anchors[k]),
                    "anchors_shared_with_kma": len(anchors[k] & anchors["kma"]),
                    "component_segments": len(comps[k]),
                    "component_bp": sum(lengths[x] for x in comps[k]),
                    "component_segments_shared_with_kma": len(comps[k] & comps["kma"]),
                    "bandage_distance100_segments": len(bandage_d100) if k == "reduce" else "",
                    "bandage_distance100_equals_component": int(bandage_d100 == comps["reduce"])
                    if k == "reduce"
                    else "",
                }
            )
        for s in sorted(set().union(*anchors.values())):
            hit = [k for k in METHODS if s in anchors[k]]
            if len(hit) < len(METHODS):
                key = f"{rd.name}|{s}"
                to_place[key] = g.segments[s].sequence
                disagreements.append(
                    {
                        "round": rd.name,
                        "segment": s,
                        "length": len(g.segments[s].sequence),
                        "anchored_by": ",".join(hit),
                        "key": key,
                    }
                )

    # place the disagreeing segments on the genomes and label them with the truth
    fasta = out / "disagreements.fasta"
    fasta.write_text("".join(f">{k}\n{v}\n" for k, v in to_place.items()))
    files = " ".join(f"'{f}'" for f in truth.genome_files)
    cmd = f"'{a.minimap2}' -c -x asm5 -t {a.threads} <(cat {files}) '{fasta}'"
    paf = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True, check=True).stdout
    label: dict[str, str] = {}
    rank = {"target ARG": 3, "other ARG locus": 2, "no ARG locus": 1}
    for line in paf.splitlines():
        f = line.split("\t")
        t, t0, t1 = f[5], int(f[7]) + 1, int(f[8])
        lab = "no ARG locus"
        for lc in by_acc.get(t, []):
            if min(t1, lc.end) - max(t0, lc.start) >= 100:
                lab = "target ARG" if lc.target else "other ARG locus"
                if lab == "target ARG":
                    break
        if rank[lab] > rank.get(label.get(f[0], ""), 0):
            label[f[0]] = lab
    for r in disagreements:
        r["truth"] = label.get(r.pop("key"), "not placed")
    fasta.unlink()
    for name, tab in (("rounds.tsv", rows), ("disagreements.tsv", disagreements)):
        cols = list(dict.fromkeys(k for r in tab for k in r))
        (out / name).write_text(
            "\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in tab)
        )
    print(f"{len({r['round'] for r in rows})} rounds compared; {len(disagreements)} disagreeing segments")


if __name__ == "__main__":
    main()
