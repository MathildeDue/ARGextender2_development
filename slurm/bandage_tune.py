"""Tuning Bandage's BLAST hit filters for graph anchors (`bandage-reduce`, D54) on CAMI A-graph runs.

For every round's strain_graph.gfa of each sample's A-graph run (read only), with the run's own seeds:

1. BLAST the seeds against the segments exactly as Bandage does (makeblastdb -dbtype nucl; blastn with
   default settings, tabular output) and keep every hit: seed, identity, alignment length, e-value, bit
   score, seed coverage. Check: the segments with any hit equal Bandage reduce's anchors, unfiltered and
   with --ifilter 90 --alfilter 100 (checks.tsv).
2. Label every segment with a hit, and every KMA legacy-match anchor, with the frozen truth (minimap2
   -x asm5 on the sample's genomes): target ARG (>= 100 bp on a locus in a seed's cluster), target edge
   (1-99 bp on such a locus: a flank segment touching the gene), other ARG locus (>= 100 bp on another
   locus), no ARG locus, not placed.
3. For a grid of minimum identity x minimum alignment length (Bandage --ifilter / --alfilter), the anchors
   that remain, counted by label, and the resulting targets (whole ARG-connected components, D48); the
   same for the KMA anchors.

Writes OUT/hits.tsv.gz, OUT/grid.tsv (sample, round, rule), OUT/summary.tsv (per sample and rule: all
rounds summed, and the last round) and OUT/checks.tsv.

Usage: python bandage_tune.py --runs runs/cami/bench_182133 --truth-root runs/cami/truth --samples 0,2,3,4,6
       --panres-meta TSV --bandage-prefix ENV --minimap2 BIN --threads N --out DIR
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import subprocess
from collections import Counter
from pathlib import Path
from typing import Any

from argextender.eval.cami import load_truth
from argextender.graph.archive.neighbourhood import ArgSegment, neighbourhood
from argextender.graph.bandage import BandageReduce
from argextender.graph.gfa import parse_gfa

IDENTITY = (0, 80, 85, 90, 92, 95, 97, 99)
ALIGNMENT = (0, 50, 100, 150, 200, 300, 500)
LABELS = ("target ARG", "target edge", "other ARG locus", "no ARG locus", "not placed")
RANK = {lab: len(LABELS) - i for i, lab in enumerate(LABELS)}  # target ARG strongest
BLAST_COLS = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen"
CHECKS: tuple[dict[str, float], ...] = ({}, {"identity": 90, "alignment_length": 100})


def blast(bin_dir: Path, segments: Path, seeds: Path, work: Path, threads: int) -> list[dict[str, Any]]:
    """Bandage's search: makeblastdb on the segments, blastn of the seeds with default settings."""
    db = work / "segments_db"
    subprocess.run(
        [str(bin_dir / "makeblastdb"), "-in", str(segments), "-dbtype", "nucl", "-out", str(db)],
        check=True,
        capture_output=True,
    )
    cmd = [str(bin_dir / "blastn"), "-query", str(seeds), "-db", str(db), "-outfmt", f"6 {BLAST_COLS}"]
    out = subprocess.run([*cmd, "-num_threads", str(threads)], check=True, capture_output=True, text=True).stdout
    hits = []
    for line in out.splitlines():
        f = line.split("\t")
        q0, q1, qlen = int(f[6]), int(f[7]), int(f[12])
        hits.append(
            {
                "seed": f[0],
                "segment": f[1],
                "identity": float(f[2]),
                "length": int(f[3]),
                "evalue": float(f[10]),
                "bitscore": float(f[11]),
                "seed_coverage": round(100 * (abs(q1 - q0) + 1) / qlen, 2),
            }
        )
    for p in work.glob("segments_db.*"):
        p.unlink()
    return hits


def kept(hits: list[dict[str, Any]], identity: float, alignment: int) -> set[str]:
    return {h["segment"] for h in hits if h["identity"] >= identity and h["length"] >= alignment}


def components(graph: Any, anchors: set[str]) -> set[str]:
    segs = [ArgSegment(n, "x", 1.0, 1, 0, 1, 1, "+") for n in sorted(anchors)]
    return set(neighbourhood(graph, segs, 1, 0, "component").segments) if segs else set()


def labels(
    segments: dict[str, str], genomes: list[Path], by_acc: dict[str, list[Any]], mm2: str, out: Path, t: int
) -> dict[str, str]:
    """Truth label of each segment (key -> sequence) from its minimap2 asm5 placements; the strongest wins."""
    fasta = out / "segments_to_place.fasta"
    fasta.write_text("".join(f">{k}\n{v}\n" for k, v in segments.items()))
    files = " ".join(f"'{f}'" for f in genomes)
    cmd = f"'{mm2}' -c -x asm5 -t {t} <(cat {files}) '{fasta}'"
    paf = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True, check=True).stdout
    fasta.unlink()
    label: dict[str, str] = {}
    for line in paf.splitlines():
        f = line.split("\t")
        acc, t0, t1 = f[5], int(f[7]) + 1, int(f[8])
        lab = "no ARG locus"
        for lc in by_acc.get(acc, []):
            ov = min(t1, lc.end) - max(t0, lc.start) + 1
            if ov <= 0:
                continue
            cand = (
                ("target ARG" if ov >= 100 else "target edge")
                if lc.target
                else ("other ARG locus" if ov >= 100 else lab)
            )
            if RANK[cand] > RANK[lab]:
                lab = cand
        if RANK[lab] > RANK.get(label.get(f[0], ""), 0):
            label[f[0]] = lab
    return {k: label.get(k, "not placed") for k in segments}


def write_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
    cols = list(dict.fromkeys(k for r in rows for k in r))
    path.write_text("\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in rows))


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("--runs", "--truth-root", "--panres-meta", "--bandage-prefix", "--out"):
        p.add_argument(x, type=Path, required=True)
    p.add_argument("--samples", default="0,2,3,4,6")
    p.add_argument("--arm", default="A-graph")
    p.add_argument("--minimap2", required=True)
    p.add_argument("--threads", type=int, default=1)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    bin_dir = a.bandage_prefix / "bin"
    clusters = {
        r["PanGene"]: r["member_of_PanGeneCluster"] for r in csv.DictReader(a.panres_meta.open(), delimiter="\t")
    }
    grid: list[dict[str, Any]] = []
    checks: list[dict[str, Any]] = []
    summary: list[dict[str, Any]] = []
    with gzip.open(a.out / "hits.tsv.gz", "wt") as hits_out:
        hits_out.write("sample\tround\tsegment\tseed\tidentity\tlength\tevalue\tbitscore\tseed_coverage\tlabel\n")
        for n in a.samples.split(","):
            sample = f"sample_{n}"
            prefix = a.runs / a.arm / sample / sample
            m = json.loads(Path(f"{prefix}.run_manifest.json").read_text())
            work = Path(m["work_dir"])
            seeds = work / "seeds.fasta"
            truth = load_truth(a.truth_root / sample, m["inputs"]["seeds"], clusters)
            by_acc: dict[str, list[Any]] = {}
            for lc in truth.loci:
                by_acc.setdefault(lc.accession, []).append(lc)
            scratch = a.out / "work" / sample
            scratch.mkdir(parents=True)
            per_round: list[tuple[str, Any, list[dict[str, Any]], set[str]]] = []
            to_place: dict[str, str] = {}
            for rd in sorted(work.glob("round_*")):
                gfa, prov_file = rd / "spades" / "strain_graph.gfa", rd / "targets_provenance.json"
                if not gfa.is_file() or not prov_file.is_file():
                    continue
                g = parse_gfa(gfa)
                segs = scratch / "segments.fasta"
                segs.write_text("".join(f">{k}\n{s.sequence}\n" for k, s in g.segments.items() if s.sequence))
                hits = blast(bin_dir, segs, seeds, scratch, a.threads)
                kma = {x["segment"] for x in json.loads(prov_file.read_text()).get("legacy_match", [])}
                for filters in CHECKS:  # our search = Bandage's
                    b = BandageReduce(str(bin_dir / "Bandage"), bin_dir, dict(filters))
                    names, _ = b.anchors(gfa, seeds, scratch)
                    ours = kept(hits, filters.get("identity", 0), int(filters.get("alignment_length", 0)))
                    checks.append(
                        {
                            "sample": sample,
                            "round": rd.name,
                            "filters": json.dumps(filters, sort_keys=True),
                            "bandage": len(names),
                            "ours": len(ours),
                            "equal": int(set(names) == ours),
                        }
                    )
                for s in {h["segment"] for h in hits} | kma:
                    to_place[f"{rd.name}|{s}"] = g.segments[s].sequence
                per_round.append((rd.name, g, hits, kma))
            lab = labels(to_place, truth.genome_files, by_acc, a.minimap2, scratch, a.threads)
            for rname, g, hits, kma in per_round:
                for h in hits:
                    vals = [
                        h[k] for k in ("segment", "seed", "identity", "length", "evalue", "bitscore", "seed_coverage")
                    ]
                    hits_out.write("\t".join(map(str, [sample, rname, *vals, lab[f"{rname}|{h['segment']}"]])) + "\n")
                lengths = {k: len(s.sequence) for k, s in g.segments.items()}
                rules: list[tuple[str, float | str, int | str, set[str]]] = [("kma", "", "", kma)]
                rules += [("bandage", i, al, kept(hits, i, al)) for i in IDENTITY for al in ALIGNMENT]
                for rule, ident, aln, anchors in rules:
                    count = Counter(lab[f"{rname}|{s}"] for s in anchors)
                    comp = components(g, anchors)
                    grid.append(
                        {
                            "sample": sample,
                            "round": rname,
                            "rule": rule,
                            "min_identity": ident,
                            "min_alignment": aln,
                            "anchors": len(anchors),
                            **{lb: count.get(lb, 0) for lb in LABELS},
                            "component_segments": len(comp),
                            "component_bp": sum(lengths[x] for x in comp),
                        }
                    )
            for p_ in scratch.iterdir():
                p_.unlink()
            scratch.rmdir()
    (a.out / "work").rmdir()
    # per sample and rule: all rounds summed and the last round
    keys = sorted({(r["sample"], r["rule"], r["min_identity"], r["min_alignment"]) for r in grid}, key=str)
    for key in keys:
        rows = [r for r in grid if (r["sample"], r["rule"], r["min_identity"], r["min_alignment"]) == key]
        last = max(rows, key=lambda r: r["round"])
        tot = {k: sum(r[k] for r in rows) for k in ("anchors", *LABELS)}
        summary.append(
            {
                "sample": key[0],
                "rule": key[1],
                "min_identity": key[2],
                "min_alignment": key[3],
                **{f"all_{k.replace(' ', '_')}": v for k, v in tot.items()},
                "last_anchors": last["anchors"],
                **{f"last_{k.replace(' ', '_')}": last[k] for k in LABELS},
                "last_component_bp": last["component_bp"],
            }
        )
    write_tsv(a.out / "grid.tsv", grid)
    write_tsv(a.out / "summary.tsv", summary)
    write_tsv(a.out / "checks.tsv", checks)
    bad = sum(1 for c in checks if not c["equal"])
    graphs = len({(r["sample"], r["round"]) for r in grid})
    print(f"{graphs} graphs; Bandage checks: {len(checks) - bad} equal, {bad} differ")


if __name__ == "__main__":
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    main()
