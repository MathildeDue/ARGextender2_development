"""M-sg: compare graph-anchor criteria on synthetic and real segments (KMA 1.6.18, seeds = the run's database).

One KMA run (graph-mode flags, `-sam`) aligns every case to the 27-gene fixture database, the seeds of the
M-sg runs. Each criterion is then applied to the same alignments:

  local>=T          best local window at identity T over >= 100 bp and > the link overlap (T = 0.90 is the
                    rule used in job 181007; 0.95/0.98/0.99 = "just raise the threshold")
  seed-consistent T the alignment trimmed only at the relatedness level (80%), then substitution identity
                    >= T over the related part (indels not counted), >= 100 bp and > the link overlap

Expected labels: `anchor` (genuine ARG segment or allele of a seed), `reject` (not an ARG segment of a
seed: divergent homologs <= 95%, paralogous flank, overlap-only neighbours, short pieces, random), or
`undecided` (96-97% identity, reported). Writes cases.tsv and summary.tsv.

Usage: python msg_anchor_criteria.py --kma KMA --db DB --graphs DIR --out DIR
"""

from __future__ import annotations

import argparse
import random
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from msg_kma_detection import build_cases  # noqa: E402

from argextender.eval.align import revcomp  # noqa: E402
from argextender.eval.truth import read_fasta  # noqa: E402
from argextender.graph.archive.kma_segments import (  # noqa: E402
    DETECTION_FLAGS,
    anchor_call,
    best_window,
    cigar_ops,
    parse_sam,
    weight_for,
)
from argextender.graph.gfa import parse_gfa  # noqa: E402

LINK_OVERLAP = 87
LOCAL = (0.90, 0.95, 0.97, 0.98, 0.99)
SEED_CONSISTENT = (0.97, 0.98, 0.99)
SYNTHETIC_LABELS = {
    "short_95": "reject",
    "overlap_87_only": "reject",
    "random_1000": "reject",
    "decoy_pan_1": "anchor",  # pan_1 is itself a seed in whole-database mode
    "substitutions_2.0pct_even": "anchor",  # 97.95%: a close variant (2% divergence)
    "substitutions_8.3pct_even": "reject",
    "substitutions_12.5pct_even": "reject",
    "substitutions_5pct_random": "reject",
    "substitutions_8pct_random": "reject",
}
GRAPH_SEGMENTS = {  # (graph file, segment) -> expected label, from the M-sg inventory (source genomes)
    ("F6_round025_strain_graph.gfa", "7"): "anchor",  # the ARG and its context
    ("F6_round025_strain_graph.gfa", "5"): "reject",  # the 90% non-target homolog gene and its context
    ("F6_round025_strain_graph.gfa", "3"): "reject",  # the 90% paralogous flank (no gene)
    ("F4_round000_strain_graph.gfa", "11"): "anchor",
    ("F4_round000_strain_graph.gfa", "13"): "anchor",
    ("F4_round000_strain_graph.gfa", "15"): "anchor",  # allele branch
    ("F4_round000_strain_graph.gfa", "17"): "anchor",  # allele branch
    ("F4_round000_strain_graph.gfa", "3"): "reject",  # flanks: overlap only
    ("F4_round000_strain_graph.gfa", "5"): "reject",
    ("F4_round000_strain_graph.gfa", "7"): "reject",
    ("F4_round000_strain_graph.gfa", "9"): "reject",
    ("F3_round000_strain_graph.gfa", "11"): "anchor",
    ("F3_round000_strain_graph.gfa", "3"): "reject",
    ("F2_round003_strain_graph.gfa", "5"): "anchor",
    ("F2_round003_strain_graph.gfa", "3"): "reject",  # IS-repeat segment
}


def homolog_panel(gene: str) -> list[tuple[str, str, str]]:
    rng = random.Random(7)
    out = []
    for pct in (85, 88, 90, 92, 94, 95, 96, 97, 98, 99):
        s = list(gene)
        for i in rng.sample(range(len(gene)), round(len(gene) * (100 - pct) / 100)):
            s[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[gene[i]]
        flank = "".join(rng.choices("ACGT", k=200))
        label = "anchor" if pct >= 98 else ("undecided" if pct >= 96 else "reject")
        out.append((f"homolog_{pct}pct", flank + "".join(s) + flank[::-1], label))
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--kma", required=True)
    parser.add_argument("--db", type=Path, required=True)
    parser.add_argument("--graphs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    db = read_fasta(args.db)
    cases: list[tuple[str, str, str]] = []
    for c in build_cases(db):
        cases.append((c.name, c.seq, SYNTHETIC_LABELS.get(c.name, "anchor" if c.is_arg else "reject")))
    cases += homolog_panel(db["pan_27"])
    for (gfa, seg), label in GRAPH_SEGMENTS.items():
        g = parse_gfa(args.graphs / gfa)
        cases.append((f"{gfa.split('_strain')[0]}_seg{seg}", g.segments[seg].sequence, label))
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    (out / "cases.fasta").write_text("".join(f">{n}\n{s}\n" for n, s, _ in cases))
    with (out / "kma.log").open("w") as log:
        subprocess.run(
            [args.kma, "index", "-i", str(args.db), "-o", str(out / "db"), "-m", "14"],
            stdout=log,
            stderr=log,
            check=True,
        )
        with (out / "kma.sam").open("w") as sam:
            subprocess.run(
                [
                    args.kma,
                    "-i",
                    str(out / "cases.fasta"),
                    "-o",
                    str(out / "kma"),
                    "-tmp",
                    "-t_db",
                    str(out / "db"),
                    *DETECTION_FLAGS,
                    "-t",
                    "1",
                    "-sam",
                ],
                stdout=sam,
                stderr=log,
                check=True,
            )
    raw = {a.query: a for a in parse_sam(out / "kma.sam", local=False)}
    criteria = [f"local>={t}" for t in LOCAL] + [f"seed-consistent>={t}" for t in SEED_CONSISTENT]
    rows = []
    for name, seq, label in cases:
        a = raw.get(name)
        calls = {}
        for t in LOCAL:
            ok = False
            if a is not None:
                ops = cigar_ops(a.cigar)
                cols = [op for op, n in ops if op in "=XID" for _ in range(n)]
                w = best_window(ops, weight_for(t))
                ok = w is not None and sum(1 for op in cols[w[0] : w[1]] if op in "=XI") >= max(100, LINK_OVERLAP + 1)
            calls[f"local>={t}"] = ok
        detail = ""
        for t in SEED_CONSISTENT:
            c = anchor_call(a, LINK_OVERLAP, anchor_identity=t) if a is not None else None
            calls[f"seed-consistent>={t}"] = bool(c and c.anchor)
            if c is not None and t == 0.98:
                detail = (
                    f"{a.template if a else ''} sub_id={c.substitution_identity} related={c.related_bp}bp; {c.reason}"
                )
        strand = ""
        if a is not None:
            strand = "+" if a.seq == seq else ("-" if a.seq == revcomp(seq) else "?")
        rows.append((name, label, strand, calls, detail))
    with (out / "cases.tsv").open("w") as h:
        h.write("\t".join(["case", "expected", "strand", *criteria, "seed-consistent detail (0.98)"]) + "\n")
        for name, label, strand, calls, detail in rows:
            h.write("\t".join([name, label, strand, *("anchor" if calls[c] else "-" for c in criteria), detail]) + "\n")
    summary = ["criterion\tanchors kept (of expected)\trejects rejected (of expected)\terrors\tundecided called anchor"]
    for c in criteria:
        anchors = [r for r in rows if r[1] == "anchor"]
        rejects = [r for r in rows if r[1] == "reject"]
        und = [r for r in rows if r[1] == "undecided"]
        kept = sum(r[3][c] for r in anchors)
        rej = sum(not r[3][c] for r in rejects)
        wrong = [r[0] for r in anchors if not r[3][c]] + [r[0] for r in rejects if r[3][c]]
        summary.append(
            f"{c}\t{kept}/{len(anchors)}\t{rej}/{len(rejects)}\t{', '.join(wrong) or '-'}\t"
            f"{sum(r[3][c] for r in und)}/{len(und)}"
        )
    (out / "summary.tsv").write_text("\n".join(summary) + "\n")
    print("\n".join(summary))


if __name__ == "__main__":
    main()
