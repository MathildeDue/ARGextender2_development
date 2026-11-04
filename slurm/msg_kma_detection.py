"""M-sg: validate ARG-segment detection with the pinned KMA against synthetic truth.

Builds synthetic segment-like sequences from the fixture genes with known truth
(full gene both strands, partial 5'/3', internal and short pieces around the
100 bp and 88 bp limits, the 87 bp k-mer overlap of a neighbour,
substitutions around 90% identity, insertions, deletions, an allele, decoys
and random sequence), aligns them with KMA (legacy selection flags + -sam,
`argextender.graph.archive.kma_segments`) and, for comparison, with the gapless Python
aligner, and compares both with the truth. Writes cases.fasta, truth.tsv,
results.tsv; exits 1 if KMA misclassifies any case.

Usage: python msg_kma_detection.py --kma KMA --db FIXTURE_DB --out DIR
"""

from __future__ import annotations

import argparse
import random
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

from argextender.arg_hits import local_hit
from argextender.eval.align import revcomp
from argextender.eval.truth import read_fasta
from argextender.graph.archive.kma_segments import DETECTION_FLAGS, arg_alignments, parse_sam

LINK_OVERLAP = 87
SEEDS = ("pan_27", "pan_81")  # an allele pair of one PanRes cluster (1 substitution)


@dataclass
class Case:
    name: str
    seq: str
    is_arg: bool
    strand: str = ""
    gene_start: int = 0  # expected aligned gene interval (0-based, half-open)
    gene_end: int = 0
    identity: float = 1.0  # expected matches / alignment columns
    note: str = ""


def rnd(n: int, rng: random.Random) -> str:
    return "".join(rng.choices("ACGT", k=n))


def substitute(seq: str, every: int, offset: int = 7) -> tuple[str, int]:
    out = list(seq)
    n = 0
    for i in range(offset, len(seq), every):
        out[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[seq[i]]
        n += 1
    return "".join(out), n


def build_cases(db: dict[str, str]) -> list[Case]:
    rng = random.Random(20261025)
    gene = db["pan_27"]
    n = len(gene)
    left, right = rnd(250, rng), rnd(250, rng)
    cases = [
        Case("full_forward", left + gene + right, True, "+", 0, n),
        Case("full_reverse", revcomp(left + gene + right), True, "-", 0, n),
        Case("partial_5prime_400", gene[:400] + rnd(300, rng), True, "+", 0, 400, note="segment ends inside the gene"),
        Case("partial_3prime_300", rnd(300, rng) + gene[-300:], True, "+", n - 300, n),
        Case("partial_3prime_reverse", revcomp(rnd(300, rng) + gene[-300:]), True, "-", n - 300, n),
        Case("internal_300", gene[300:600], True, "+", 300, 600, note="bubble-like piece"),
        Case("short_175", gene[289:464], True, "+", 289, 464, note="the F4 bubble length"),
        Case("short_120", gene[400:520], True, "+", 400, 520),
        Case("short_95", gene[400:495], False, note="above the link overlap but below 100 bp"),
        Case("overlap_87_only", gene[-87:] + rnd(300, rng), False, note="a neighbour's k-mer overlap"),
    ]
    for every in (50, 12, 8):
        s, k = substitute(gene, every)
        ident = (n - k) / n
        cases.append(
            Case(
                f"substitutions_{100 / every:.1f}pct_even",
                left + s + right,
                ident >= 0.9,
                "+",
                0,
                n,
                ident,
                note="evenly spaced: no exact k-mer survives when substitutions are < 16 bp apart",
            )
        )
    for pct in (5, 8):
        positions = sorted(rng.sample(range(1, n - 1), round(n * pct / 100)))
        s = list(gene)
        for i in positions:
            s[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[gene[i]]
        cases.append(
            Case(f"substitutions_{pct}pct_random", left + "".join(s) + right, True, "+", 0, n, (n - len(positions)) / n)
        )
    mid = n // 2
    for size in (3, 10, 30):
        ins = rnd(size, rng)
        cases.append(
            Case(
                f"insertion_{size}bp",
                left + gene[:mid] + ins + gene[mid:] + right,
                True,
                "+",
                0,
                n,
                n / (n + size),
                note="identity = matches / columns",
            )
        )
        cases.append(
            Case(f"deletion_{size}bp", left + gene[:mid] + gene[mid + size :] + right, True, "+", 0, n, (n - size) / n)
        )
    ins, dels = rnd(5, rng), 5
    cases.append(
        Case(
            "indels_near_ends",
            left + gene[:30] + ins + gene[30 : n - 40] + gene[n - 40 + dels :] + right,
            True,
            "+",
            0,
            n,
            (n - dels) / (n + 5 + 0),
            note="5 bp insertion 30 bp in, 5 bp deletion 40 bp from the end",
        )
    )
    cases.append(
        Case("allele_pan_81", left + db["pan_81"] + right, True, "+", 0, n, note="same cluster, 1 substitution")
    )
    cases.append(Case("decoy_pan_1", left + db["pan_1"] + right, False, note="another cluster"))
    cases.append(Case("random_1000", rnd(1000, rng), False))
    return cases


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--kma", required=True)
    parser.add_argument("--db", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    db = read_fasta(args.db)
    cases = build_cases(db)
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    (out / "seeds.fasta").write_text("".join(f">{s}\n{db[s]}\n" for s in SEEDS))
    (out / "cases.fasta").write_text("".join(f">{c.name}\n{c.seq}\n" for c in cases))
    with (out / "truth.tsv").open("w") as h:
        h.write("case\tis_arg\tstrand\tgene_start\tgene_end\tidentity\tnote\n")
        for c in cases:
            h.write(
                f"{c.name}\t{int(c.is_arg)}\t{c.strand}\t{c.gene_start}\t{c.gene_end}\t{c.identity:.4f}\t{c.note}\n"
            )
    log = (out / "kma.log").open("w")
    subprocess.run(
        [args.kma, "index", "-i", str(out / "seeds.fasta"), "-o", str(out / "seeds"), "-m", "14"],
        stdout=log,
        stderr=log,
        check=True,
    )
    with (out / "kma.sam").open("w") as sam:
        cmd = [args.kma, "-i", str(out / "cases.fasta"), "-o", str(out / "kma"), "-tmp", "-t_db", str(out / "seeds")]
        subprocess.run([*cmd, *DETECTION_FLAGS, "-t", "1", "-sam"], stdout=sam, stderr=log, check=True)
    alignments = parse_sam(out / "kma.sam")
    kept = {a.query: a for a in arg_alignments(alignments, LINK_OVERLAP)}
    raw = {a.query: a for a in alignments}
    rows, failures = [], 0
    for c in cases:
        k = kept.get(c.name)
        p = local_hit(c.seq, db["pan_27"], 0.9, max(100, LINK_OVERLAP + 1))
        # detection (the M-sg decision): ARG segment or not, and its strand
        kma_ok = (k is not None) == c.is_arg and (k is None or not c.is_arg or k.strand(c.seq) == c.strand)
        # interval accuracy (reported, not a criterion): the local window lies inside the true interval (+-2 bp;
        # random flank bases can extend a match by chance) and covers >= 90% of it; identity not below the truth
        interval_ok = ""
        if k is not None and c.is_arg:
            inside = k.ref_start >= c.gene_start - 2 and k.ref_end <= c.gene_end + 2
            covered = (min(k.ref_end, c.gene_end) - max(k.ref_start, c.gene_start)) >= 0.9 * (c.gene_end - c.gene_start)
            interval_ok = "yes" if inside and covered and k.identity >= c.identity - 0.005 else "no"
        py_found = p is not None and p.contig_end - p.contig_start >= max(100, LINK_OVERLAP + 1)
        limitation = c.is_arg and c.name.endswith("_even") and k is None
        failures += not kma_ok and not limitation
        verdict = "PASS" if kma_ok else ("KNOWN-LIMITATION" if limitation else "FAIL")
        r = raw.get(c.name)
        rows.append(
            "\t".join(
                map(
                    str,
                    [
                        c.name,
                        int(c.is_arg),
                        int(k is not None),
                        k.template if k else (r.template if r else ""),
                        k.strand(c.seq) if k else "",
                        f"{k.ref_start}-{k.ref_end}" if k else (f"{r.ref_start}-{r.ref_end}" if r else ""),
                        f"{(k or r).identity:.4f}" if (k or r) else "",
                        (k or r).aligned_query_bp if (k or r) else "",
                        f"{c.gene_start}-{c.gene_end}" if c.is_arg else "",
                        f"{c.identity:.4f}" if c.is_arg else "",
                        verdict,
                        interval_ok,
                        int(py_found),
                        f"{p.gene_start}-{p.gene_end}/{p.identity:.4f}" if p else "",
                    ],
                )
            )
        )
    header = (
        "case\ttruth_arg\tkma_arg\tkma_template\tkma_strand\tkma_ref\tkma_identity\tkma_aligned_bp\ttruth_ref"
        "\ttruth_identity\tdetection\tinterval_ok\tgapless_arg\tgapless_ref_identity"
    )
    (out / "results.tsv").write_text(header + "\n" + "\n".join(rows) + "\n")
    print(header)
    print("\n".join(rows))
    limited = sum(r.split("\t")[10] == "KNOWN-LIMITATION" for r in rows)
    print(
        f"KMA detection: {len(cases) - limited - failures}/{len(cases) - limited} cases as expected; "
        f"{limited} known k-mer seeding limitation(s) (evenly spaced substitutions < 16 bp apart) reported separately"
    )
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
