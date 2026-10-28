"""Validate the CAMI scorer and read placement on the real sample truth (before any A/B/C output is scored).

(a) GSA windows: for every recoverable target locus inside a GSA interval, the GSA sequence from up to
    10 kb before to 10 kb after the gene (cut inside its GSA contig). GSA contigs equal the genome, so the
    whole flank on each side must be correct, with no join and nothing unscored.
(b) Perturbed contigs from the genomes around the same loci (gene orientation, random flank lengths
    300-3,000 bp, random overall orientation): exact; a chimera (600 random bp after the downstream
    flank); two substitutions in one window of the downstream flank (breakpoint at the first); an N gap
    (scoring stops). Every expected correct / incorrect / unscored length is known.
(c) Read placement: the first N read pairs of the sample placed with minimap2 (refreads.MINIMAP2_READS);
    agreement of the placement's genome with CAMI's genome of origin, by mapping quality.

Writes OUT/contigs.tsv (expected vs scored per case), OUT/reads.tsv, OUT/summary.txt; exits 1 if a GSA
window or a perturbed case disagrees with its expectation.

Usage: python cami_validate.py --truth DIR --reads-1 FQ --reads-2 FQ --minimap2 PATH --threads N --out DIR
"""

from __future__ import annotations

import argparse
import random
import sys
from collections import Counter
from pathlib import Path

from cami_evaluate import build_index, run_minimap2

from argextender.eval.align import revcomp
from argextender.eval.cami import load_truth, rows
from argextender.eval.refreads import MINIMAP2_READS, read_origins, read_placements
from argextender.eval.refscore import MINIMAP2_CONTIGS, assess, parse_paf
from argextender.fastq import read_fastq

WINDOW_BP = 10_000


def read_fasta_files(files: list[Path], wanted: set[str] | None = None) -> dict[str, str]:
    out: dict[str, str] = {}
    for f in files:
        name, chunks = None, []
        with f.open() as h:
            for line in h:
                if line.startswith(">"):
                    if name is not None and (wanted is None or name in wanted):
                        out[name] = "".join(chunks)
                    name, chunks = line[1:].split()[0], []
                else:
                    chunks.append(line.strip())
        if name is not None and (wanted is None or name in wanted):
            out[name] = "".join(chunks)
    return out


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--truth", type=Path, required=True)
    p.add_argument("--reads-1", type=Path, required=True)
    p.add_argument("--reads-2", type=Path, required=True)
    p.add_argument("--minimap2", required=True)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--pairs", type=int, default=100_000)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    out = a.out
    out.mkdir(parents=True, exist_ok=False)
    rng = random.Random(2026)
    truth = load_truth(a.truth)
    targets = [lc for lc in truth.loci if lc.target and lc.recoverable and lc.status != "unassigned"]
    genome = read_fasta_files(truth.genome_files, {lc.accession for lc in targets})
    gsa = [r for r in rows(a.truth / "gsa_intervals.tsv") if r["accession"] in genome]

    cases: list[tuple[str, str, str, tuple[int, int, int], tuple[int, int, int]]] = []  # name, seq, locus, up, down
    for lc in targets:
        g = genome[lc.accession]
        iv = next(
            (
                r
                for r in gsa
                if r["accession"] == lc.accession and int(r["start"]) <= lc.start and int(r["end"]) >= lc.end
            ),
            None,
        )
        plus = lc.strand == "+"
        if iv is not None:  # (a) a window of the GSA contig
            s0 = max(int(iv["start"]), lc.start - WINDOW_BP)
            s1 = min(int(iv["end"]), lc.end + WINDOW_BP)
            seq = g[s0 - 1 : s1]
            left, right = lc.start - s0, s1 - lc.end
            up, down = (left, right) if plus else (right, left)
            cases.append((f"gsa|{lc.id}", seq, lc.id, (up, 0, 0), (down, 0, 0)))
        # (b) perturbed contigs, built in gene orientation
        u = min(rng.randint(300, 3000), (lc.start - 1) if plus else (len(g) - lc.end))
        d = min(rng.randint(300, 3000), (len(g) - lc.end) if plus else (lc.start - 1))
        if d < 400 or u < 1:
            continue
        span = g[lc.start - 1 - u : lc.end + d] if plus else revcomp(g[lc.start - 1 - d : lc.end + u])
        gene_len = lc.end - lc.start + 1
        up_f, gene, down_f = span[:u], span[u : u + gene_len], span[u + gene_len :]
        flip = rng.random() < 0.5

        def emit(
            kind: str,
            dn: str,
            exp_down: tuple[int, int, int],
            lc_id: str = lc.id,
            head: str = up_f + gene,
            flip: bool = flip,
            u: int = u,
        ) -> None:
            seq = head + dn
            cases.append((f"{kind}|{lc_id}", revcomp(seq) if flip else seq, lc_id, (u, 0, 0), exp_down))

        emit("exact", down_f, (d, 0, 0))
        emit("chimera", down_f + "".join(rng.choice("ACGT") for _ in range(600)), (d, 600, 0))
        m = rng.randint(1, max(1, d // 100 - 2))
        x = list(down_f)
        for pos in (100 * m + 20, 100 * m + 50):
            x[pos] = {"A": "C", "C": "G", "G": "T", "T": "A"}.get(x[pos], "A")
        emit("subs", "".join(x), (100 * m + 20, d - (100 * m + 20), 0))
        gap = rng.randint(100, d - 200)
        emit("ngap", down_f[:gap] + "N" * 50 + down_f[gap + 50 :], (gap, 0, d - gap))

    fasta = out / "cases.fasta"
    fasta.write_text("".join(f">{n}\n{s}\n" for n, s, *_ in cases))
    contigs = {n: s for n, s, *_ in cases}
    index = build_index(a.minimap2, truth.genome_files, out / "genomes.asm5.mmi", a.threads, "asm5")
    chosen, off = assess(
        parse_paf(run_minimap2(a.minimap2, MINIMAP2_CONTIGS, index, fasta, a.threads)), contigs, truth.loci
    )
    got = {x.contig: x for x in chosen}
    tally: Counter[tuple[str, str]] = Counter()
    with (out / "contigs.tsv").open("w") as h:
        h.write("case\tlocus\texpected_up\texpected_down\tcredited_locus\tgot_up\tgot_down\tend_down\tok\n")
        for name, _seq, lid, eu, ed in cases:
            x = got.get(name)
            gu = (x.up.correct, x.up.incorrect, x.up.unscored) if x else None
            gd = (x.down.correct, x.down.incorrect, x.down.unscored) if x else None
            ok = gu == eu and gd == ed
            tally[(name.split("|")[0], "ok" if ok else "differs")] += 1
            h.write(
                f"{name}\t{lid}\t{eu}\t{ed}\t{x.locus.id if x else ''}\t{gu}\t{gd}\t{x.down.reason if x else ''}\t"
                f"{int(ok)}\n"
            )
    (out / "cases.fasta").unlink()

    # (c) read placement
    reads = out / "reads.fq"
    names: set[str] = set()
    with reads.open("w") as h:
        for fq in (a.reads_1, a.reads_2):
            for i, r in enumerate(read_fastq(fq)):
                if i >= a.pairs:
                    break
                names.add(r.name)
                h.write(f"@{r.name}\n{r.seq}\n+\n{r.qual}\n")
    placements = read_placements(run_minimap2(a.minimap2, MINIMAP2_READS, truth.genome_files, reads, a.threads))
    reads.unlink()
    origins = read_origins(a.truth / "reads_mapping.tsv.gz", names)
    rc: Counter[str] = Counter()
    for n in names:
        o, pl = origins.get(n, "?"), placements.get(n)
        if o.startswith("hASV"):
            rc["human"] += 1
        elif pl is None:
            rc["unplaced"] += 1
        elif pl.mapq == 0:
            rc["mapq0"] += 1
        else:
            rc["agree" if truth.seq_genome.get(pl.accession) == o else "disagree"] += 1
    (out / "reads.tsv").write_text("category\treads\n" + "".join(f"{k}\t{v}\n" for k, v in sorted(rc.items())))
    placed = rc["agree"] + rc["disagree"]
    lines = [f"{k}: {v}" for k, v in sorted(tally.items())]
    lines.append(f"contigs without a target locus: {len(off)}")
    lines.append(
        f"reads: {dict(rc)}; agreement among placed (mapq > 0, non-human): {rc['agree'] / placed:.4f}"
        if placed
        else "reads: none placed"
    )
    (out / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    sys.exit(1 if any(v for (k, s), v in tally.items() if s == "differs") else 0)


if __name__ == "__main__":
    main()
