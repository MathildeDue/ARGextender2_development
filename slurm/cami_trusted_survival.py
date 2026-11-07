"""Per-round survival of the previous round's contigs (the D57 risk check for schedule T).

Schedule T recruits reads only to the 400 bp ends of the previous round's selected contigs, so the middle
of a long contig gets few or no reads; the complete contigs go to SPAdes as --trusted-contigs. This checks,
for every round r >= 1, whether the long contigs selected in round r - 1 (> 2 x 400 bp) come back:

  prev_long            long contigs selected in round r - 1
  middle_kmers         31-mers of their middles (wholly between the two 400 bp ends)
  middle_kept_scaff    share of those middle 31-mers found in round r's scaffolds (either strand)
  long_intact_scaff    long contigs with >= 95% of all their 31-mers inside one scaffold of round r
  middle_kept_sel      the same two on round r's selected contigs (what the next round carries forward)
  long_intact_sel
  middle_in_final      share of the middle 31-mers found in the run's last selected contigs

Run on A-scaffold as well as a control: A re-recruits whole contigs, so its turnover between rounds is
the normal level. Exact 31-mers: a small sequence change also counts as loss; order is checked only by
the one-scaffold rule. Survival is not read support: a T middle can survive because it is resupplied as a
trusted contig. Reads the run directories only.

Usage: python cami_trusted_survival.py --bench runs/cami/bench_182133 --sample sample_6
       [--arms T-scaffold,A-scaffold] --out FILE.tsv
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from argextender.eval.align import revcomp
from argextender.graph.graph_selection import CONTIG_END_BP
from argextender.targets import read_fasta_records

K = 31
INTACT = 0.95
COLUMNS = (
    "sample",
    "arm",
    "round",
    "prev_long",
    "middle_kmers",
    "middle_kept_scaff",
    "long_intact_scaff",
    "middle_kept_sel",
    "long_intact_sel",
    "middle_in_final",
)


def kmers(seq: str) -> list[str]:
    return [seq[i : i + K] for i in range(len(seq) - K + 1)]


def index(fasta: Path) -> dict[str, int]:
    """31-mer -> record number (both strands); -1 if it occurs in several records."""
    where: dict[str, int] = {}
    for i, (_, seq) in enumerate(read_fasta_records(fasta) if fasta.is_file() else []):
        for strand in (seq, revcomp(seq)):
            for km in kmers(strand):
                if where.setdefault(km, i) != i:
                    where[km] = -1
    return where


def middle(seq: str) -> list[str]:
    """The 31-mers lying wholly between the two ends."""
    return kmers(seq[CONTIG_END_BP:-CONTIG_END_BP])


def survival(contigs: list[str], where: dict[str, int]) -> tuple[int, int, int]:
    """(middle 31-mers found, middle 31-mers, contigs >= 95% inside one record)."""
    found = total = intact = 0
    for seq in contigs:
        mid = middle(seq)
        total += len(mid)
        found += sum(km in where for km in mid)
        counts: dict[int, int] = {}
        all_kmers = kmers(seq)
        for km in all_kmers:
            i = where.get(km)
            if i is not None and i >= 0:
                counts[i] = counts.get(i, 0) + 1
        intact += max(counts.values(), default=0) >= INTACT * len(all_kmers)
    return found, total, intact


def share(found: int, total: int) -> str:
    return f"{found / total:.4f}" if total else ""


def rows_for(work: Path, sample: str, arm: str) -> list[dict[str, object]]:
    rounds = sorted(work.glob("round_*"))
    final = index(rounds[-1] / "selected.fasta")
    out = []
    for prev_dir, rd in zip(rounds, rounds[1:], strict=False):  # each round with the one before it
        prev = [s for _, s in read_fasta_records(prev_dir / "selected.fasta") if len(s) > 2 * CONTIG_END_BP]
        f_sc, total, i_sc = survival(prev, index(rd / "spades" / "scaffolds.fasta"))
        f_sel, _, i_sel = survival(prev, index(rd / "selected.fasta"))
        f_fin, _, _ = survival(prev, final)
        out.append(
            {
                "sample": sample,
                "arm": arm,
                "round": int(rd.name.split("_")[1]),
                "prev_long": len(prev),
                "middle_kmers": total,
                "middle_kept_scaff": share(f_sc, total),
                "long_intact_scaff": i_sc,
                "middle_kept_sel": share(f_sel, total),
                "long_intact_sel": i_sel,
                "middle_in_final": share(f_fin, total),
            }
        )
        print(arm, out[-1], flush=True)
    return out


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bench", type=Path, required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--arms", default="T-scaffold,A-scaffold")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if a.out.exists():
        sys.exit(f"error: {a.out} exists")
    rows = []
    for arm in a.arms.split(","):
        work = a.bench / arm / a.sample / f"{a.sample}.argx_work"
        if not work.is_dir():
            sys.exit(f"error: no run directory {work}")
        rows += rows_for(work, a.sample, arm)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w") as h:
        h.write("\t".join(COLUMNS) + "\n")
        h.writelines("\t".join(str(r[c]) for c in COLUMNS) + "\n" for r in rows)


if __name__ == "__main__":
    main()
