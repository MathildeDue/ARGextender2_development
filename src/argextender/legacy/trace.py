"""Turn the instrumented legacy run's per-iteration snapshots into rounds.tsv.

The instrumentation patch copies files into <output>.iters/iter_NNN/ with a
stage prefix: `target.` (the iteration's recruitment target), `recruit.`
(recruitment KMA output and read-ID list), `select.` (contig selection KMA
output and the next target), `spades.` (assembly outputs).
"""

from __future__ import annotations

import csv
import gzip
from dataclasses import asdict, dataclass, fields
from pathlib import Path

READ_IDS = "recruit.tmp.target.reads"
MAPSTAT = "recruit.tmp.target.kma.mapstat"
SCAFFOLDS = "spades.scaffolds.fasta"
SELECTED = "select.tmp.target.index.fasta"
READ_COUNT_ALN_COLUMN = 13  # 0-based; KMA -ef mapstat column 14 = readCountAln


@dataclass(frozen=True)
class RoundRow:
    iteration: int
    target_seqs: int
    target_bp: int
    recruited_read_ids: int
    readcount_aln: int
    assembled: bool
    scaffolds: int
    scaffold_bp: int
    selected_contigs: int
    selected_bp: int


def fasta_stats(path: Path) -> tuple[int, int]:
    """Number of records and total bases; (0, 0) if the file is missing."""
    if not path.exists():
        return 0, 0
    n = bp = 0
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                n += 1
            else:
                bp += len(line.strip())
    return n, bp


def count_lines(path: Path) -> int:
    if not path.exists():
        return 0
    with path.open() as handle:
        return sum(1 for line in handle if line.strip())


def sum_readcount_aln(path: Path) -> int:
    if not path.exists():
        return 0
    total = 0
    with path.open() as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            total += int(line.rstrip("\n").split("\t")[READ_COUNT_ALN_COLUMN])
    return total


def target_file(iter_dir: Path) -> Path | None:
    matches = sorted(iter_dir.glob("target.*"))
    return matches[0] if matches else None


def parse_iteration(iter_dir: Path) -> RoundRow:
    target = target_file(iter_dir)
    target_seqs, target_bp = fasta_stats(target) if target else (0, 0)
    scaffolds, scaffold_bp = fasta_stats(iter_dir / SCAFFOLDS)
    selected, selected_bp = fasta_stats(iter_dir / SELECTED)
    return RoundRow(
        iteration=int(iter_dir.name.split("_")[1]),
        target_seqs=target_seqs,
        target_bp=target_bp,
        recruited_read_ids=count_lines(iter_dir / READ_IDS),
        readcount_aln=sum_readcount_aln(iter_dir / MAPSTAT),
        assembled=(iter_dir / SCAFFOLDS).exists(),
        scaffolds=scaffolds,
        scaffold_bp=scaffold_bp,
        selected_contigs=selected,
        selected_bp=selected_bp,
    )


def parse_trace(iters_dir: Path) -> list[RoundRow]:
    return [parse_iteration(d) for d in sorted(iters_dir.glob("iter_*")) if d.is_dir()]


def write_rounds_tsv(rows: list[RoundRow], path: Path) -> None:
    names = [f.name for f in fields(RoundRow)]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=names, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            record = asdict(row)
            record["assembled"] = int(record["assembled"])
            writer.writerow(record)
