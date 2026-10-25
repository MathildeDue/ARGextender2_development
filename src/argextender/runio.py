"""Run records: event log, per-round counters, read history, manifest (plan §8.2, §11, D31)."""

from __future__ import annotations

import csv
import datetime as dt
import gzip
import json
from dataclasses import asdict, dataclass, fields
from pathlib import Path
from typing import Any

ROUND_FIELDS_DOC = {
    "round": "0 = first recruitment from the seeds; 1.. = loop rounds",
    "direct": "reads recruited by KMA in this round",
    "rescued": "mates added by mate rescue (their mate was direct, they were not)",
}


@dataclass
class RoundRow:
    """Per-round counters (plan §8.2) for schedule A; the active pool is reset after every assembly."""

    round: int
    cycle: int
    n_templates: int
    template_bp: int
    matched_frag_ids: int  # distinct query names in the recruitment .frag.gz
    direct: int  # recruited reads (records) in this round
    rescued: int
    new_direct: int  # direct reads never recruited before (history)
    new_rescued: int
    active_pool: int  # reads passed to the assembler (records, both mates)
    history_total: int  # distinct reads ever recruited
    readcount_aln: int  # Σ readCountAln (compat stop metric)
    assembled: bool
    assembly_mode: str
    scaffolds: int
    scaffold_bp: int
    selected_contigs: int
    selected_bp: int
    stopped_by: str
    seconds: float


def write_rounds(rows: list[RoundRow], path: Path) -> None:
    names = [f.name for f in fields(RoundRow)]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=names, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            record = asdict(row)
            record["assembled"] = int(record["assembled"])
            writer.writerow(record)


class EventLog:
    """`events.jsonl`: one JSON object per step (time, round, event, details)."""

    def __init__(self, path: Path, append: bool = False) -> None:
        self.path = path
        if not append:
            path.write_text("")

    def __call__(self, event: str, **details: Any) -> None:
        record = {"time": dt.datetime.now(dt.UTC).isoformat(), "event": event, **details}
        with self.path.open("a") as handle:
            handle.write(json.dumps(record, default=str) + "\n")


@dataclass(frozen=True)
class HistoryEntry:
    read: str  # original read name (first token of the header)
    mate: str  # 1, 2 or s
    record: int  # 0-based record index in its input file
    first_round: int
    first_cycle: int
    provenance: str  # direct | rescued (at first recruitment)


def write_history(entries: list[HistoryEntry], path: Path) -> None:
    with gzip.open(path, "wt") as handle:
        handle.write("read\tmate\trecord\tfirst_round\tfirst_cycle\tprovenance\n")
        for e in sorted(entries, key=lambda e: (e.first_round, e.mate, e.record)):
            handle.write(f"{e.read}\t{e.mate}\t{e.record}\t{e.first_round}\t{e.first_cycle}\t{e.provenance}\n")


def fasta_stats(path: Path) -> tuple[int, int]:
    """Number of records and total bases of a FASTA file; (0, 0) if missing."""
    if not path.is_file():
        return 0, 0
    n = bp = 0
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                n += 1
            else:
                bp += len(line.strip())
    return n, bp
