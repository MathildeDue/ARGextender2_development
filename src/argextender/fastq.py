"""FASTQ reading, validation of paired inputs, and internal mate-specific read identifiers (D26, D45).

Reads are tracked by their position in the input files. Before KMA, each
record gets an internal identifier `x<index>_<mate>` (mate `1`, `2` or `s` for
singletons) written to a renamed copy of the inputs; KMA's output names then
identify the exact record, and therefore its mate, whatever the original naming
style (`/1 /2`, Illumina comments, SRA). Original header lines are preserved
and restored in everything written for the assembler (V1 E7).
"""

from __future__ import annotations

import gzip
import re
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import IO

from argextender.errors import InputError

MATES = ("1", "2", "s")  # R1, R2, singletons
INTERNAL_RE = re.compile(r"^x(\d+)_([12s])$")


@dataclass(frozen=True)
class FastqRecord:
    header: str  # the full header line without the leading "@" and the newline
    seq: str
    plus: str  # the separator line without the newline (usually "+")
    qual: str

    @property
    def name(self) -> str:
        """First whitespace-separated token of the header (what KMA and targetAsm.pl use)."""
        return self.header.split(maxsplit=1)[0] if self.header.strip() else ""

    def text(self) -> str:
        return f"@{self.header}\n{self.seq}\n{self.plus}\n{self.qual}\n"


def open_text(path: Path) -> IO[str]:
    with path.open("rb") as probe:
        gz = probe.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else path.open()


def read_fastq(path: Path) -> Iterator[FastqRecord]:
    """Records of a FASTQ file (plain or gzip); InputError on malformed records."""
    with open_text(path) as handle:
        n = 0
        while True:
            header = handle.readline()
            if not header:
                return
            if header.strip() == "":
                continue
            seq, plus, qual = handle.readline(), handle.readline(), handle.readline()
            n += 1
            if not header.startswith("@") or not plus.startswith("+") or not qual:
                raise InputError(f"{path}: malformed FASTQ record {n}")
            seq, qual = seq.rstrip("\n"), qual.rstrip("\n")
            if len(seq) != len(qual):
                raise InputError(f"{path}: record {n} has {len(seq)} bases but {len(qual)} quality values")
            yield FastqRecord(header[1:].rstrip("\n"), seq, plus.rstrip("\n"), qual)


def normalise_name(name: str) -> str:
    """Mate-independent read name: the first token without a trailing /1 or /2."""
    return re.sub(r"/[12]$", "", name)


@dataclass(frozen=True)
class ReadSet:
    """Validated input reads: paired R1/R2 (same length, consistent names) and optional singletons."""

    r1: list[FastqRecord]
    r2: list[FastqRecord]
    singletons: list[FastqRecord]

    def files(self) -> dict[str, list[FastqRecord]]:
        return {"1": self.r1, "2": self.r2, "s": self.singletons}


def load_reads(r1: Path, r2: Path, singletons: Path | None = None) -> ReadSet:
    """Read and validate paired-end input (D8, D26).

    R1 and R2 must have the same number of records, and the i-th records must
    carry the same normalised name (`/1 /2` suffixes removed; Illumina and SRA
    style names already share their first token). An empty or missing
    singletons file is allowed.
    """
    a, b = list(read_fastq(r1)), list(read_fastq(r2))
    if len(a) != len(b):
        raise InputError(f"R1 has {len(a)} records but R2 has {len(b)} ({r1}, {r2})")
    for i, (x, y) in enumerate(zip(a, b, strict=True)):
        if normalise_name(x.name) != normalise_name(y.name):
            raise InputError(f"R1 and R2 are out of sync at record {i + 1}: '{x.name}' vs '{y.name}'")
    s = list(read_fastq(singletons)) if singletons is not None and singletons.stat().st_size > 0 else []
    return ReadSet(a, b, s)


def internal_id(index: int, mate: str) -> str:
    return f"x{index}_{mate}"


def parse_internal_id(name: str) -> tuple[int, str]:
    m = INTERNAL_RE.match(name)
    if m is None:
        raise InputError(f"unexpected read identifier in KMA output: '{name}'")
    return int(m.group(1)), m.group(2)


def write_internal_copies(reads: ReadSet, directory: Path) -> dict[str, Path]:
    """Renamed copies of the inputs for KMA (one per mate file; singletons only if present)."""
    directory.mkdir(parents=True, exist_ok=True)
    out = {}
    for mate, records in reads.files().items():
        if mate == "s" and not records:
            continue
        path = directory / f"reads_internal_{mate}.fastq"
        with path.open("w") as handle:
            for i, r in enumerate(records):
                handle.write(f"@{internal_id(i, mate)}\n{r.seq}\n+\n{r.qual}\n")
        out[mate] = path
    return out


def write_records(records: list[FastqRecord], path: Path) -> None:
    with path.open("w") as handle:
        for r in records:
            handle.write(r.text())
