"""Access to the input reads during a run: in memory (`memory`) or by streaming the files (`stream`).

Both stores give the workflow exactly the same things, so a run's results do not depend on the store:

* the numbers of read pairs and singletons, after validating R1/R2 (equal record counts, the i-th records
  carrying the same normalised name; D26) and writing the internal renamed copies for KMA (D45);
* the original names of given records (`x<index>_<mate>` -> name, for the history and recruited_reads.txt);
* the pool FASTQs for the assembler: the original records of the given pairs (both mates) and singletons,
  in record order, byte-identical to `FastqRecord.text()`;
* read templates for schedules B and C: `>x<i>_1`, `>x<i>_2` per pair in index order, then singletons.

`MemoryStore` holds all records (the M3 implementation, ~18 GB on a CAMI sample). `StreamStore` holds only
the file paths and the counts, and reads the original files sequentially whenever records are needed, as
targetAsm.pl's extractFastqById does, but by record position (D47), so mates stay paired. A pass stops
after the highest requested record.
"""

from __future__ import annotations

from collections.abc import Collection, Iterator
from pathlib import Path
from typing import IO, Protocol

from argextender.errors import InputError
from argextender.fastq import (
    FastqRecord,
    ReadSet,
    internal_id,
    load_reads,
    normalise_name,
    open_text,
    read_fastq,
    write_internal_copies,
)

READ_STORES = ("memory", "stream")
Key = tuple[int, str]  # (record index, mate "1" | "2" | "s")


class ReadStore(Protocol):
    pairs: int
    singletons: int

    def names(self, keys: Collection[Key]) -> dict[Key, str]: ...

    def write_pool(
        self,
        pairs: Collection[int],
        singles: Collection[int],
        out_1: Path,
        out_2: Path,
        out_s: Path,
        names_for: Collection[Key] = (),
    ) -> dict[Key, str]: ...

    def write_templates(self, pairs: Collection[int], singles: Collection[int], handle: IO[str]) -> None: ...


class MemoryStore:
    """All records in memory (the original implementation)."""

    def __init__(self, reads: ReadSet) -> None:
        self.reads = reads
        self.pairs = len(reads.r1)
        self.singletons = len(reads.singletons)

    @classmethod
    def prepare(cls, r1: Path, r2: Path, s: Path | None, copies: Path) -> tuple[MemoryStore, dict[str, Path]]:
        reads = load_reads(r1, r2, s)
        return cls(reads), write_internal_copies(reads, copies)

    def names(self, keys: Collection[Key]) -> dict[Key, str]:
        files = self.reads.files()
        return {(i, m): files[m][i].name for i, m in keys}

    def write_pool(
        self,
        pairs: Collection[int],
        singles: Collection[int],
        out_1: Path,
        out_2: Path,
        out_s: Path,
        names_for: Collection[Key] = (),
    ) -> dict[Key, str]:
        p, s = sorted(pairs), sorted(singles)
        for path, records in (
            (out_1, [self.reads.r1[i] for i in p]),
            (out_2, [self.reads.r2[i] for i in p]),
            (out_s, [self.reads.singletons[i] for i in s]),
        ):
            with path.open("w") as handle:
                handle.writelines(r.text() for r in records)
        return self.names(names_for)

    def write_templates(self, pairs: Collection[int], singles: Collection[int], handle: IO[str]) -> None:
        for i in sorted(pairs):
            handle.write(
                f">{internal_id(i, '1')}\n{self.reads.r1[i].seq}\n>{internal_id(i, '2')}\n{self.reads.r2[i].seq}\n"
            )
        for i in sorted(singles):
            handle.write(f">{internal_id(i, 's')}\n{self.reads.singletons[i].seq}\n")


class StreamStore:
    """Only paths and counts in memory; records are read from the input files when needed."""

    def __init__(self, r1: Path, r2: Path, s: Path | None, pairs: int, singletons: int) -> None:
        self.r1, self.r2 = r1, r2
        self.s = s if s is not None and s.stat().st_size > 0 else None
        self.pairs, self.singletons = pairs, singletons

    @classmethod
    def prepare(cls, r1: Path, r2: Path, s: Path | None, copies: Path | None) -> tuple[StreamStore, dict[str, Path]]:
        """One pass: validate R1/R2 exactly as load_reads does and write the internal copies (unless
        `copies` is None: validation only)."""
        if copies is None:
            return cls._validate(r1, r2, s)
        copies.mkdir(parents=True, exist_ok=True)
        out = {"1": copies / "reads_internal_1.fastq", "2": copies / "reads_internal_2.fastq"}
        n = 0
        with out["1"].open("w") as h1, out["2"].open("w") as h2:
            it1, it2 = read_fastq(r1), read_fastq(r2)
            while True:
                x, y = next(it1, None), next(it2, None)
                if x is None or y is None:
                    if x is not None or y is not None:
                        a = n + (x is not None) + sum(1 for _ in it1)
                        b = n + (y is not None) + sum(1 for _ in it2)
                        raise InputError(f"R1 has {a} records but R2 has {b} ({r1}, {r2})")
                    break
                if normalise_name(x.name) != normalise_name(y.name):
                    raise InputError(f"R1 and R2 are out of sync at record {n + 1}: '{x.name}' vs '{y.name}'")
                h1.write(f"@{internal_id(n, '1')}\n{x.seq}\n+\n{x.qual}\n")
                h2.write(f"@{internal_id(n, '2')}\n{y.seq}\n+\n{y.qual}\n")
                n += 1
        singles = 0
        if s is not None and s.stat().st_size > 0:
            out["s"] = copies / "reads_internal_s.fastq"
            with out["s"].open("w") as hs:
                for r in read_fastq(s):
                    hs.write(f"@{internal_id(singles, 's')}\n{r.seq}\n+\n{r.qual}\n")
                    singles += 1
            if singles == 0:  # as write_internal_copies: no copy for a singletons file without records
                out.pop("s").unlink()
        return cls(r1, r2, s, n, singles), out

    @classmethod
    def _validate(cls, r1: Path, r2: Path, s: Path | None) -> tuple[StreamStore, dict[str, Path]]:
        n = 0
        it1, it2 = read_fastq(r1), read_fastq(r2)
        while True:
            x, y = next(it1, None), next(it2, None)
            if x is None or y is None:
                if x is not None or y is not None:
                    a = n + (x is not None) + sum(1 for _ in it1)
                    b = n + (y is not None) + sum(1 for _ in it2)
                    raise InputError(f"R1 has {a} records but R2 has {b} ({r1}, {r2})")
                break
            if normalise_name(x.name) != normalise_name(y.name):
                raise InputError(f"R1 and R2 are out of sync at record {n + 1}: '{x.name}' vs '{y.name}'")
            n += 1
        singles = sum(1 for _ in read_fastq(s)) if s is not None and s.stat().st_size > 0 else 0
        return cls(r1, r2, s, n, singles), {}

    def first_name(self) -> str:
        return next((r.name for r in read_fastq(self.r1)), "")

    def _scan(self, wanted_pairs: set[int], wanted_singles: set[int]) -> Iterator[tuple[str, int, FastqRecord]]:
        """Records of the wanted pairs (mate "1" and "2") and singletons, in record order.

        The files were validated when the run started (and are checked by checksum on resume), so records
        not wanted are only stepped over; wanted ones are parsed exactly as read_fastq does.
        """
        if wanted_pairs:
            last = max(wanted_pairs)
            with open_text(self.r1) as h1, open_text(self.r2) as h2:
                for i, (x, y) in enumerate(zip(_raw(h1), _raw(h2), strict=False)):
                    if i in wanted_pairs:
                        yield "1", i, _record(x)
                        yield "2", i, _record(y)
                    if i >= last:
                        break
        if wanted_singles and self.s is not None:
            last = max(wanted_singles)
            with open_text(self.s) as hs:
                for i, r in enumerate(_raw(hs)):
                    if i in wanted_singles:
                        yield "s", i, _record(r)
                    if i >= last:
                        break

    def names(self, keys: Collection[Key]) -> dict[Key, str]:
        keys = set(keys)
        pairs = {i for i, m in keys if m != "s"}
        singles = {i for i, m in keys if m == "s"}
        return {(i, m): r.name for m, i, r in self._scan(pairs, singles) if (i, m) in keys}

    def write_pool(
        self,
        pairs: Collection[int],
        singles: Collection[int],
        out_1: Path,
        out_2: Path,
        out_s: Path,
        names_for: Collection[Key] = (),
    ) -> dict[Key, str]:
        wanted = set(names_for)
        pool_p, pool_s = set(pairs), set(singles)
        scan_p = pool_p | {i for i, m in wanted if m != "s"}
        scan_s = pool_s | {i for i, m in wanted if m == "s"}
        found: dict[Key, str] = {}
        with out_1.open("w") as h1, out_2.open("w") as h2, out_s.open("w") as hs:
            for m, i, r in self._scan(scan_p, scan_s):
                if (i, m) in wanted:
                    found[(i, m)] = r.name
                if (m != "s" and i in pool_p) or (m == "s" and i in pool_s):
                    (h1 if m == "1" else h2 if m == "2" else hs).write(r.text())
        return found

    def write_templates(self, pairs: Collection[int], singles: Collection[int], handle: IO[str]) -> None:
        for m, i, r in self._scan(set(pairs), set(singles)):
            handle.write(f">{internal_id(i, m)}\n{r.seq}\n")


def _raw(handle: IO[str]) -> Iterator[tuple[str, str, str, str]]:
    """The four raw lines of each record, skipping blank lines between records as read_fastq does."""
    readline = handle.readline
    while True:
        header = readline()
        if not header:
            return
        if header.strip() == "":
            continue
        yield header, readline(), readline(), readline()


def _record(lines: tuple[str, str, str, str]) -> FastqRecord:
    header, seq, plus, qual = lines
    return FastqRecord(header[1:].rstrip("\n"), seq.rstrip("\n"), plus.rstrip("\n"), qual.rstrip("\n"))


def open_store(
    kind: str, r1: Path, r2: Path, s: Path | None, copies: Path
) -> tuple[MemoryStore | StreamStore, dict[str, Path]]:
    """Validate the inputs and write the internal copies (a new run)."""
    if kind == "memory":
        return MemoryStore.prepare(r1, r2, s, copies)
    if kind == "stream":
        return StreamStore.prepare(r1, r2, s, copies)
    raise ValueError(f"unknown read store {kind!r}; choose one of {READ_STORES}")


def reopen_store(
    kind: str, r1: Path, r2: Path, s: Path | None, pairs: int, singletons: int
) -> MemoryStore | StreamStore:
    """The store of a resumed run (inputs already verified by checksum against the checkpoint)."""
    if kind == "memory":
        return MemoryStore(load_reads(r1, r2, s))
    return StreamStore(r1, r2, s, pairs, singletons)
