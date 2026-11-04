"""KMA commands and outputs, as used by the legacy algorithm (targetAsm.pl; plan §3).

The commands and their flags are the legacy ones (D12: configurable, legacy
values as defaults). Parsers reproduce what targetAsm.pl reads from KMA's
output: recruited query names (`.frag.gz` column 7), summed `readCountAln`
(`.mapstat` column 14), and the contig selection of `matchAsm`.
"""

from __future__ import annotations

import gzip
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

from argextender.errors import ToolError

INDEX_FLAGS = ("-m", "14")
RECRUIT_FLAGS = ("-mem_mode", "-1t1", "-mrc", "0.25", "-ID", "50", "-na", "-nc", "-ef")
SELECT_FLAGS = ("-ID", "50", "-na", "-nc", "-a", "-proxi", "-0.7")
READ_COUNT_ALN_COLUMN = 13  # 0-based; -ef mapstat column 14


@dataclass
class Kma:
    """Runs KMA from one explicit executable; every call is logged as (command, exit code)."""

    exe: str
    threads: int = 1
    log: Path | None = None
    index_flags: tuple[str, ...] = INDEX_FLAGS
    recruit_flags: tuple[str, ...] = RECRUIT_FLAGS
    select_flags: tuple[str, ...] = SELECT_FLAGS
    target_index_flags: tuple[str, ...] | None = None  # the round targets' index; None = index_flags
    calls: list[list[str]] = field(default_factory=list)
    env: dict[str, str] | None = None  # subprocess environment (the tool prefix first on PATH)

    def _run(self, args: list[str], cwd: Path) -> None:
        cmd = [self.exe, *args]
        self.calls.append(cmd)
        with self.log.open("a") if self.log else open("/dev/null", "w") as log:
            log.write("Running cmd:\t" + " ".join(cmd) + "\n")
            log.flush()
            proc = subprocess.run(cmd, cwd=cwd, stdout=log, stderr=subprocess.STDOUT, check=False, env=self.env)
        if proc.returncode != 0:
            raise ToolError(f"KMA failed (exit {proc.returncode}): {' '.join(cmd)}")

    def index(self, fasta: Path, db: Path) -> None:
        """`kma index -i FASTA -o DB -m 14`."""
        self._run(["index", "-i", str(fasta), "-o", str(db), *self.index_flags], db.parent)

    def index_targets(self, fasta: Path, db: Path) -> None:
        """The recruitment index of a round's targets (`index_flags` unless `target_index_flags` are set)."""
        flags = self.index_flags if self.target_index_flags is None else self.target_index_flags
        self._run(["index", "-i", str(fasta), "-o", str(db), *flags], db.parent)

    def recruit(self, reads: list[Path], db: Path, out: Path) -> None:
        """`kma -i READS... -o OUT -tmp -t_db DB -mem_mode -1t1 -mrc 0.25 -ID 50 -na -nc -ef -t T`."""
        args = ["-i", *map(str, reads), "-o", str(out), "-tmp", "-t_db", str(db), *self.recruit_flags]
        self._run([*args, "-t", str(self.threads)], out.parent)

    def align_sam(self, queries: Path, db: Path, out: Path, flags: tuple[str, ...]) -> Path:
        """`kma -i QUERIES -o OUT -tmp -t_db DB FLAGS -t T -sam`; the SAM (KMA's stdout) goes to OUT.sam."""
        cmd = [
            self.exe,
            "-i",
            str(queries),
            "-o",
            str(out),
            "-tmp",
            "-t_db",
            str(db),
            *flags,
            "-t",
            str(self.threads),
            "-sam",
        ]
        self.calls.append(cmd)
        sam = Path(f"{out}.sam")
        with self.log.open("a") if self.log else open("/dev/null", "w") as log, sam.open("w") as stdout:
            log.write("Running cmd:\t" + " ".join(cmd) + "\n")
            log.flush()
            proc = subprocess.run(cmd, cwd=out.parent, stdout=stdout, stderr=log, check=False, env=self.env)
        if proc.returncode != 0:
            raise ToolError(f"KMA failed (exit {proc.returncode}): {' '.join(cmd)}")
        return sam

    def select(self, contigs: Path, db: Path, out: Path) -> None:
        """`kma -i CONTIGS -o OUT -tmp -t_db DB -ID 50 -na -nc -a -proxi -0.7 -t T` (writes .frag_raw.gz)."""
        args = ["-i", str(contigs), "-o", str(out), "-tmp", "-t_db", str(db), *self.select_flags]
        self._run([*args, "-t", str(self.threads)], out.parent)


def frag_query_names(frag: Path) -> set[str]:
    """First token of column 7 of every `.frag.gz` line (targetAsm.pl: `cut -f 7 | cut -f 1 -d " " | sort | uniq`)."""
    names = set()
    with gzip.open(frag, "rt") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 7 and fields[6]:
                names.add(fields[6].split(" ")[0])
    return names


def sum_read_count_aln(mapstat: Path) -> int:
    """Σ readCountAln over a `-ef` mapstat (targetAsm.pl countMatches); 0 if the file is missing."""
    if not mapstat.is_file():
        return 0
    total = 0
    for line in mapstat.read_text().splitlines():
        if line and not line.startswith("#"):
            fields = line.split("\t")
            total += int(fields[READ_COUNT_ALN_COLUMN]) if len(fields) > READ_COUNT_ALN_COLUMN else 0
    return total


def match_asm(frag: Path) -> list[tuple[str, str]]:
    """Selected contigs from a selection `.frag.gz`, as targetAsm.pl's matchAsm writes them.

    Columns 1 (the query, i.e. the whole contig sequence) and 7 (its name) of
    each line; the first occurrence of each name, in file order.
    """
    seen: dict[str, str] = {}
    with gzip.open(frag, "rt") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 7 and fields[6] not in seen:
                seen[fields[6]] = fields[0]
    return list(seen.items())


def write_selected(selected: list[tuple[str, str]], path: Path) -> None:
    """The selected contigs in matchAsm's format (`>name\\nsequence\\n`)."""
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in selected))
