"""The legacy target extractor: every scaffold with a KMA hit to the selection database (plan §3 point 5, D16)."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Protocol

from argextender.assemble.spades import Assembly
from argextender.recruit.kma import Kma, match_asm, write_selected


@dataclass(frozen=True)
class Selection:
    targets: Path  # FASTA of the next targets (empty file: nothing selected)
    frag: Path | None  # the selection run's .frag.gz (None if no selection run happened)
    frag_raw: Path | None
    contigs: int


class TargetExtractor(Protocol):
    def extract(self, assembly: Assembly, out_dir: Path) -> Selection: ...


@dataclass
class LegacyScaffoldSelection:
    """`kma -i scaffolds.fasta ... -t_db SELECTION_DB -ID 50 -na -nc -a -proxi -0.7`, then matchAsm.

    The selection database is the index of the run's initial target database
    (targetAsm.pl indexes it once, before the first round). `source` is the SPAdes output selected
    from: scaffolds.fasta (targetAsm.pl) or, schedule T, contigs.fasta (D58).
    """

    kma: Kma
    selection_db: Path
    source: str = "scaffolds"

    def extract(self, assembly: Assembly, out_dir: Path) -> Selection:
        targets = out_dir / "selected.fasta"
        query = assembly.contigs if self.source == "contigs" else assembly.scaffolds
        if not (query.is_file() and query.stat().st_size > 0):
            targets.write_text("")
            return Selection(targets, None, None, 0)
        out = out_dir / "select.kma"
        self.kma.select(query, self.selection_db, out)
        frag = Path(f"{out}.frag.gz")
        selected = match_asm(frag)
        write_selected(selected, targets)
        raw = Path(f"{out}.frag_raw.gz")
        return Selection(targets, frag, raw if raw.is_file() else None, len(selected))
