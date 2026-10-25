"""Round-by-round parity of a Python `compat` run with an instrumented Perl run (M3 acceptance, P7).

Perl iteration snapshot `iter_NNN` (legacy/patches/keep_intermediates.patch)
corresponds to Python round `round_NNN`. Compared per round: the recruited
read names, the KMA mapstat (without `##` headers, which hold dates and
paths), the round's target sequences, the SPAdes scaffolds and assembly
graph, the selected contigs and the selection `.frag` files; then the number
of rounds and the four final outputs. Read names in the recruitment `.frag.gz`
differ by design (Python runs KMA on internal read identifiers, D45), so that
file is compared through the recruited-name lists.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from argextender.legacy.compare import comparable_content, snapshot_dirs

OUTPUT_SUFFIXES = (".fasta", ".gfa", ".frag.gz", ".frag_raw.gz")
# (label, Perl snapshot file, Python round file)
ROUND_FILES = (
    ("mapstat", "recruit.tmp.target.kma.mapstat", "recruit.mapstat"),
    ("scaffolds", "spades.scaffolds.fasta", "spades/scaffolds.fasta"),
    ("assembly_graph", "spades.assembly_graph_with_scaffolds.gfa", "spades/assembly_graph_with_scaffolds.gfa"),
    ("selected", "select.tmp.target.index.fasta", "selected.fasta"),
    ("select_frag", "select.tmp.target.kma.frag.gz", "select.kma.frag.gz"),
    ("select_frag_raw", "select.tmp.target.kma.frag_raw.gz", "select.kma.frag_raw.gz"),
)


def _same(a: Path, b: Path) -> bool:
    if not a.is_file() and not b.is_file():
        return True
    if a.is_file() != b.is_file():
        return False
    return comparable_content(a) == comparable_content(b)


def _fasta_sequences(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, list[str]]] = []
    for line in path.read_text().splitlines() if path.is_file() else []:
        if line.startswith(">"):
            records.append((line[1:].split()[0], []))
        elif records:
            records[-1][1].append(line.strip())
    return [(n, "".join(s)) for n, s in records]


@dataclass
class RoundParity:
    round: int
    differences: list[str] = field(default_factory=list)

    @property
    def identical(self) -> bool:
        return not self.differences


@dataclass
class Parity:
    perl_rounds: int
    python_rounds: int
    rounds: list[RoundParity]
    output_differences: list[str]

    @property
    def identical(self) -> bool:
        return (
            self.perl_rounds == self.python_rounds
            and all(r.identical for r in self.rounds)
            and not self.output_differences
        )

    def first_difference(self) -> str | None:
        if self.perl_rounds != self.python_rounds:
            return f"rounds: Perl {self.perl_rounds}, Python {self.python_rounds}"
        for r in self.rounds:
            if r.differences:
                return f"round {r.round}: {', '.join(r.differences)}"
        return f"final outputs: {', '.join(self.output_differences)}" if self.output_differences else None


def compare_round(perl: Path, python: Path, rnd: int) -> RoundParity:
    result = RoundParity(rnd)
    perl_reads = (
        set((perl / "recruit.tmp.target.reads").read_text().split())
        if (perl / "recruit.tmp.target.reads").is_file()
        else set()
    )
    py_reads = (
        set((python / "recruited_reads.txt").read_text().split())
        if (python / "recruited_reads.txt").is_file()
        else set()
    )
    if perl_reads != py_reads:
        result.differences.append(
            f"recruited reads (Perl {len(perl_reads)}, Python {len(py_reads)}, common {len(perl_reads & py_reads)})"
        )
    perl_target = next(iter(sorted(perl.glob("target.*"))), None)
    if perl_target is None or _fasta_sequences(perl_target) != _fasta_sequences(python / "target.fasta"):
        result.differences.append("target sequences")
    for label, perl_name, py_name in ROUND_FILES:
        if not _same(perl / perl_name, python / py_name):
            result.differences.append(label)
    return result


def compare_parity(perl_prefix: Path, python_prefix: Path) -> Parity:
    """Compare an instrumented Perl run (`<prefix>.legacy_work/out.iters`) with a Python run (`<prefix>.argx_work`)."""
    perl_snaps = snapshot_dirs(Path(f"{perl_prefix}.legacy_work") / "out.iters")
    py_rounds = sorted(p for p in Path(f"{python_prefix}.argx_work").glob("round_*") if p.is_dir())
    rounds = [compare_round(a, b, i) for i, (a, b) in enumerate(zip(perl_snaps, py_rounds, strict=False))]
    outputs = [s for s in OUTPUT_SUFFIXES if not _same(Path(f"{perl_prefix}{s}"), Path(f"{python_prefix}{s}"))]
    return Parity(len(perl_snaps), len(py_rounds), rounds, outputs)
