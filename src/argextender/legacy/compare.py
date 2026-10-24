"""Compare two instrumented legacy runs iteration by iteration (vendored script vs the stopping-corrected comparator).

Two runs execute the same commands for as long as their per-iteration
snapshots are identical, so the length of the identical prefix shows where
their execution first differs. Snapshot files are compared by content:
compressed files after decompression; KMA `.mapstat` files without their `##`
header lines (they hold the date and the command line with run-specific
paths); the SPAdes log is skipped (timestamps, paths).
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path

from argextender.legacy.harness import OUTPUT_SUFFIXES

SKIPPED_SNAPSHOT_FILES = ("spades.spades.log",)


def comparable_content(path: Path) -> bytes:
    data = path.read_bytes()
    if path.suffix == ".gz":
        data = gzip.decompress(data)
    if path.name.endswith(".mapstat"):
        data = b"".join(line for line in data.splitlines(keepends=True) if not line.startswith(b"##"))
    return data


def snapshot_dirs(iters_dir: Path) -> list[Path]:
    return sorted(p for p in iters_dir.glob("iter_*") if p.is_dir()) if iters_dir.is_dir() else []


def snapshots_equal(a: Path, b: Path) -> bool:
    names_a = {p.name for p in a.iterdir() if p.name not in SKIPPED_SNAPSHOT_FILES}
    names_b = {p.name for p in b.iterdir() if p.name not in SKIPPED_SNAPSHOT_FILES}
    return names_a == names_b and all(comparable_content(a / n) == comparable_content(b / n) for n in names_a)


@dataclass(frozen=True)
class RunComparison:
    snapshots_a: int
    snapshots_b: int
    identical_prefix: int  # leading iterations whose snapshots are identical
    first_difference: int | None  # index of the first differing iteration (None: no difference in the shared range)
    final_outputs_identical: bool | None  # None if either run lacks final outputs

    @property
    def b_is_prefix_of_a(self) -> bool:
        """Every snapshot of run b equals the corresponding snapshot of run a."""
        return self.identical_prefix == self.snapshots_b <= self.snapshots_a


def compare_runs(prefix_a: Path, prefix_b: Path, complete_only: bool = True) -> RunComparison:
    """Compare run a (e.g. the vendored script) with run b (e.g. the comparator).

    With `complete_only`, a trailing snapshot without the selection output
    (the iteration a killed job was in) is ignored.
    """

    def snaps(prefix: Path) -> list[Path]:
        found = snapshot_dirs(Path(f"{prefix}.legacy_work") / "out.iters")
        if complete_only and found and not (found[-1] / "select.tmp.target.index.fasta").is_file():
            found = found[:-1]
        return found

    sa, sb = snaps(prefix_a), snaps(prefix_b)
    prefix = 0
    first = None
    for x, y in zip(sa, sb, strict=False):
        if not snapshots_equal(x, y):
            first = prefix
            break
        prefix += 1
    finals: bool | None = None
    files_a = [Path(f"{prefix_a}{s}") for s in OUTPUT_SUFFIXES]
    files_b = [Path(f"{prefix_b}{s}") for s in OUTPUT_SUFFIXES]
    if all(f.is_file() for f in files_a + files_b):
        finals = all(comparable_content(x) == comparable_content(y) for x, y in zip(files_a, files_b, strict=True))
    return RunComparison(len(sa), len(sb), prefix, first, finals)
