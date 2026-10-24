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


def stopfix_verdict(
    comparison: RunComparison,
    historical_completed: bool,
    historical_reported: int | None,
    historical_stall: int | None,
    corrected_completed: bool,
    corrected_reported: int | None,
) -> tuple[bool, str]:
    """Acceptance of a stopping-corrected run against the historical (vendored-script) run on the same inputs.

    - Historical run completed (it never stalled within the limit): the
      correction must not change execution, so all snapshots, the final
      outputs and the reported iteration count are identical.
    - Historical run killed (it looped after stalling at loop iteration
      `historical_stall`): the corrected run stops there, reporting
      `historical_stall` loop iterations (1 + that many snapshots), and every
      one of its snapshots equals the historical run's.
    """
    if not corrected_completed:
        return False, "corrected run did not complete"
    if historical_completed:
        same = (
            comparison.identical_prefix == comparison.snapshots_a == comparison.snapshots_b
            and comparison.final_outputs_identical is True
            and corrected_reported == historical_reported
        )
        return same, "identical to the historical run" if same else (
            f"differs from the completed historical run (first difference at iteration {comparison.first_difference}, "
            f"final outputs identical: {comparison.final_outputs_identical})"
        )
    if historical_stall is None:
        return False, "historical run neither completed nor stalled"
    stops = corrected_reported == historical_stall and comparison.snapshots_b == historical_stall + 1
    if stops and comparison.b_is_prefix_of_a:
        return (
            True,
            f"stops at the plateau (loop iteration {historical_stall}); identical to the historical run until then",
        )
    return False, (
        f"expected to stop at loop iteration {historical_stall} with an identical prefix; "
        f"reported {corrected_reported}, {comparison.snapshots_b} snapshots, "
        f"identical prefix {comparison.identical_prefix}"
    )
