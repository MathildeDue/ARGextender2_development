"""Graph anchors by Bandage (`bandage-reduce`): the segments a seed has a BLAST hit on.

`Bandage reduce GRAPH OUT --scope aroundblast --query SEEDS --distance 0 [filters]` BLASTs the seeds
against the graph's segments (blastn with Bandage's defaults, i.e. megablast) and saves the segments
with a hit as GFA; those segments are the anchors. The default filters (DEFAULT_FILTERS; D55: identity
>= 90%, alignment >= 100 bp, chosen on the CAMI strain graphs by slurm/bandage_tune.py, job 182651) use
two of Bandage's hit filters:

  identity          --ifilter   minimum identity (%)
  alignment_length  --alfilter  minimum alignment length (bp)
  query_coverage    --qcfilter  minimum coverage of the seed by one hit (%)
  evalue            --evfilter  maximum e-value
  bitscore          --bsfilter  minimum bit score

Bandage reports no per-hit details here (which seed, identity), so the anchors carry the segment only.

Bandage 0.9.0 does not save an empty graph when no hit remains: it prints NO_HITS and crashes
(segmentation fault). That case, recognised by the message, gives no anchors; any other failure is an
error. Bandage runs in its own scratch directory (it leaves `bandage_temp-<pid>` behind when it crashes),
headless (`QT_QPA_PLATFORM=offscreen`), with no core dump; the directory is removed afterwards.
"""

from __future__ import annotations

import os
import resource
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

from argextender.errors import ToolError

TOOLS = ("Bandage", "blastn", "makeblastdb")
VERSIONS = {"Bandage": "0.9.0", "blastn": "2.17.0", "makeblastdb": "2.17.0"}  # argextender-bandage (pinned)
FILTER_FLAGS = {
    "identity": "--ifilter",
    "alignment_length": "--alfilter",
    "query_coverage": "--qcfilter",
    "evalue": "--evfilter",
    "bitscore": "--bsfilter",
}
DEFAULT_FILTERS = {"identity": 90.0, "alignment_length": 100.0}
NO_HITS = "To draw the graph around BLAST hits, you must first conduct a BLAST search."


def filter_args(filters: dict[str, float]) -> list[str]:
    out: list[str] = []
    for key in FILTER_FLAGS:  # fixed order, so the command does not depend on the dict's order
        if key in filters:
            v = filters[key]
            value = f"{v:.3e}" if key == "evalue" else str(int(v)) if key == "alignment_length" else f"{v:g}"
            out += [FILTER_FLAGS[key], value]
    return out


def _no_core() -> None:
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))


@dataclass
class BandageReduce:
    """Runs `Bandage reduce` from one explicit executable; blastn/makeblastdb come from `bin_dir` (first on PATH)."""

    exe: str
    bin_dir: Path | None = None
    filters: dict[str, float] = field(default_factory=dict)
    log: Path | None = None
    calls: list[list[str]] = field(default_factory=list)

    def command(self, graph: Path, seeds: Path, out: Path) -> list[str]:
        args = ["reduce", str(graph), str(out), "--scope", "aroundblast", "--query", str(seeds), "--distance", "0"]
        return [self.exe, *args, *filter_args(self.filters)]

    def anchors(self, graph: Path, seeds: Path, work: Path) -> tuple[list[str], bool]:
        """The segments with a (filtered) BLAST hit, in graph order; and whether Bandage found no hit at all."""
        scratch = work / "bandage_run"
        shutil.rmtree(scratch, ignore_errors=True)
        (scratch / "runtime").mkdir(parents=True, mode=0o700)
        (scratch / "tmp").mkdir()
        out = work / "bandage_hits.gfa"
        out.unlink(missing_ok=True)
        cmd = self.command(graph, seeds, out)
        self.calls.append(cmd)
        path = os.environ.get("PATH", "")
        env = {
            **os.environ,
            "PATH": f"{self.bin_dir}{os.pathsep}{path}" if self.bin_dir else path,
            "QT_QPA_PLATFORM": "offscreen",
            "XDG_RUNTIME_DIR": str(scratch / "runtime"),
            "TMPDIR": str(scratch / "tmp"),
        }
        proc = subprocess.run(
            cmd, cwd=scratch, capture_output=True, text=True, check=False, env=env, preexec_fn=_no_core
        )
        if self.log:
            with self.log.open("a") as log:
                log.write("Running cmd:\t" + " ".join(cmd) + "\n" + proc.stdout + proc.stderr)
        shutil.rmtree(scratch, ignore_errors=True)
        if proc.returncode != 0:
            if NO_HITS in proc.stdout + proc.stderr and not out.exists():
                return [], True
            raise ToolError(f"Bandage failed (exit {proc.returncode}): {' '.join(cmd)}")
        if not out.is_file():
            raise ToolError(f"Bandage wrote no graph: {' '.join(cmd)}")
        names = [line.split("\t")[1] for line in out.read_text().splitlines() if line.startswith("S\t")]
        return names, False
