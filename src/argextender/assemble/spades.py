"""The legacy assembler: SPAdes 3.15.5 as targetAsm.pl calls it (plan §3, D38)."""

from __future__ import annotations

import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Protocol

from argextender.errors import ToolError

LEGACY_SPADES_FLAGS = ("--only-assembler", "-k", "21,33,55,87")
KEPT_FILES = ("scaffolds.fasta", "contigs.fasta", "assembly_graph_with_scaffolds.gfa", "strain_graph.gfa", "spades.log")


@dataclass(frozen=True)
class Assembly:
    directory: Path
    mode: str | None  # "--meta" (paired), "--sc" (singletons only) or None (no input: not run)

    @property
    def scaffolds(self) -> Path:
        return self.directory / "scaffolds.fasta"

    @property
    def contigs(self) -> Path:
        return self.directory / "contigs.fasta"

    @property
    def graph(self) -> Path:
        return self.directory / "assembly_graph_with_scaffolds.gfa"

    @property
    def has_scaffolds(self) -> bool:
        return self.scaffolds.is_file() and self.scaffolds.stat().st_size > 0


class Assembler(Protocol):
    def assemble(self, r1: Path, r2: Path, singletons: Path, out: Path, trusted: Path | None = None) -> Assembly: ...


def nonempty(path: Path) -> bool:
    """targetAsm.pl's checkTarget: the file exists and has a first line."""
    return path.is_file() and path.stat().st_size > 0


@dataclass
class LegacySpades:
    """`spades.py --only-assembler -k 21,33,55,87 -o OUT -t T` plus the legacy input choice:

    paired reads -> `--meta -1 R1 -2 R2 [-s S]`; only singletons -> `--sc -s S`;
    no reads -> not run. `keep` lists the files kept after the run (the rest of
    the SPAdes directory is removed to save space). Schedule T adds
    `--trusted-contigs FILE` (the previous round's selected contigs).
    """

    exe: str
    threads: int = 1
    log: Path | None = None
    flags: tuple[str, ...] = LEGACY_SPADES_FLAGS
    keep: tuple[str, ...] = KEPT_FILES
    calls: list[list[str]] = field(default_factory=list)
    env: dict[str, str] | None = None  # subprocess environment (the tool prefix first on PATH)

    def command(
        self, r1: Path, r2: Path, singletons: Path, out: Path, trusted: Path | None = None
    ) -> tuple[list[str] | None, str | None]:
        cmd = [self.exe, *self.flags, "-o", str(out), "-t", str(self.threads)]
        if trusted is not None:
            cmd += ["--trusted-contigs", str(trusted)]
        has_s, has_pair = nonempty(singletons), nonempty(r1)
        if has_pair and has_s:
            return [*cmd, "--meta", "-1", str(r1), "-2", str(r2), "-s", str(singletons)], "--meta"
        if has_pair:
            return [*cmd, "--meta", "-1", str(r1), "-2", str(r2)], "--meta"
        if has_s:
            return [*cmd, "--sc", "-s", str(singletons)], "--sc"
        return None, None

    def assemble(self, r1: Path, r2: Path, singletons: Path, out: Path, trusted: Path | None = None) -> Assembly:
        if out.exists():
            shutil.rmtree(out)
        cmd, mode = self.command(r1, r2, singletons, out, trusted)
        if cmd is None:
            return Assembly(out, None)
        self.calls.append(cmd)
        with self.log.open("a") if self.log else open("/dev/null", "w") as log:
            log.write("Running cmd:\t" + " ".join(cmd) + "\n")
            log.flush()
            proc = subprocess.run(cmd, cwd=out.parent, stdout=log, stderr=subprocess.STDOUT, check=False, env=self.env)
        if proc.returncode != 0:
            raise ToolError(f"SPAdes failed (exit {proc.returncode}): {' '.join(cmd)}")
        for child in list(out.iterdir()) if out.is_dir() else []:
            if child.name not in self.keep:
                shutil.rmtree(child) if child.is_dir() else child.unlink()
        return Assembly(out, mode)
