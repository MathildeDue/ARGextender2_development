"""Reproduce the FASTQ files targetAsm.pl passes to SPAdes, using the script's own extractFastqById.

The instrumented Perl runs keep each round's recruited read list
(`recruit.tmp.target.reads`) but not the extracted FASTQ files. This module
copies the `extractFastqById` subroutine verbatim from a Perl script (the
vendored or corrected one; the sub is identical in both) into a small driver
program and runs it on the original reads with that list, giving exactly the
files the Perl run assembled (`tmp.target.reads_1.fq`, `_2.fq`, `.fq`). It is a
diagnostic only: nothing in the workflow uses it.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

from argextender.errors import ToolError


def extract_sub(script: Path, name: str = "extractFastqById") -> str:
    """The text of `sub NAME { ... }` from a Perl script (from its first line to the closing brace in column 0)."""
    lines = script.read_text().splitlines()
    start = next((i for i, line in enumerate(lines) if line.startswith(f"sub {name} {{")), None)
    if start is None:
        raise ToolError(f"sub {name} not found in {script}")
    end = next(i for i in range(start + 1, len(lines)) if lines[i] == "}")
    return "\n".join(lines[start : end + 1]) + "\n"


def perl_extract(script: Path, ids: Path, pairs: list[tuple[Path, Path]], perl: str = "perl") -> None:
    """Run the script's extractFastqById(ids, in, out) for every (in, out) pair."""
    program = (
        "use strict;\nuse warnings;\n"
        + extract_sub(script)
        + (
            "my ($ids, @files) = @ARGV;\n"
            "while (@files) { my $in = shift @files; my $out = shift @files; &extractFastqById($ids, $in, $out); }\n"
        )
    )
    args = [str(p) for pair in pairs for p in pair]
    proc = subprocess.run([perl, "-e", program, str(ids), *args], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise ToolError(f"Perl extractFastqById failed: {proc.stderr.strip()}")
