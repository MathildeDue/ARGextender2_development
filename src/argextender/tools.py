"""External tools: lookup, version capture and checksums."""

from __future__ import annotations

import hashlib
import os
import re
import shutil
import subprocess
from pathlib import Path

from argextender.errors import ToolNotFoundError

# Arguments that make each tool print its version.
VERSION_ARGS: dict[str, list[str]] = {
    "kma": ["-v"],
    "spades.py": ["--version"],
    "perl": ["-e", "print $^V"],
    "Bandage": ["--version"],
    "blastn": ["-version"],
    "makeblastdb": ["-version"],
}
VERSION_RE = re.compile(r"(\d+\.\d+(?:\.\d+)?[a-z]?)")


def require_tool(name: str, bin_dir: Path | None = None) -> str:
    """Return the absolute path of `name`, from `bin_dir` if given, else from PATH.

    With `bin_dir`, PATH is never searched, so a run cannot silently pick up a
    tool from another environment.
    """
    if bin_dir is not None:
        candidate = bin_dir / name
        if candidate.is_file() and candidate.stat().st_mode & 0o111:
            return str(candidate)
        raise ToolNotFoundError(f"Required tool '{name}' was not found in {bin_dir}.")
    path = shutil.which(name)
    if path is None:
        raise ToolNotFoundError(
            f"Required tool '{name}' was not found on PATH. "
            "Activate the argextender-dev environment (see envs/README.md)."
        )
    return path


def tool_version(name: str, path: str | None = None, bin_dir: Path | None = None) -> str:
    """Return the first line a tool prints for its version.

    With `bin_dir`, that directory is put first on PATH for the call, as for a
    real run: conda's spades.py starts with `#!/usr/bin/env python` and needs
    its environment's python.
    """
    exe = path or require_tool(name, bin_dir)
    env = None
    if bin_dir is not None:
        env = {**os.environ, "PATH": f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}"}
    if name == "Bandage":  # a Qt application: headless
        env = {**(env or os.environ), "QT_QPA_PLATFORM": "offscreen"}
    proc = subprocess.run([exe, *VERSION_ARGS[name]], capture_output=True, text=True, check=False, env=env)
    text = (proc.stdout or proc.stderr).strip()
    return text.splitlines()[0] if text else ""


def parse_version(text: str) -> str | None:
    """The version number in a tool's version line, e.g. 'KMA-1.4.9' -> '1.4.9'."""
    match = VERSION_RE.search(text)
    return match.group(1) if match else None


def sha256_file(path: Path, chunk: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(chunk):
            digest.update(block)
    return digest.hexdigest()
