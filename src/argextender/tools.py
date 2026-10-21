"""External tools: lookup, version capture and checksums."""

from __future__ import annotations

import hashlib
import shutil
import subprocess
from pathlib import Path

from argextender.errors import ToolNotFoundError

# Command that prints each tool's version, as used in run manifests.
VERSION_COMMANDS: dict[str, list[str]] = {
    "kma": ["kma", "-v"],
    "spades.py": ["spades.py", "--version"],
    "perl": ["perl", "-e", "print $^V"],
}


def require_tool(name: str) -> str:
    """Return the absolute path of `name` on PATH, or raise a clear error."""
    path = shutil.which(name)
    if path is None:
        raise ToolNotFoundError(
            f"Required tool '{name}' was not found on PATH. "
            "Activate the argextender-dev environment (see envs/README.md)."
        )
    return path


def tool_version(name: str) -> str:
    """Return the first line a tool prints for its version."""
    cmd = VERSION_COMMANDS[name]
    require_tool(cmd[0])
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    text = (proc.stdout or proc.stderr).strip()
    return text.splitlines()[0] if text else ""


def sha256_file(path: Path, chunk: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(chunk):
            digest.update(block)
    return digest.hexdigest()
