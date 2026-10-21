from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

from argextender.errors import IntegrityError
from argextender.legacy.harness import PATCH, SCRIPTS, read_checksums, verify_script
from argextender.tools import sha256_file


@pytest.mark.parametrize("script", sorted(SCRIPTS))
def test_vendored_scripts_are_unmodified(legacy_dir: Path, script: str) -> None:
    path = verify_script(legacy_dir, script)
    assert sha256_file(path) == read_checksums(legacy_dir)[SCRIPTS[script].as_posix()]


def test_recorded_checksums_match_source_md(legacy_dir: Path) -> None:
    source = (legacy_dir / "SOURCE.md").read_text()
    for digest in read_checksums(legacy_dir).values():
        assert digest in source


def test_modified_script_is_rejected(tmp_path: Path, legacy_dir: Path) -> None:
    copy = tmp_path / "legacy"
    shutil.copytree(legacy_dir, copy)
    target = copy / SCRIPTS["human_microbiome"]
    target.chmod(0o644)
    target.write_text(target.read_text() + "\n# edited\n")
    with pytest.raises(IntegrityError):
        verify_script(copy, "human_microbiome")


@pytest.mark.skipif(shutil.which("patch") is None or shutil.which("perl") is None, reason="needs patch and perl")
def test_instrumentation_patch_applies_and_compiles(tmp_path: Path, legacy_dir: Path) -> None:
    shutil.copyfile(legacy_dir / SCRIPTS["human_microbiome"], tmp_path / "targetAsm.pl")
    subprocess.run(
        ["patch", "-p1", "-d", str(tmp_path), "-i", str(legacy_dir / PATCH)], check=True, capture_output=True
    )
    patched = (tmp_path / "targetAsm.pl").read_text()
    assert "sub snapshot" in patched
    subprocess.run(["perl", "-c", str(tmp_path / "targetAsm.pl")], check=True, capture_output=True)


def test_patch_only_adds_lines(legacy_dir: Path) -> None:
    """Every changed line in the patch is an addition: no original line is removed or edited."""
    body = [line for line in (legacy_dir / PATCH).read_text().splitlines() if not line.startswith(("---", "+++"))]
    assert not [line for line in body if line.startswith("-")]
    assert [line for line in body if line.startswith("+")]
