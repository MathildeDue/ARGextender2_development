from __future__ import annotations

from pathlib import Path

import pytest

from argextender.errors import ConfigError, InputError, ToolNotFoundError
from argextender.legacy.harness import (
    BASELINE_VERSIONS,
    LegacyRun,
    build_command,
    parse_gnu_time,
    resolve_toolset,
    run_legacy,
)
from argextender.tools import parse_version, require_tool

P = Path


def fake_env(root: Path, kma: str = "1.4.9", spades: str = "3.15.5", missing: str | None = None) -> Path:
    """A fake conda prefix whose bin/ holds scripts that print tool versions."""
    lines = {
        "kma": f"echo KMA-{kma}",
        "spades.py": f"echo 'SPAdes genome assembler v{spades}'",
        "perl": "printf v5.32.1",
    }
    bin_dir = root / "bin"
    bin_dir.mkdir(parents=True)
    for name, body in lines.items():
        if name == missing:
            continue
        exe = bin_dir / name
        exe.write_text(f"#!/bin/sh\n{body}\n")
        exe.chmod(0o755)
    return root


def test_command_matches_legacy_argument_order() -> None:
    cmd = build_command("/env/bin/perl", P("/w/t.pl"), 25, 4, P("/w/out"), P("/db.fa"), [P("/r1"), P("/r2"), P("/s")])
    assert cmd == ["/env/bin/perl", "/w/t.pl", "25", "4", "/w/out", "/db.fa", "/r1", "/r2", "/s"]


def test_single_end_command() -> None:
    cmd = build_command("perl", P("s.pl"), -1, 1, P("o"), P("db"), [P("r")])
    assert cmd[2:] == ["-1", "1", "o", "db", "r"]


@pytest.mark.parametrize("n_reads", [0, 4])
def test_wrong_number_of_read_files(n_reads: int) -> None:
    with pytest.raises(InputError):
        build_command("perl", P("s.pl"), 1, 1, P("o"), P("db"), [P(f"r{i}") for i in range(n_reads)])


@pytest.mark.parametrize(
    ("line", "version"),
    [
        ("KMA-1.4.9", "1.4.9"),
        ("KMA-1.6.18", "1.6.18"),
        ("SPAdes genome assembler v3.15.5", "3.15.5"),
        ("v5.32.1", "5.32.1"),
    ],
)
def test_parse_version(line: str, version: str) -> None:
    assert parse_version(line) == version


def test_toolset_from_named_environment(tmp_path: Path) -> None:
    env = fake_env(tmp_path / "env")
    tools = resolve_toolset(env, BASELINE_VERSIONS)
    assert tools["kma"]["version"] == "1.4.9"
    assert tools["spades.py"]["version"] == "3.15.5"
    assert all(Path(t["path"]).parent == env / "bin" for t in tools.values())
    assert all(len(t["sha256"]) == 64 for t in tools.values())


def test_toolset_rejects_unexpected_kma(tmp_path: Path) -> None:
    env = fake_env(tmp_path / "env", kma="1.6.18")
    with pytest.raises(ConfigError, match=r"kma 1\.6\.18 \(expected 1\.4\.9\)"):
        resolve_toolset(env, BASELINE_VERSIONS)
    assert resolve_toolset(env, {"kma": "1.6.18", "spades.py": "3.15.5"})["kma"]["version"] == "1.6.18"


def test_toolset_never_falls_back_to_path(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    elsewhere = fake_env(tmp_path / "elsewhere")
    monkeypatch.setenv("PATH", str(elsewhere / "bin"))
    env = fake_env(tmp_path / "env", missing="spades.py")
    with pytest.raises(ToolNotFoundError, match="spades.py"):
        resolve_toolset(env, BASELINE_VERSIONS)


def test_missing_tool_on_path_gives_clear_error(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("PATH", "")
    with pytest.raises(ToolNotFoundError, match="'kma' was not found"):
        require_tool("kma")


def test_run_fails_before_creating_work_dir(tmp_path: Path, fixture1: dict[str, Path]) -> None:
    env = fake_env(tmp_path / "env", kma="1.6.18")
    run = LegacyRun("human_microbiome", 1, 1, fixture1["db"], [fixture1["read_1"]], tmp_path / "out", env)
    with pytest.raises(ConfigError):
        run_legacy(run)
    assert not (tmp_path / "out.legacy_work").exists()


def test_parse_gnu_time(tmp_path: Path) -> None:
    text = "\tUser time (seconds): 1.50\n\tSystem time (seconds): 0.25\n\tMaximum resident set size (kbytes): 51234\n"
    (tmp_path / "t.txt").write_text(text)
    assert parse_gnu_time(tmp_path / "t.txt") == {"peak_rss_kb": 51234.0, "cpu_seconds": 1.75}
