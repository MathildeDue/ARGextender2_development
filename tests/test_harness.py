from __future__ import annotations

from pathlib import Path

import pytest

from argextender.errors import InputError, ToolNotFoundError
from argextender.legacy.harness import LegacyRun, build_command, parse_gnu_time, run_legacy
from argextender.tools import require_tool

P = Path


def test_command_matches_legacy_argument_order() -> None:
    cmd = build_command(P("/w/targetAsm.pl"), 25, 4, P("/w/out"), P("/db.fa"), [P("/r1"), P("/r2"), P("/s")])
    assert cmd == ["perl", "/w/targetAsm.pl", "25", "4", "/w/out", "/db.fa", "/r1", "/r2", "/s"]


def test_single_end_command() -> None:
    cmd = build_command(P("s.pl"), -1, 1, P("o"), P("db"), [P("r")])
    assert cmd[2:] == ["-1", "1", "o", "db", "r"]


@pytest.mark.parametrize("n_reads", [0, 4])
def test_wrong_number_of_read_files(n_reads: int) -> None:
    with pytest.raises(InputError):
        build_command(P("s.pl"), 1, 1, P("o"), P("db"), [P(f"r{i}") for i in range(n_reads)])


def test_missing_tool_gives_clear_error(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("PATH", "")
    with pytest.raises(ToolNotFoundError, match="'kma' was not found"):
        require_tool("kma")


def test_run_fails_early_without_tools(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, fixture1: dict[str, Path]
) -> None:
    monkeypatch.setenv("PATH", "")
    run = LegacyRun("human_microbiome", 1, 1, fixture1["db"], [fixture1["read_1"]], tmp_path / "out")
    with pytest.raises(ToolNotFoundError):
        run_legacy(run)
    assert not (tmp_path / "out.legacy_work").exists()


def test_parse_gnu_time(tmp_path: Path) -> None:
    text = "\tUser time (seconds): 1.50\n\tSystem time (seconds): 0.25\n\tMaximum resident set size (kbytes): 51234\n"
    (tmp_path / "t.txt").write_text(text)
    assert parse_gnu_time(tmp_path / "t.txt") == {"peak_rss_kb": 51234.0, "cpu_seconds": 1.75}
