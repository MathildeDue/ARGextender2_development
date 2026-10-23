from __future__ import annotations

import json
import shutil
import socket
import subprocess
from pathlib import Path

import pytest

from argextender.errors import ConfigError, InputError, ToolNotFoundError
from argextender.legacy.harness import (
    BASELINE_VERSIONS,
    MANIFEST_SCHEMA,
    REPO_ROOT,
    LegacyRun,
    build_command,
    cpu_model,
    git_info,
    host_info,
    parse_gnu_time,
    resolve_toolset,
    run_legacy,
    slurm_info,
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


def test_version_check_runs_tools_with_their_environment_first_on_path(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """conda's spades.py starts with `#!/usr/bin/env python`; the HPC has no system `python`."""
    env = fake_env(tmp_path / "env")
    interpreter = env / "bin" / "env-only-python"
    interpreter.write_text("#!/bin/sh\necho 'SPAdes genome assembler v3.15.5'\n")
    interpreter.chmod(0o755)
    (env / "bin" / "spades.py").write_text("#!/usr/bin/env env-only-python\n")
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    assert resolve_toolset(env, BASELINE_VERSIONS)["spades.py"]["version"] == "3.15.5"


def test_cpu_model_from_cpuinfo(tmp_path: Path) -> None:
    cpuinfo = tmp_path / "cpuinfo"
    cpuinfo.write_text("processor\t: 0\nvendor_id\t: AuthenticAMD\nmodel name\t: AMD EPYC 9965 192-Core Processor\n")
    assert cpu_model(cpuinfo) == "AMD EPYC 9965 192-Core Processor"
    info = host_info(cpuinfo)
    assert info["hostname"] == socket.gethostname()
    assert info["cpu_model"] == "AMD EPYC 9965 192-Core Processor"
    assert info["cpus_available"] >= 1


def test_cpu_model_without_cpuinfo(tmp_path: Path) -> None:
    model = cpu_model(tmp_path / "missing")
    assert model is None or isinstance(model, str)


def test_slurm_info() -> None:
    assert slurm_info({}) is None
    info = slurm_info({"SLURM_JOB_ID": "179661", "SLURM_JOB_PARTITION": "interactive", "SLURM_CPUS_ON_NODE": "2"})
    assert info is not None
    assert info["job_id"] == "179661"
    assert info["partition"] == "interactive"
    assert info["cpus_on_node"] == "2"
    assert info["array_task_id"] is None


requires_git = pytest.mark.skipif(shutil.which("git") is None, reason="git not available")


def git(repo: Path, *args: str) -> str:
    proc = subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True, check=True)
    return proc.stdout.strip()


@requires_git
def test_git_info_records_commit_and_dirty_state(tmp_path: Path) -> None:
    repo = tmp_path / "repo"
    repo.mkdir()
    git(repo, "init", "-q")
    (repo / "a.txt").write_text("1\n")
    git(repo, "add", "a.txt")
    git(repo, "-c", "user.name=t", "-c", "user.email=t@example.org", "commit", "-q", "-m", "init")
    info = git_info(repo)
    assert info is not None
    assert info["commit"] == git(repo, "rev-parse", "HEAD")
    assert info["dirty"] is False
    (repo / "untracked.txt").write_text("x\n")
    assert git_info(repo) == info  # untracked files (e.g. run outputs) do not count
    (repo / "a.txt").write_text("2\n")
    changed = git_info(repo)
    assert changed is not None and changed["dirty"] is True


@requires_git
def test_git_info_outside_a_repository(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    # The temporary directory may lie inside this checkout (e.g. --basetemp=runs/...): stop git's upward search.
    monkeypatch.setenv("GIT_CEILING_DIRECTORIES", str(tmp_path.parent))
    assert git_info(tmp_path) is None


def test_manifest_records_host_slurm_and_source(
    tmp_path: Path, fixture1: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """The fake perl exits 0 without outputs; the manifest is still written and complete."""
    env = fake_env(tmp_path / "env")
    monkeypatch.setenv("SLURM_JOB_ID", "4242")
    monkeypatch.setenv("SLURM_JOB_PARTITION", "standard")
    run = LegacyRun("human_microbiome", 1, 1, fixture1["db"], [fixture1["read_1"]], tmp_path / "out", env)
    manifest = run_legacy(run)
    assert json.loads((tmp_path / "out.run_manifest.json").read_text()) == manifest
    assert manifest["schema"] == MANIFEST_SCHEMA == 3
    assert manifest["host"]["hostname"] == socket.gethostname()
    assert "cpu_model" in manifest["host"]
    assert manifest["slurm"]["job_id"] == "4242"
    assert manifest["slurm"]["partition"] == "standard"
    expected = git_info(REPO_ROOT)
    assert manifest["source"] == expected
    if expected is not None:
        assert len(manifest["source"]["commit"]) == 40
