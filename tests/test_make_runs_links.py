"""slurm/make_runs_links.py: plan validation, no overwrites, idempotent create, verified undo."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "slurm"))

from make_runs_links import Link, check, create, read_log, read_mapping, undo  # noqa: E402

MAPPING = """old_path\tnew_path\tcategory\tjob_id\tnote
runs/cami/bench_a/A/sample_0\tresults/assemblies/A_align/sample_0\tassembly\t1\t
runs/cami/bench_b/A/sample_12\tresults/assemblies/A_align/sample_12\tassembly\t2\t
runs/cami/simple_a\tresults/evaluation/simple\tevaluation\t\t
runs/cami/truth\tdata/cami_truth\tdata\t\t
runs/slurm\tlogs/slurm\tlogs\t\t
results/A\t(remove: symlinks only)\told_results\t\t
"""


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    for d in (
        "results/assemblies/A_align/sample_0",
        "results/assemblies/A_align/sample_12",
        "results/evaluation/simple",
        "data/cami_truth",
        "logs/slurm",
        "runs/cami",
        "legacy",
    ):
        (tmp_path / d).mkdir(parents=True)
    (tmp_path / "results/assemblies/A_align/sample_0/sample_0.fasta").write_text(">c\nACGT\n")
    (tmp_path / "legacy/checksums.sha256").write_text("")
    os.symlink("../../data/cami_truth", tmp_path / "runs/cami/truth")
    (tmp_path / "restructure_mapping.tsv").write_text(MAPPING)
    return tmp_path


def links_of(repo: Path) -> list[Link]:
    links, errors = read_mapping(repo / "restructure_mapping.tsv")
    assert not errors
    return links


def test_mapping_rows_under_runs_only(repo: Path) -> None:
    paths = {link.path for link in links_of(repo)}
    assert paths == {
        "runs/cami/bench_a/A/sample_0",
        "runs/cami/bench_b/A/sample_12",
        "runs/cami/simple_a",
        "runs/cami/truth",
        "runs/slurm",
    }


def test_nested_old_paths_are_rejected(tmp_path: Path) -> None:
    m = tmp_path / "m.tsv"
    m.write_text("old_path\tnew_path\nruns/a\tx\nruns/a-b\ty\nruns/a/c\tz\n")
    _, errors = read_mapping(m)
    assert errors == ["old path runs/a/c lies inside old path runs/a"]


def test_dry_run_changes_nothing(repo: Path) -> None:
    log = repo / "logs/runs_links.tsv"
    assert create(repo, links_of(repo), log, dry_run=True, plan_out=None) == 0
    assert not log.exists()
    assert not os.path.lexists(repo / "runs/slurm")


def test_create_relative_links_resolve_and_rerun_is_a_no_op(repo: Path) -> None:
    links, log = links_of(repo), repo / "logs/runs_links.tsv"
    assert create(repo, links, log, dry_run=False, plan_out=None) == 0
    p = repo / "runs/cami/bench_a/A/sample_0"
    assert os.readlink(p) == "../../../../results/assemblies/A_align/sample_0"
    assert (p / "sample_0.fasta").read_text() == ">c\nACGT\n"
    assert not os.path.islink(repo / "runs/cami/bench_a/A")  # real folder between runs/ and the link
    assert os.readlink(repo / "runs/cami/truth") == "../../data/cami_truth"  # unchanged
    n = len(read_log(log))
    assert create(repo, links, log, dry_run=False, plan_out=None) == 0
    assert len(read_log(log)) == n
    assert check(repo, links) == 0


def test_collision_stops_before_any_change(repo: Path) -> None:
    (repo / "runs/slurm").mkdir()  # a real folder where a link should go
    log = repo / "logs/runs_links.tsv"
    assert create(repo, links_of(repo), log, dry_run=False, plan_out=None) == 1
    assert not log.exists()
    assert not os.path.lexists(repo / "runs/cami/simple_a")


def test_wrong_symlink_and_missing_target_are_problems(repo: Path) -> None:
    os.symlink("../../elsewhere", repo / "runs/cami/simple_a")
    (repo / "results/assemblies/A_align/sample_12").rmdir()
    log = repo / "logs/runs_links.tsv"
    assert create(repo, links_of(repo), log, dry_run=False, plan_out=None) == 1
    assert os.readlink(repo / "runs/cami/simple_a") == "../../elsewhere"


def test_symlinked_ancestor_is_a_problem(repo: Path) -> None:
    (repo / "other").mkdir()
    os.symlink("../other", repo / "runs/cami/bench_a")
    assert create(repo, links_of(repo), repo / "logs/runs_links.tsv", dry_run=False, plan_out=None) == 1
    assert not any((repo / "other").iterdir())


def test_undo_removes_only_verified_own_links(repo: Path) -> None:
    links, log = links_of(repo), repo / "logs/runs_links.tsv"
    assert create(repo, links, log, dry_run=False, plan_out=None) == 0
    os.unlink(repo / "runs/cami/simple_a")  # replaced by someone else: must survive undo
    os.symlink("../../results/assemblies", repo / "runs/cami/simple_a")
    (repo / "runs/cami/bench_b/new_arm").mkdir()  # new content in a created folder: folder must stay
    assert undo(repo, links, log, dry_run=True) == 1
    assert os.path.islink(repo / "runs/slurm")
    assert undo(repo, links, log, dry_run=False) == 1
    assert not os.path.lexists(repo / "runs/slurm")
    assert not os.path.lexists(repo / "runs/cami/bench_a")
    assert os.readlink(repo / "runs/cami/simple_a") == "../../results/assemblies"
    assert (repo / "runs/cami/bench_b/new_arm").is_dir()
    assert os.readlink(repo / "runs/cami/truth") == "../../data/cami_truth"
    assert (repo / "results/assemblies/A_align/sample_0/sample_0.fasta").exists()
