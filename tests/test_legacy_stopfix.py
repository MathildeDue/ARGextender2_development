"""The stopping-corrected Perl comparator (legacy/corrected/targetAsm_stopfix.pl) against the vendored script.

The real Perl scripts run with stand-in `kma` and `spades.py` executables: the
fake KMA reports a scripted sequence of summed readCountAln values (one per
recruitment call), so recruitment can be made to stall or to keep increasing.
No real KMA or SPAdes is needed. To bound the vendored script's infinite loop,
the fake KMA fails after MAX_RECRUITMENTS recruitment calls.
"""

from __future__ import annotations

import gzip
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

from argextender.errors import ToolError
from argextender.legacy.harness import (
    COMPARATOR_CHECKSUMS,
    COMPARATORS,
    OUTPUT_SUFFIXES,
    PATCH,
    SCRIPTS,
    LegacyRun,
    read_checksums,
    run_legacy,
    verify_script,
)
from argextender.tools import sha256_file

FIX = Path("patches/stop_rule_fix.patch")
MAX_RECRUITMENTS = 40
PERL = shutil.which("perl")
needs_perl = pytest.mark.skipif(PERL is None or shutil.which("patch") is None, reason="needs perl and patch")

FAKE_KMA = r"""
import gzip, os, sys
args = sys.argv[1:]
if args == ["-v"]:
    print("KMA-1.4.9"); sys.exit(0)
if args[:1] == ["index"]:
    sys.exit(0)
out = args[args.index("-o") + 1]
inputs = args[args.index("-i") + 1 : args.index("-o")]
state = os.environ["FAKE_STATE"]
if "-mem_mode" in args:  # recruitment: reads -> targets, writes .frag.gz and the -ef .mapstat
    n = int(open(state).read()) if os.path.exists(state) else 0
    if n >= int(os.environ["FAKE_MAX"]):
        print("fake kma: recruitment call limit reached", file=sys.stderr); sys.exit(3)
    open(state, "w").write(str(n + 1))
    counts = [int(x) for x in os.environ["FAKE_COUNTS"].split(",")]
    value = counts[min(n, len(counts) - 1)]
    with open(inputs[0]) as fq:
        read = fq.readline()[1:].split()[0]
    with gzip.open(out + ".frag.gz", "wt") as f:
        f.write(f"ACGT\t1\t100\t0\t100\tpan_27\t{read}\n")
    with open(out + ".mapstat", "w") as f:
        f.write("## method\tKMA\n# refSequence\n")
        f.write("\t".join(["pan_27"] + ["0"] * 12 + [str(value), "0"]) + "\n")
else:  # contig selection: scaffolds -> database, writes .frag.gz and .frag_raw.gz (with -a)
    with open(inputs[0]) as fa:
        name = fa.readline()[1:].split()[0]
        seq = fa.readline().strip()
    for suffix in (".frag.gz", ".frag_raw.gz"):
        with gzip.open(out + suffix, "wt") as f:
            f.write(f"{seq}\t1\t100\t0\t{len(seq)}\tpan_27\t{name}\n")
"""

FAKE_SPADES = r"""
import os, sys
args = sys.argv[1:]
if args == ["--version"]:
    print("SPAdes genome assembler v3.15.5"); sys.exit(0)
out = args[args.index("-o") + 1]
os.makedirs(out, exist_ok=True)
with open(os.path.join(out, "scaffolds.fasta"), "w") as f:
    f.write(">NODE_1_length_600_cov_10.000000\n" + "ACGTTGCA" * 75 + "\n")
with open(os.path.join(out, "assembly_graph_with_scaffolds.gfa"), "w") as f:
    f.write("S\t1\t" + "ACGTTGCA" * 75 + "\n")
"""


def fake_env(root: Path) -> Path:
    """A conda-like prefix: the real perl, plus stand-in kma and spades.py."""
    assert PERL is not None
    bin_dir = root / "bin"
    bin_dir.mkdir(parents=True)
    (bin_dir / "perl").symlink_to(PERL)
    for name, body in (("kma", FAKE_KMA), ("spades.py", FAKE_SPADES)):
        exe = bin_dir / name
        exe.write_text(f"#!{sys.executable}\n{body}")
        exe.chmod(0o755)
    return root


def run(
    tmp: Path,
    fixture1: dict[str, Path],
    monkeypatch: pytest.MonkeyPatch,
    script: str,
    counts: list[int],
    iterations: int = 25,
    instrumented: bool = False,
) -> tuple[dict[str, Any] | None, Path, int]:
    """Run one script; return (manifest or None if it failed, out prefix, number of recruitment calls)."""
    env = fake_env(tmp / "env")
    state = tmp / "fake_state"
    monkeypatch.setenv("FAKE_STATE", str(state))
    monkeypatch.setenv("FAKE_COUNTS", ",".join(map(str, counts)))
    monkeypatch.setenv("FAKE_MAX", str(MAX_RECRUITMENTS))
    prefix = tmp / "out" / "fx"
    reads = [fixture1["read_1"], fixture1["read_2"], fixture1["singletons"]]
    legacy = LegacyRun(script, iterations, 1, fixture1["db"], reads, prefix, env, instrumented)
    try:
        manifest: dict[str, Any] | None = run_legacy(legacy)
    except ToolError:
        manifest = None
    return manifest, prefix, int(state.read_text())


def content(path: Path) -> bytes:
    data = path.read_bytes()
    return gzip.decompress(data) if path.suffix == ".gz" else data


def command_log(prefix: Path) -> list[str]:
    """The script's command sequence with run-specific paths removed."""
    log = (prefix.parent / f"{prefix.name}.legacy_work" / "targetAsm.log").read_text()
    work = str(prefix.parent / f"{prefix.name}.legacy_work")
    return [line.replace(work, "WORK") for line in log.splitlines() if line.startswith("Running cmd:")]


# --- the comparator file ------------------------------------------------------------


@needs_perl
def test_comparator_is_the_vendored_script_plus_the_one_line_patch(tmp_path: Path, legacy_dir: Path) -> None:
    shutil.copyfile(legacy_dir / SCRIPTS["human_microbiome"], tmp_path / "targetAsm.pl")
    subprocess.run(["patch", "-p1", "-d", str(tmp_path), "-i", str(legacy_dir / FIX)], check=True, capture_output=True)
    assert (tmp_path / "targetAsm.pl").read_bytes() == (
        legacy_dir / COMPARATORS["human_microbiome_stopfix"]
    ).read_bytes()
    body = [line for line in (legacy_dir / FIX).read_text().splitlines() if not line.startswith(("---", "+++"))]
    removed = [line for line in body if line.startswith("-")]
    added = [line for line in body if line.startswith("+")]
    assert removed == ["-\t\tif(0 < $iter) {"]
    assert added == ["+\t\tif(0 < $iter && 0 < $reAsm) {"]


def test_comparator_checksum_and_vendored_scripts_untouched(legacy_dir: Path) -> None:
    path = verify_script(legacy_dir, "human_microbiome_stopfix")
    assert (
        sha256_file(path)
        == read_checksums(legacy_dir, COMPARATOR_CHECKSUMS)[COMPARATORS["human_microbiome_stopfix"].as_posix()]
    )
    assert (
        sha256_file(verify_script(legacy_dir, "human_microbiome"))
        == read_checksums(legacy_dir)[SCRIPTS["human_microbiome"].as_posix()]
    )
    assert "human_microbiome_stopfix" not in SCRIPTS  # never listed as a vendored baseline


@needs_perl
def test_instrumentation_patch_applies_to_the_comparator(tmp_path: Path, legacy_dir: Path) -> None:
    shutil.copyfile(legacy_dir / COMPARATORS["human_microbiome_stopfix"], tmp_path / "targetAsm.pl")
    (tmp_path / "targetAsm.pl").chmod(0o644)
    subprocess.run(
        ["patch", "-p1", "-d", str(tmp_path), "-i", str(legacy_dir / PATCH)], check=True, capture_output=True
    )
    patched = (tmp_path / "targetAsm.pl").read_text()
    assert "sub snapshot" in patched and "if(0 < $iter && 0 < $reAsm) {" in patched
    subprocess.run(["perl", "-c", str(tmp_path / "targetAsm.pl")], check=True, capture_output=True)


# --- behaviour (real Perl, fake tools) ------------------------------------------------

STALL = [10, 20, 20]  # the loop's second iteration does not improve (as F3/F4 in the M2 pilot)


@needs_perl
def test_vendored_script_does_not_stop_when_recruitment_stalls(
    tmp_path: Path, fixture1: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """Reproduces the bug: with iter = 25 it keeps iterating past both the stall and the limit."""
    manifest, prefix, calls = run(tmp_path, fixture1, monkeypatch, "human_microbiome", STALL)
    assert manifest is None  # only the fake KMA's call limit ended it
    assert calls == MAX_RECRUITMENTS > 26


@needs_perl
def test_comparator_stops_when_recruitment_stops_increasing(
    tmp_path: Path, fixture1: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    manifest, prefix, calls = run(tmp_path, fixture1, monkeypatch, "human_microbiome_stopfix", STALL, instrumented=True)
    assert manifest is not None and manifest["exit_code"] == 0
    assert calls == 3  # the first call plus two loop iterations; the second did not improve
    assert manifest["legacy_reported_iterations"] == 2
    assert manifest["iterations_run"] == 3  # rounds.tsv rows
    assert manifest["script"]["role"].startswith("corrected comparator")
    assert all(manifest["outputs"][s] is not None for s in OUTPUT_SUFFIXES)


@needs_perl
def test_comparator_respects_a_positive_iteration_limit(
    tmp_path: Path, fixture1: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    manifest, prefix, calls = run(tmp_path, fixture1, monkeypatch, "human_microbiome_stopfix", list(range(1, 100)), 5)
    assert manifest is not None and manifest["exit_code"] == 0
    assert calls == 6  # 1 + iter
    assert manifest["legacy_reported_iterations"] == 5


@needs_perl
@pytest.mark.parametrize(
    ("counts", "iterations", "calls", "reported"),
    [
        # Iteration counting: recruitment call 0 is the runIteration before the loop and is never compared;
        # loop iteration i (call i) is compared with the best count of loop iterations 1..i-1, starting at 0.
        # "Total number of iterations" reports loop iterations.
        ([10, 20, 20], 25, 3, 2),  # plateau at loop iteration 2
        ([1, 2, 3, 4, 4], 25, 5, 4),  # later plateau
        ([20, 20, 20], 25, 3, 2),  # constant counts: loop iteration 1 always beats 0, so >= 2 loop iterations
        ([5, 0], 25, 2, 1),  # nothing recruited in loop iteration 1: stop at once
        ([1, 2, 3, 2, 5], 25, 4, 3),  # a drop stops the run; a later rise is never reached
        (list(range(1, 100)), 1, 2, 1),  # limit 1: one loop iteration
        (list(range(1, 100)), 25, 26, 25),  # the pipeline's limit: 1 + 25 recruitment calls
    ],
)
def test_comparator_iteration_counting(
    tmp_path: Path,
    fixture1: dict[str, Path],
    monkeypatch: pytest.MonkeyPatch,
    counts: list[int],
    iterations: int,
    calls: int,
    reported: int,
) -> None:
    from argextender.eval.legacy_score import first_no_improvement

    manifest, prefix, made = run(tmp_path, fixture1, monkeypatch, "human_microbiome_stopfix", counts, iterations)
    assert manifest is not None and manifest["exit_code"] == 0
    assert (made, manifest["legacy_reported_iterations"]) == (calls, reported)
    # the scorer's stop-rule trace predicts the same stopping iteration from the read counts alone
    stall = first_no_improvement(counts[:calls])
    assert reported == (stall if stall is not None else iterations)


@needs_perl
@pytest.mark.parametrize(
    ("counts", "iterations"),
    [
        (list(range(1, 100)), 5),  # always increasing: stops at the limit in both scripts
        (STALL, -1),  # unlimited iterations: the vendored stop rule already works (no decrement)
    ],
)
def test_identical_where_the_correction_does_not_change_execution(
    tmp_path: Path, fixture1: dict[str, Path], monkeypatch: pytest.MonkeyPatch, counts: list[int], iterations: int
) -> None:
    results = {}
    for script in ("human_microbiome", "human_microbiome_stopfix"):
        monkeypatch.chdir(tmp_path)
        sub = tmp_path / script
        sub.mkdir()
        manifest, prefix, calls = run(sub, fixture1, monkeypatch, script, counts, iterations)
        assert manifest is not None and manifest["exit_code"] == 0
        # compressed files compared after decompression (the fake KMA's gzip headers carry a timestamp)
        outputs = {s: content(Path(f"{prefix}{s}")) for s in OUTPUT_SUFFIXES}
        results[script] = (calls, manifest["legacy_reported_iterations"], outputs, command_log(prefix))
    assert results["human_microbiome"] == results["human_microbiome_stopfix"]


def test_fake_tools_are_isolated_from_path() -> None:
    """The tests above must not pick up a real kma/spades: the harness only uses the named environment."""
    assert "FAKE_STATE" not in os.environ


# --- iteration-by-iteration comparison (argextender.legacy.compare) -------------------


def make_snapshots(prefix: Path, values: list[str], complete_last: bool = True) -> None:
    iters = Path(f"{prefix}.legacy_work") / "out.iters"
    for i, value in enumerate(values):
        d = iters / f"iter_{i:03d}"
        d.mkdir(parents=True)
        (d / "recruit.tmp.target.reads").write_text(value)
        (d / "recruit.tmp.target.kma.mapstat").write_text(
            f"## date\t2026-10-{i + 1:02d}\n## command\t{prefix}\n# h\nx\t{value}\n"
        )
        (d / "spades.spades.log").write_text(f"{prefix} {i}")  # differs between runs; ignored
        if complete_last or i < len(values) - 1:
            (d / "select.tmp.target.index.fasta").write_text(f">c\n{value}\n")


def test_compare_runs_finds_the_identical_prefix(tmp_path: Path) -> None:
    from argextender.legacy.compare import compare_runs

    a, b = tmp_path / "a" / "x", tmp_path / "b" / "x"
    make_snapshots(a, ["1", "2", "2", "2", "2"], complete_last=False)  # killed during its last iteration
    make_snapshots(b, ["1", "2", "2"])
    c = compare_runs(a, b)
    assert (c.snapshots_a, c.snapshots_b, c.identical_prefix, c.first_difference) == (4, 3, 3, None)
    assert c.b_is_prefix_of_a and c.final_outputs_identical is None


def test_compare_runs_reports_the_first_difference(tmp_path: Path) -> None:
    from argextender.legacy.compare import compare_runs

    a, b = tmp_path / "a" / "x", tmp_path / "b" / "x"
    make_snapshots(a, ["1", "2", "3"])
    make_snapshots(b, ["1", "9", "3"])
    for prefix in (a, b):
        for suffix in OUTPUT_SUFFIXES:
            data = b"same"
            Path(f"{prefix}{suffix}").write_bytes(gzip.compress(data) if suffix.endswith(".gz") else data)
    c = compare_runs(a, b)
    assert (c.identical_prefix, c.first_difference, c.final_outputs_identical) == (1, 1, True)
    assert not c.b_is_prefix_of_a


def test_stopfix_verdict_rules() -> None:
    from argextender.legacy.compare import RunComparison, stopfix_verdict

    same = RunComparison(26, 26, 26, None, True)
    assert stopfix_verdict(same, True, 25, None, True, 25)[0]
    assert not stopfix_verdict(RunComparison(26, 26, 10, 10, False), True, 25, None, True, 25)[0]
    looped = RunComparison(930, 4, 4, None, None)  # historical killed after 930 snapshots; corrected stopped
    ok, why = stopfix_verdict(looped, False, None, 3, True, 3)
    assert ok and "plateau" in why
    assert not stopfix_verdict(looped, False, None, 2, True, 3)[0]  # wrong stopping iteration
    assert not stopfix_verdict(RunComparison(930, 4, 2, 2, None), False, None, 3, True, 3)[0]  # diverged early
    assert not stopfix_verdict(looped, False, None, 3, False, None)[0]
