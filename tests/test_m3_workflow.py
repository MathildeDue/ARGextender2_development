"""The M3 workflow (argextender.orchestrator) end to end with stand-in KMA and SPAdes executables.

The fake KMA recruits, in each recruitment call, the first k R1 records of
its first input file (k from FAKE_PICKS; the last value repeats) and reports
Σ readCountAln = k, so plateaus and growth can be scripted. The fake SPAdes
writes one scaffold and a graph. Real-tool parity is a Slurm job
(slurm/m3_parity.sbatch).
"""

from __future__ import annotations

import csv
import gzip
import json
import sys
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner

from argextender.cli import cli
from argextender.config import RunConfig
from argextender.errors import ConfigError, InputError
from argextender.orchestrator import run_workflow
from argextender.recruit.kma import RECRUIT_FLAGS, SELECT_FLAGS

FAKE_KMA = r"""
import gzip, os, sys
args = sys.argv[1:]
if args == ["-v"]:
    print("KMA-" + os.environ.get("FAKE_KMA_VERSION", "1.6.18")); sys.exit(0)
if args[:1] == ["index"]:
    sys.exit(0)
out = args[args.index("-o") + 1]
inputs = args[args.index("-i") + 1 : args.index("-o")]
with open(os.environ["FAKE_CALLS"], "a") as log:
    log.write(" ".join(args) + "\n")
if "-mem_mode" in args:
    state = os.environ["FAKE_STATE"]
    n = int(open(state).read()) if os.path.exists(state) else 0
    open(state, "w").write(str(n + 1))
    picks = [int(x) for x in os.environ["FAKE_PICKS"].split(",")]
    k = picks[min(n, len(picks) - 1)]
    names = []
    with open(inputs[0]) as fq:
        for i, line in enumerate(fq):
            if i % 4 == 0 and len(names) < k:
                names.append(line[1:].split()[0])
    if len(inputs) > 2 and k > 0 and os.environ.get("FAKE_SINGLETON") == "1":
        with open(inputs[2]) as fq:
            names.append(fq.readline()[1:].split()[0])
    with gzip.open(out + ".frag.gz", "wt") as f:
        for name in names:
            f.write(f"ACGT\t1\t100\t0\t100\ttarget\t{name}\n")
    with open(out + ".mapstat", "w") as f:
        f.write("## method\tKMA\n# refSequence\n")
        f.write("\t".join(["target"] + ["0"] * 12 + [str(k), "0"]) + "\n")
else:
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
n = sum(1 for _ in open(args[args.index("-1") + 1])) // 4 if "-1" in args else 0
seq = "ACGTTGCA" * (50 + n)
with open(os.path.join(out, "scaffolds.fasta"), "w") as f:
    f.write(f">NODE_1_length_{len(seq)}_cov_10.000000\n{seq}\n")
with open(os.path.join(out, "assembly_graph_with_scaffolds.gfa"), "w") as f:
    f.write(f"S\t1\t{seq}\n")
with open(os.path.join(out, "spades.log"), "w") as f:
    f.write(" ".join(args) + "\n")
open(os.path.join(out, "big_intermediate.bin"), "w").write("x")
"""


def fake_prefix(root: Path) -> Path:
    bin_dir = root / "bin"
    bin_dir.mkdir(parents=True)
    for name, body in (("kma", FAKE_KMA), ("spades.py", FAKE_SPADES)):
        exe = bin_dir / name
        exe.write_text(f"#!{sys.executable}\n{body}")
        exe.chmod(0o755)
    return root


@pytest.fixture
def setup(tmp_path: Path, fixture1: dict[str, Path], monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    monkeypatch.setenv("FAKE_STATE", str(tmp_path / "state"))
    monkeypatch.setenv("FAKE_CALLS", str(tmp_path / "calls.txt"))
    return {"tmp": tmp_path, "prefix": fake_prefix(tmp_path / "env"), "fx": fixture1}


def config(s: dict[str, Any], **kw: Any) -> RunConfig:
    fx = s["fx"]
    base: dict[str, Any] = {
        "reads_1": fx["read_1"],
        "reads_2": fx["read_2"],
        "singletons": fx["singletons"],
        "targets": fx["db"],
        "out_prefix": s["tmp"] / "out" / "fx",
        "tool_prefix": s["prefix"],
    }
    return RunConfig(**{**base, **kw})


def rounds(prefix: Path) -> list[dict[str, str]]:
    return list(csv.DictReader(Path(f"{prefix}.rounds.tsv").open(), delimiter="\t"))


def test_plateau_stops_after_the_first_loop_round_without_improvement(
    setup: dict[str, Any], monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("FAKE_PICKS", "5,10,10")
    cfg = config(setup)
    m = run_workflow(cfg)
    assert (m["rounds"], m["loop_rounds"], m["stopped_by"], m["outputs_from_round"]) == (3, 2, "no_improvement", 2)
    rows = rounds(cfg.out_prefix)
    assert [r["readcount_aln"] for r in rows] == ["5", "10", "10"]
    assert [r["stopped_by"] for r in rows] == ["", "", "no_improvement"]
    # mate rescue: k R1 records recruited directly, their R2 mates rescued; the pool holds both mates
    assert [(r["direct"], r["rescued"], r["active_pool"]) for r in rows] == [
        ("5", "5", "10"),
        ("10", "10", "20"),
    ] * 1 + [("10", "10", "20")]
    assert rows[1]["new_direct"] == "5" and rows[2]["new_direct"] == "0"
    assert rows[-1]["history_total"] == "20"
    for suffix in (".fasta", ".gfa", ".frag.gz", ".frag_raw.gz"):
        assert m["outputs"][suffix]["bytes"] > 0
    assert m["tools"]["kma"]["version"] == "1.6.18" and m["tool_calls"]["spades.py"] == 3
    assert m["profile"] == "compat" and m["schedule"] == "A" and m["host"]["hostname"]
    history = gzip.open(Path(f"{cfg.out_prefix}.reads_history.tsv.gz"), "rt").read().splitlines()
    assert len(history) == 21 and "\trescued" in history[1 + 5]
    assert json.loads(Path(f"{cfg.out_prefix}.run_manifest.json").read_text()) == m


def test_positive_round_limit_is_respected(setup: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("FAKE_PICKS", ",".join(map(str, range(1, 50))))
    m = run_workflow(config(setup, max_loop_rounds=3))
    assert (m["rounds"], m["loop_rounds"], m["stopped_by"]) == (4, 3, "max_rounds")


def test_fixed_rounds_runs_through_plateaus(setup: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("FAKE_PICKS", "5,10,10")
    m = run_workflow(config(setup, stop_rule="fixed-rounds", max_loop_rounds=4))
    assert (m["rounds"], m["stopped_by"]) == (5, "max_rounds")


def test_nothing_recruited_gives_empty_outputs(setup: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("FAKE_PICKS", "0")
    m = run_workflow(config(setup))
    assert (m["rounds"], m["stopped_by"], m["outputs_from_round"]) == (1, "empty_target", None)
    assert all(m["outputs"][s]["bytes"] == 0 for s in m["outputs"])
    assert m["tool_calls"]["spades.py"] == 0


def test_commands_carry_the_legacy_flags(setup: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("FAKE_PICKS", "5,10,10")
    monkeypatch.setenv("FAKE_SINGLETON", "1")
    cfg = config(setup)
    run_workflow(cfg)
    calls = (setup["tmp"] / "calls.txt").read_text().splitlines()
    recruit = [c for c in calls if "-mem_mode" in c]
    select = [c for c in calls if "-proxi" in c]
    assert len(recruit) == 3 and len(select) == 3
    assert all(c.endswith(" ".join(RECRUIT_FLAGS) + " -t 1") and " -tmp -t_db " in c for c in recruit)
    assert all(c.endswith(" ".join(SELECT_FLAGS) + " -t 1") for c in select)
    # the recruitment reads all three internal copies, in the legacy order R1, R2, singletons
    assert "reads_internal_1.fastq" in recruit[0] and recruit[0].index("internal_2") < recruit[0].index("internal_s")
    spades_args = (cfg.work_dir / "round_000" / "spades" / "spades.log").read_text().split()
    assert spades_args[:8] == [
        "--only-assembler",
        "-k",
        "21,33,55,87",
        "-o",
        str(cfg.work_dir / "round_000" / "spades"),
        "-t",
        "1",
        "--meta",
    ]
    assert spades_args[-2] == "-s"  # a recruited singleton is passed with -s
    assert not (cfg.work_dir / "round_000" / "spades" / "big_intermediate.bin").exists()
    # the assembler gets the original FASTQ records (original headers, original order)
    pool = (cfg.work_dir / "round_000" / "pool_1.fq").read_text().splitlines()
    assert pool[0] == setup["fx"]["read_1"].read_text().splitlines()[0]
    assert (
        (cfg.work_dir / "round_000" / "recruited_reads.txt").read_text().split()[0].startswith(pool[0][1:].split()[0])
    )


def test_wrong_tool_version_is_refused(setup: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("FAKE_KMA_VERSION", "1.4.9")
    with pytest.raises(ConfigError, match=r"kma 1\.4\.9 \(expected 1\.6\.18\)"):
        run_workflow(config(setup))


def test_out_of_sync_reads_are_refused_before_any_tool_call(setup: dict[str, Any], tmp_path: Path) -> None:
    lines = setup["fx"]["read_2"].read_text().splitlines()
    shifted = tmp_path / "r2.fastq"
    shifted.write_text("\n".join(lines[4:] + lines[:4]) + "\n")
    with pytest.raises(InputError, match="out of sync"):
        run_workflow(config(setup, reads_2=shifted))
    assert not (setup["tmp"] / "calls.txt").exists()


def test_existing_work_directory_is_refused(setup: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("FAKE_PICKS", "5,10,10")
    cfg = config(setup)
    run_workflow(cfg)
    with pytest.raises(InputError, match="already exists"):
        run_workflow(cfg)


def test_cli_run(setup: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("FAKE_PICKS", "5,10,10")
    fx = setup["fx"]
    out = setup["tmp"] / "cli" / "fx"
    args = [
        "run",
        "--reads-1",
        str(fx["read_1"]),
        "--reads-2",
        str(fx["read_2"]),
        "--singletons",
        str(fx["singletons_empty"]),
        "--targets",
        str(fx["db"]),
        "--out-prefix",
        str(out),
        "--tool-prefix",
        str(setup["prefix"]),
        "--max-rounds",
        "25",
    ]
    result = CliRunner().invoke(cli, args, standalone_mode=False, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    assert "stopped by no_improvement" in result.output
    inputs = json.loads(Path(f"{out}.run_manifest.json").read_text())["inputs"]
    assert inputs["singletons"] == 0  # the count
    assert len(inputs["files"]["singletons"]["sha256"]) == 64  # the file record is kept as well


# --- parity comparison (argextender.legacy.parity) on hand-made Perl / Python run directories ---


def make_pair(
    tmp: Path, perl_reads: list[str], py_reads: list[str], py_selected: str = ">c\nACGT\n"
) -> tuple[Path, Path]:
    perl, py = tmp / "perl" / "x", tmp / "py" / "x"
    for i, reads in enumerate(perl_reads):
        d = Path(f"{perl}.legacy_work") / "out.iters" / f"iter_{i:03d}"
        d.mkdir(parents=True)
        (d / "recruit.tmp.target.reads").write_text(reads)
        (d / "recruit.tmp.target.kma.mapstat").write_text("## date\t1\n# h\nt\t5\n")
        (d / "target.db.fasta").write_text(">t\nAC\nGT\n")
        (d / "select.tmp.target.index.fasta").write_text(">c\nACGT\n")
    for i, reads in enumerate(py_reads):
        d = Path(f"{py}.argx_work") / f"round_{i:03d}"
        d.mkdir(parents=True)
        (d / "recruited_reads.txt").write_text(reads)
        (d / "recruit.mapstat").write_text("## date\t2\n# h\nt\t5\n")
        (d / "target.fasta").write_text(">t\nACGT\n")  # same sequence, other line wrapping
        (d / "selected.fasta").write_text(py_selected)
    for prefix in (perl, py):
        for s in (".fasta", ".gfa", ".frag.gz", ".frag_raw.gz"):
            Path(f"{prefix}{s}").write_bytes(gzip.compress(b"x") if s.endswith(".gz") else b"x")
    return perl, py


def test_parity_identical_runs(tmp_path: Path) -> None:
    from argextender.legacy.parity import compare_parity

    perl, py = make_pair(tmp_path, ["a/1\nb/2\n", "a/1\n"], ["b/2\na/1\n", "a/1\n"])  # read order does not matter
    p = compare_parity(perl, py)
    assert p.identical and p.first_difference() is None


def test_parity_reports_the_first_difference(tmp_path: Path) -> None:
    from argextender.legacy.parity import compare_parity

    perl, py = make_pair(tmp_path, ["a/1\n", "a/1\n"], ["a/1\n", "a/1\nc/1\n"])
    assert compare_parity(perl, py).first_difference() == "round 1: recruited reads (Perl 1, Python 2, common 1)"
    perl, py = make_pair(tmp_path / "b", ["a/1\n"], ["a/1\n"], py_selected=">c\nACGG\n")
    assert compare_parity(perl, py).first_difference() == "round 0: selected"
    perl, py = make_pair(tmp_path / "c", ["a/1\n", "a/1\n"], ["a/1\n"])
    assert compare_parity(perl, py).first_difference() == "rounds: Perl 2, Python 1"
