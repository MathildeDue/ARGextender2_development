"""Streaming read handling (`read_store="stream"`) gives exactly what the in-memory store gives.

Store level: internal copies, names, pool FASTQs and templates byte-identical for random subsets, for
`/1 /2`, Illumina-comment and SRA-style names and gzip input; the same errors for inconsistent inputs.
Workflow level (stand-in KMA and SPAdes): every schedule (A compat, A graph, B(3), C) produces
byte-identical round files and outputs with both stores, and a streamed run resumes to the same result.
"""

from __future__ import annotations

import gzip
import random
import shutil
from pathlib import Path
from typing import Any

import pytest
from suite import make_scenario
from test_msg_workflow import cfg, env  # noqa: F401  (env is a fixture)

from argextender.errors import InputError, ToolError
from argextender.orchestrator import resume_workflow, run_workflow
from argextender.readstore import MemoryStore, StreamStore

SCENARIOS = ("F1_single_context", "F1n_illumina_names", "F1n_sra_names")


def stores(d: Path, tmp: Path, gz: bool = False) -> tuple[Any, Any, dict[str, Path], dict[str, Path]]:
    files = [d / "reads_1.fastq", d / "reads_2.fastq", d / "reads_singleton.fastq"]
    if gz:
        zipped = []
        for f in files:
            z = tmp / (f.name + ".gz")
            z.write_bytes(gzip.compress(f.read_bytes()))
            zipped.append(z)
        files = zipped
    mem, mem_copies = MemoryStore.prepare(*files, tmp / "mem")
    stream, stream_copies = StreamStore.prepare(*files, tmp / "stream")
    return mem, stream, mem_copies, stream_copies


@pytest.mark.parametrize("scenario", SCENARIOS)
@pytest.mark.parametrize("gz", [False, True])
def test_stores_are_identical(tmp_path: Path, scenario: str, gz: bool) -> None:
    d = make_scenario(scenario, tmp_path / "fx")
    mem, stream, mc, sc = stores(d, tmp_path, gz)
    assert (mem.pairs, mem.singletons) == (stream.pairs, stream.singletons) and mem.pairs > 100
    assert mc.keys() == sc.keys() and all(mc[k].read_bytes() == sc[k].read_bytes() for k in mc)
    rng = random.Random(3)
    for trial in range(4):
        pairs = rng.sample(range(mem.pairs), 1 + trial * 37)
        singles = rng.sample(range(mem.singletons), min(mem.singletons, 3 * trial))
        keys = {(i, rng.choice("12")) for i in rng.sample(range(mem.pairs), 25)} | {(i, "s") for i in singles}
        assert mem.names(keys) == stream.names(keys)
        out = {}
        for label, store in (("m", mem), ("s", stream)):
            paths = [tmp_path / f"{label}{trial}_{x}.fq" for x in "12s"]
            found = store.write_pool(pairs, singles, *paths, names_for=keys)
            assert found == mem.names(keys)
            t = tmp_path / f"{label}{trial}_t.fa"
            with t.open("w") as h:
                store.write_templates(set(pairs), set(singles), h)
            out[label] = [p.read_bytes() for p in [*paths, t]]
        assert out["m"] == out["s"], scenario


def test_stream_validation_errors_match_memory(tmp_path: Path) -> None:
    d = make_scenario("F1_single_context", tmp_path / "fx")
    r1, r2 = d / "reads_1.fastq", d / "reads_2.fastq"
    lines = r2.read_text().splitlines(keepends=True)
    shifted, short = tmp_path / "shifted.fq", tmp_path / "short.fq"
    shifted.write_text("".join(lines[4:] + lines[:4]))
    short.write_text("".join(lines[:-8]))
    for bad in (shifted, short):
        with pytest.raises(InputError) as m:
            MemoryStore.prepare(r1, bad, None, tmp_path / "m")
        with pytest.raises(InputError) as s:
            StreamStore.prepare(r1, bad, None, tmp_path / "s")
        assert str(m.value) == str(s.value)
    # a singletons file without records: no internal copy, as in the in-memory store
    blank = tmp_path / "blank.fq"
    blank.write_text("\n")
    _, mc = MemoryStore.prepare(r1, r2, blank, tmp_path / "m2")
    _, sc = StreamStore.prepare(r1, r2, blank, tmp_path / "s2")
    assert sorted(mc) == sorted(sc) == ["1", "2"]


# --- whole runs ------------------------------------------------------------------------------------

ARMS: dict[str, dict[str, Any]] = {
    "A-scaffold": {"profile": "compat", "target_source": "scaffolds", "stop_rule": "fixed-rounds"},
    "A-graph": {"stop_rule": "fixed-rounds"},
    "B3": {"schedule": "B", "assemble_every": 3, "stop_rule": "fixed-rounds"},
    "C": {"schedule": "C", "target_source": "scaffolds", "stop_rule": "fixed-rounds"},
}
COMPARED = (
    "target.fasta",
    "recruited_reads.txt",
    "pool_1.fq",
    "pool_2.fq",
    "pool_s.fq",
    "pool.json",
    "selected.fasta",
    "next_targets.fasta",
)
OUTPUTS = (".fasta", ".gfa", ".arg_hits.tsv", ".targets.tsv", ".schedule.tsv")


def run_dir_snapshot(c: Any) -> dict[str, bytes]:
    snap: dict[str, bytes] = {}
    for rd in sorted(c.work_dir.glob("round_*")):
        for name in COMPARED:
            if (rd / name).is_file():
                snap[f"{rd.name}/{name}"] = (rd / name).read_bytes()
        snap[f"{rd.name}/history"] = gzip.decompress((rd / "history_new.tsv.gz").read_bytes())
    for suffix in OUTPUTS:
        p = Path(f"{c.out_prefix}{suffix}")
        if p.is_file():
            snap[suffix] = p.read_bytes()
    snap["reads_history"] = gzip.decompress(Path(f"{c.out_prefix}.reads_history.tsv.gz").read_bytes())
    for mate in "12s":
        p = c.work_dir / "reads" / f"reads_internal_{mate}.fastq"
        if p.is_file():
            snap[f"internal_{mate}"] = p.read_bytes()
    return snap


@pytest.mark.parametrize("arm", list(ARMS))
def test_runs_are_identical_with_both_stores(env: dict[str, Any], arm: str) -> None:  # noqa: F811
    kw = {**ARMS[arm], "max_loop_rounds": 4}
    a = cfg(env, f"{arm}_mem", read_store="memory", **kw)
    b = cfg(env, f"{arm}_stream", read_store="stream", **kw)
    ma, mb = run_workflow(a), run_workflow(b)
    assert ma["rounds"] == mb["rounds"] == 5 and ma["stopped_by"] == mb["stopped_by"]
    sa, sb = run_dir_snapshot(a), run_dir_snapshot(b)
    assert sa.keys() == sb.keys() and any(k.endswith("pool_1.fq") for k in sa)
    assert [k for k in sa if sa[k] != sb[k]] == []
    assert mb["config"]["read_store"] == "stream"


@pytest.mark.parametrize("arm", ["A-graph", "C"])
def test_streamed_run_resumes_identically(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch, arm: str) -> None:  # noqa: F811
    kw = {**ARMS[arm], "max_loop_rounds": 4, "read_store": "stream"}
    whole = cfg(env, f"{arm}_whole", **kw)
    run_workflow(whole)
    monkeypatch.setenv("FAKE_FAIL_ROUND", "2")
    broken = cfg(env, f"{arm}_broken", **kw)
    with pytest.raises(ToolError):
        run_workflow(broken)
    monkeypatch.delenv("FAKE_FAIL_ROUND")
    resume_workflow(broken.work_dir)
    sa, sb = run_dir_snapshot(whole), run_dir_snapshot(broken)
    assert [k for k in sa if sa.get(k) != sb.get(k)] == [] and sa.keys() == sb.keys()
    shutil.rmtree(broken.work_dir)


def test_stream_compare_script(env: dict[str, Any], tmp_path: Path) -> None:  # noqa: F811
    """slurm/stream_compare.py finds no difference between a streamed and an in-memory run, and finds one."""
    import subprocess
    import sys

    roots = {"mem": tmp_path / "mem", "stream": tmp_path / "stream"}
    for label, store in (("mem", "memory"), ("stream", "stream")):
        c = cfg(env, f"cmp_{label}", read_store=store, **{**ARMS["A-graph"], "max_loop_rounds": 2})
        c = c.model_copy(update={"out_prefix": roots[label] / "A-graph" / "sample_4" / "sample_4"})
        run_workflow(c)
    script = Path(__file__).resolve().parents[1] / "slurm" / "stream_compare.py"
    args = [
        sys.executable,
        str(script),
        "--stream",
        str(roots["stream"]),
        "--memory",
        str(roots["mem"]),
        "--arms",
        "A-graph",
        "--final-arms",
        "A-graph",
        "--out",
        str(tmp_path / "out"),
    ]
    ok = subprocess.run(args, capture_output=True, text=True)
    assert ok.returncode == 0 and "A-graph:" in ok.stdout and " 0 differ" in ok.stdout, ok.stdout + ok.stderr
    pool = next((roots["stream"] / "A-graph" / "sample_4").glob("*.argx_work/round_001/pool_1.fq"))
    pool.write_text(pool.read_text() + "@extra\nA\n+\nI\n")
    bad = subprocess.run(args, capture_output=True, text=True)
    assert bad.returncode == 1 and " 1 differ" in bad.stdout


def test_streaming_is_the_default(env: dict[str, Any]) -> None:  # noqa: F811
    assert cfg(env).read_store == "stream"
