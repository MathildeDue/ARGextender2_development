"""Schedules A, B(N) and C (plan 08) with stand-in KMA and SPAdes (from test_msg_workflow).

The fake KMA recruits the first k reads of mate 1 in internal round r
(FAKE_PICKS), whatever the templates, so the pool grows deterministically;
the tests check which rounds assemble, what the templates are, how the pool
and the history evolve, and that every schedule makes the same number of
recruitment passes from the same seeds.
"""

from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner
from test_msg_workflow import cfg, env, records  # noqa: F401  (env is a fixture)

from argextender.cli import cli
from argextender.config import RunConfig
from argextender.errors import ToolError
from argextender.orchestrator import resume_workflow, run_workflow
from argextender.schedule import Schedule

# --- the schedule itself ----------------------------------------------------------------------


def test_pilot_assembly_rounds() -> None:
    assert Schedule("A", 15).assembly_rounds() == list(range(1, 16))
    assert Schedule("B", 15, 3).assembly_rounds() == [3, 6, 9, 12, 15]
    assert Schedule("C", 15).assembly_rounds() == [15]
    # later B variants: the last round always assembles
    assert Schedule("B", 15, 2).assembly_rounds() == [2, 4, 6, 8, 10, 12, 14, 15]
    assert Schedule("B", 15, 5).assembly_rounds() == [5, 10, 15]
    assert Schedule("B", 25, 3).assembly_rounds()[-2:] == [24, 25]


def test_schedule_rejects_inconsistent_settings() -> None:
    for bad in (("B", 15, None), ("A", 15, 3), ("C", 15, 2), ("B", 15, 0), ("A", 0, None), ("D", 15, None)):
        with pytest.raises(ValueError):
            Schedule(*bad)
    with pytest.raises(ValueError):
        Schedule("C", 15).assemble_after(16)


# --- configuration and CLI --------------------------------------------------------------------


def test_config_rules_for_b_and_c(env: dict[str, Any]) -> None:  # noqa: F811
    c = cfg(env, schedule="B", assemble_every=3, stop_rule="fixed-rounds", max_loop_rounds=14)
    assert c.total_rounds == 15 and c.schedule_plan == Schedule("B", 15, 3)
    with pytest.raises(ValueError, match="fixed-rounds"):
        cfg(env, schedule="B", assemble_every=3)  # legacy-corrected would allow early stops
    with pytest.raises(ValueError, match="assemble_every"):
        cfg(env, schedule="B", stop_rule="fixed-rounds", max_loop_rounds=14)
    with pytest.raises(ValueError, match="no intermediate targets"):
        cfg(env, schedule="C", stop_rule="fixed-rounds", max_loop_rounds=14)  # strain-graph source
    c = cfg(env, schedule="C", stop_rule="fixed-rounds", max_loop_rounds=14, target_source="scaffolds")
    assert c.schedule_plan == Schedule("C", 15)
    # compat keeps its defaults and its counting: 25 loop rounds after round 0 = 26 recruitment passes
    compat = cfg(env, profile="compat", target_source="scaffolds")
    assert compat.schedule == "A" and compat.max_loop_rounds == 25 and compat.total_rounds == 26


def test_cli_total_rounds_maps_to_internal_rounds(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:  # noqa: F811
    seen: list[RunConfig] = []

    def fake_run(config: RunConfig, argv: Any = None) -> dict[str, Any]:
        seen.append(config)
        return {"rounds": 0, "stopped_by": None}

    monkeypatch.setattr("argextender.orchestrator.run_workflow", fake_run)
    fx = env["fx"]
    args = ["run", "--reads-1", str(fx["read_1"]), "--reads-2", str(fx["read_2"]), "--targets", str(fx["db"])]
    args += ["--out-prefix", str(env["tmp"] / "cli" / "x"), "--profile", "msg", "--target-source", "strain-graph"]
    args += ["--schedule", "B", "--assemble-every", "3", "--stop-rule", "fixed-rounds", "--total-rounds", "15"]
    result = CliRunner().invoke(cli, args)
    assert result.exit_code == 0, result.output
    assert seen[0].max_loop_rounds == 14 and seen[0].total_rounds == 15 and seen[0].assemble_every == 3


# --- workflow -------------------------------------------------------------------------------------


def run_schedule(
    e: dict[str, Any], name: str, schedule: str, total: int = 7, **kw: Any
) -> tuple[RunConfig, dict[str, Any]]:
    extra: dict[str, Any] = {"schedule": schedule, "stop_rule": "fixed-rounds", "max_loop_rounds": total - 1}
    if schedule == "B":
        extra["assemble_every"] = kw.pop("n", 3)
    if schedule == "C":
        extra["target_source"] = "scaffolds"
    c = cfg(e, name, **{**extra, **kw})
    return c, run_workflow(c)


def schedule_table(prefix: Path) -> list[dict[str, str]]:
    return list(csv.DictReader(Path(f"{prefix}.schedule.tsv").open(), delimiter="\t"))


def test_every_schedule_makes_the_same_recruitment_passes(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:  # noqa: F811
    seen = {}
    for label, schedule in (("a", "A"), ("b", "B"), ("c", "C")):
        monkeypatch.setenv("FAKE_CALLS", str(env["tmp"] / f"calls_{label}.txt"))
        c, m = run_schedule(env, label, schedule)
        log = (env["tmp"] / f"calls_{label}.txt").read_text().splitlines()
        seen[schedule] = (
            m["recruitment_rounds"],
            m["assembly_rounds"],
            sum("-mem_mode" in line for line in log),
            (c.work_dir / "seeds.fasta").read_bytes(),
            m["stopped_by"],
        )
    assert seen["A"][1] == [1, 2, 3, 4, 5, 6, 7] and seen["B"][1] == [3, 6, 7] and seen["C"][1] == [7]
    assert {v[0] for v in seen.values()} == {7}  # 7 recruitment rounds each
    assert {v[2] for v in seen.values()} == {7}  # 7 KMA recruitment passes each
    assert len({v[3] for v in seen.values()}) == 1  # the same seeds
    assert {v[4] for v in seen.values()} == {"max_rounds"}


def test_b_templates_are_cycle_targets_plus_the_whole_pool(env: dict[str, Any]) -> None:  # noqa: F811
    c, m = run_schedule(env, "b", "B")
    rows = schedule_table(c.out_prefix)
    assert [r["recruitment_round"] for r in rows] == [str(k) for k in range(1, 8)]
    assert [r["assembled"] for r in rows] == ["0", "0", "1", "0", "0", "1", "1"]
    assert [r["cycle"] for r in rows] == ["0", "0", "0", "1", "1", "1", "2"]
    w = c.work_dir
    seeds = records(w / "seeds.fasta")
    # round 1: the seeds only; round 2: the seeds + both mates of every pair recruited in round 1 (picks 5)
    assert records(w / "round_000" / "target.fasta") == seeds
    r2 = records(w / "round_001" / "target.fasta")
    assert r2[: len(seeds)] == seeds and r2[len(seeds) :] == [f"x{i}_{m}" for i in range(5) for m in "12"]
    # rounds without assembly run no SPAdes; the pool accumulates (5, then 10 pairs)
    assert not (w / "round_001" / "spades").exists() and (w / "round_002" / "spades").is_dir()
    assert [int(r["pool_reads"]) for r in rows[:3]] == [10, 20, 30]
    # after the round-3 assembly: round 4 starts from the graph targets with an empty pool (D30)
    assert (w / "round_003" / "target.fasta").read_bytes() == (w / "round_002" / "next_targets.fasta").read_bytes()
    assert rows[3]["pool_reads_before"] == "0" and records(w / "round_003" / "target.fasta")[0] == "seg_2_arg"
    # the history persists over the reset and records each read's first round and cycle
    with gzip.open(f"{c.out_prefix}.reads_history.tsv.gz", "rt") as h:
        hist = list(csv.DictReader(h, delimiter="\t"))
    assert len(hist) == 30 and {r["first_cycle"] for r in hist} == {"0"}
    # targets are built only after the assemblies that start a new cycle (rounds 3 and 6)
    assert [r["round"] for r in csv.DictReader(Path(f"{c.out_prefix}.targets.tsv").open(), delimiter="\t")] == [
        "2",
        "5",
    ]
    assert m["outputs_from_round"] == 6 and Path(f"{c.out_prefix}.fasta").read_text().startswith(">NODE_1")


def test_c_assembles_once_and_builds_no_targets(env: dict[str, Any]) -> None:  # noqa: F811
    c, m = run_schedule(env, "c", "C")
    w = c.work_dir
    assert m["assembly_rounds"] == [7] and m["outputs_from_round"] == 6
    assert sorted(p.parent.name for p in w.glob("round_*/spades")) == ["round_006"]
    assert not list(w.glob("round_*/next_targets.fasta")) and not list(w.glob("round_*/graph_segments.fasta"))
    rows = schedule_table(c.out_prefix)
    pools = [int(r["pool_reads"]) for r in rows]
    assert pools == sorted(pools) and pools[-1] == 30  # never reset
    # every round recruits against the seeds plus the whole pool
    seeds = records(w / "seeds.fasta")
    for k in range(1, 7):
        t = records(w / f"round_{k:03d}" / "target.fasta")
        assert t[: len(seeds)] == seeds and len(t) == len(seeds) + int(rows[k - 1]["pool_reads"])
    assert [r["no_new_reads"] for r in rows] == ["0", "0", "0", "1", "1", "1", "1"]  # picks 5,10,15,15,...


def test_a_is_unchanged_by_the_schedules(env: dict[str, Any]) -> None:  # noqa: F811
    c, m = run_schedule(env, "a", "A")
    assert not Path(f"{c.out_prefix}.schedule.tsv").exists()  # A keeps its own loop and files
    assert "schedule" not in json.loads((c.work_dir / "checkpoint.json").read_text())["rounds"][0]
    assert m["assembly_rounds"] == list(range(1, 8)) and m["rounds"] == 7


@pytest.mark.parametrize("schedule", ["B", "C"])
def test_resume_mid_cycle_gives_identical_results(
    env: dict[str, Any],  # noqa: F811
    monkeypatch: pytest.MonkeyPatch,
    schedule: str,
) -> None:
    whole, _ = run_schedule(env, "whole", schedule)
    monkeypatch.setenv("FAKE_FAIL_ROUND", "4")  # internal round 4 = recruitment round 5: inside B's second cycle
    with pytest.raises(ToolError):
        run_schedule(env, "resumed", schedule)
    monkeypatch.delenv("FAKE_FAIL_ROUND")
    broken = Path(env["tmp"] / "resumed" / "fx.argx_work")
    resume_workflow(broken)
    prefix = env["tmp"] / "resumed" / "fx"
    for suffix in (".fasta", ".gfa", ".schedule.tsv", ".targets.tsv", ".arg_hits.tsv"):
        assert Path(f"{whole.out_prefix}{suffix}").read_bytes() == Path(f"{prefix}{suffix}").read_bytes(), suffix
    a = gzip.decompress(Path(f"{whole.out_prefix}.reads_history.tsv.gz").read_bytes())
    b = gzip.decompress(Path(f"{prefix}.reads_history.tsv.gz").read_bytes())
    assert a == b
    for k in range(7):
        rd = f"round_{k:03d}/target.fasta"
        assert (whole.work_dir / rd).read_bytes() == (broken / rd).read_bytes()
