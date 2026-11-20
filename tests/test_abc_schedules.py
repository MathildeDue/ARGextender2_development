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
from argextender.config import RunConfig, upgrade_config
from argextender.errors import ToolError
from argextender.graph.graph_selection import CONTIG_END_BP, write_contig_ends
from argextender.orchestrator import resume_workflow, run_workflow
from argextender.schedule import Schedule
from argextender.targets import read_fasta_records

# --- the schedule itself ----------------------------------------------------------------------


def test_pilot_assembly_rounds() -> None:
    assert Schedule("A", 15).assembly_rounds() == list(range(1, 16))
    assert Schedule("B", 15, 3).assembly_rounds() == [3, 6, 9, 12, 15]
    assert Schedule("C", 15).assembly_rounds() == [15]
    assert Schedule("T", 15).assembly_rounds() == list(range(1, 16))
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


# --- schedule T: recruitment to the contig ends, the previous contigs as SPAdes trusted contigs -------


def test_contig_ends_keep_short_contigs_whole(tmp_path: Path) -> None:
    long, short = "A" * 400 + "C" * 200 + "G" * 400, "T" * 800  # 1,000 bp: two ends; 800 bp: the ends would meet
    contigs = tmp_path / "selected.fasta"
    contigs.write_text(f">NODE_1_length_1000 extra\n{long}\n>NODE_2_length_800\n{short}\n")
    write_contig_ends(contigs, tmp_path / "ends.fasta", 400)
    assert read_fasta_records(tmp_path / "ends.fasta") == [
        ("NODE_1_length_1000_left", "A" * 400),
        ("NODE_1_length_1000_right", "G" * 400),
        ("NODE_2_length_800", short),
    ]
    contigs.write_text("")  # nothing selected: no targets, so the run stops on empty targets
    write_contig_ends(contigs, tmp_path / "none.fasta", 400)
    assert (tmp_path / "none.fasta").read_text() == ""


def test_config_rules_for_t(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:  # noqa: F811
    c = cfg(env, profile="compat", target_source="scaffolds", schedule="T", stop_rule="fixed-rounds")
    assert c.schedule_plan == Schedule("T", 26)
    with pytest.raises(ValueError, match="fixed-rounds"):
        cfg(env, profile="compat", target_source="scaffolds", schedule="T")  # legacy-corrected
    with pytest.raises(ValueError, match="schedule T"):
        cfg(env, schedule="T", stop_rule="fixed-rounds")  # graph targets
    seen: list[RunConfig] = []
    monkeypatch.setattr(
        "argextender.orchestrator.run_workflow",
        lambda config, argv=None: seen.append(config) or {"rounds": 0, "stopped_by": None},
    )
    fx = env["fx"]
    args = ["run", "--reads-1", str(fx["read_1"]), "--reads-2", str(fx["read_2"]), "--targets", str(fx["db"])]
    args += ["--out-prefix", str(env["tmp"] / "cli" / "t"), "--profile", "compat", "--schedule", "T"]
    result = CliRunner().invoke(cli, [*args, "--stop-rule", "fixed-rounds", "--total-rounds", "15"])
    assert result.exit_code == 0, result.output
    assert seen[0].schedule == "T" and seen[0].total_rounds == 15


def spades_calls(work: Path) -> list[str]:
    return [line for line in (work / "tools.log").read_text().splitlines() if "spades.py" in line]


def test_t_recruits_to_the_ends_and_assembles_with_the_previous_contigs(env: dict[str, Any]) -> None:  # noqa: F811
    c, m = run_schedule(env, "t", "T", profile="compat", target_source="scaffolds")
    w = c.work_dir.resolve()
    assert m["schedule"] == "T" and m["assembly_rounds"] == list(range(1, 8)) and m["stopped_by"] == "max_rounds"
    assert not Path(f"{c.out_prefix}.schedule.tsv").exists()  # T runs in A's loop
    # round 0 recruits to the seeds; every later round to the ends of the previous round's selected contigs
    assert (w / "round_000" / "target.fasta").read_bytes() == (w / "seeds.fasta").read_bytes()
    for k in range(1, 7):
        (name, seq), *rest = read_fasta_records(w / f"round_{k - 1:03d}" / "selected.fasta")
        assert not rest and len(seq) > 2 * CONTIG_END_BP  # the stand-in SPAdes: one long scaffold
        assert read_fasta_records(w / f"round_{k:03d}" / "target.fasta") == [
            (f"{name.split()[0]}_left", seq[:CONTIG_END_BP]),
            (f"{name.split()[0]}_right", seq[-CONTIG_END_BP:]),
        ]
        prov = json.loads((w / f"round_{k - 1:03d}" / "targets_provenance.json").read_text())
        assert prov["source"] == "scaffolds" and prov["end_bp"] == CONTIG_END_BP
    # SPAdes: no trusted contigs in round 0 (only seeds exist), then the complete previous selection
    calls = spades_calls(w)
    assert len(calls) == 7 and "--trusted-contigs" not in calls[0]
    for k in range(1, 7):
        assert f"--trusted-contigs {w}/round_{k - 1:03d}/selected.fasta --meta " in calls[k]


def test_a_gets_no_trusted_contigs_and_whole_targets(env: dict[str, Any]) -> None:  # noqa: F811
    c, _ = run_schedule(env, "a", "A", profile="compat", target_source="scaffolds")
    w = c.work_dir
    assert not any("--trusted-contigs" in line for line in spades_calls(w))
    assert (w / "round_001" / "target.fasta").read_bytes() == (w / "round_000" / "selected.fasta").read_bytes()


def test_t_resumes_to_identical_results(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:  # noqa: F811
    t = {"profile": "compat", "target_source": "scaffolds"}
    whole, _ = run_schedule(env, "whole", "T", **t)
    monkeypatch.setenv("FAKE_FAIL_ROUND", "4")
    with pytest.raises(ToolError):
        run_schedule(env, "resumed", "T", **t)
    monkeypatch.delenv("FAKE_FAIL_ROUND")
    broken = Path(env["tmp"] / "resumed" / "fx.argx_work")
    resume_workflow(broken)
    prefix = env["tmp"] / "resumed" / "fx"
    for suffix in (".fasta", ".gfa", ".targets.tsv", ".arg_hits.tsv"):
        assert Path(f"{whole.out_prefix}{suffix}").read_bytes() == Path(f"{prefix}{suffix}").read_bytes(), suffix
    for k in range(7):
        rd = f"round_{k:03d}/target.fasta"
        assert (whole.work_dir / rd).read_bytes() == (broken / rd).read_bytes()
    # the resumed round 4 still assembles with round 3's contigs
    assert f"--trusted-contigs {broken.resolve()}/round_003/selected.fasta " in spades_calls(broken)[-3]


def test_contig_end_bp_rules(env: dict[str, Any]) -> None:  # noqa: F811
    t = {"profile": "compat", "target_source": "scaffolds", "stop_rule": "fixed-rounds"}
    assert cfg(env, schedule="T", **t).contig_end_bp == CONTIG_END_BP
    assert cfg(env, schedule="T", contig_end_bp=0, **t).contig_end_bp == 0
    with pytest.raises(ValueError, match=">= 0"):
        cfg(env, schedule="T", contig_end_bp=-1, **t)
    with pytest.raises(ValueError, match="only applies to schedule T"):
        cfg(env, schedule="A", contig_end_bp=1000, profile="compat", target_source="scaffolds")
    # a checkpoint written before the setting existed still resumes (its config gains the default)
    recorded = cfg(env, schedule="T", **t).model_dump(mode="json")
    del recorded["contig_end_bp"]
    assert upgrade_config(recorded) == cfg(env, schedule="T", **t).model_dump(mode="json")


def selection_inputs(work: Path) -> list[str]:
    """The `-i` file of every KMA selection run (`select.kma`), in run order."""
    lines = [line.split() for line in (work / "tools.log").read_text().splitlines() if "select.kma" in line]
    return [Path(words[words.index("-i") + 1]).name for words in lines]


def test_t_selects_from_contigs_and_a_from_scaffolds(env: dict[str, Any]) -> None:  # noqa: F811
    t, mt = run_schedule(env, "tc", "T", profile="compat", target_source="scaffolds")
    a, ma = run_schedule(env, "ac", "A", profile="compat", target_source="scaffolds")
    assert mt["config"]["select_from"] == "contigs" and ma["config"]["select_from"] == "scaffolds"
    assert selection_inputs(t.work_dir) == ["contigs.fasta"] * 7  # D58: every round of T
    assert set(selection_inputs(a.work_dir)) == {"scaffolds.fasta"}


def test_select_from_rules(env: dict[str, Any]) -> None:  # noqa: F811
    t = {"profile": "compat", "target_source": "scaffolds", "stop_rule": "fixed-rounds"}
    a = {"profile": "compat", "target_source": "scaffolds"}
    assert cfg(env, schedule="T", **t).select_from == "contigs"
    assert cfg(env, schedule="A", **a).select_from == "scaffolds"
    assert cfg(env, schedule="T", select_from="scaffolds", **t).select_from == "scaffolds"  # the pre-D58 T
    with pytest.raises(ValueError, match="only applies to schedule T"):
        cfg(env, schedule="A", select_from="contigs", **a)
    with pytest.raises(ValueError, match="'scaffolds' or 'contigs'"):
        cfg(env, schedule="T", select_from="graph", **t)
    # a T checkpoint from before D58 selected from scaffolds.fasta, and resumes doing so
    recorded = cfg(env, schedule="T", **t).model_dump(mode="json")
    del recorded["select_from"]
    assert upgrade_config(recorded)["select_from"] == "scaffolds"


# --- schedule B with trusted contigs (D59) ---------------------------------------------------------------


def test_b_trusted_contigs_rules(env: dict[str, Any]) -> None:  # noqa: F811
    b = {"schedule": "B", "assemble_every": 3, "stop_rule": "fixed-rounds", "max_loop_rounds": 14}
    assert not cfg(env, **b).trusted_contigs and cfg(env, **b).select_from == "scaffolds"  # B unchanged
    c = cfg(env, trusted_contigs=True, **b)
    assert c.trusted_contigs and c.select_from == "contigs"
    with pytest.raises(ValueError, match="trusted_contigs applies to schedule B"):
        cfg(env, schedule="A", trusted_contigs=True, profile="compat", target_source="scaffolds")
    with pytest.raises(ValueError, match="only applies to schedule T and B with trusted contigs"):
        cfg(env, select_from="contigs", **b)
    # a B checkpoint from before D59 resumes without trusted contigs
    recorded = cfg(env, **b).model_dump(mode="json")
    del recorded["trusted_contigs"]
    assert upgrade_config(recorded)["trusted_contigs"] is False


def test_b_trusted_contigs_come_from_the_previous_assembly(env: dict[str, Any]) -> None:  # noqa: F811
    c, m = run_schedule(env, "bt", "B", trusted_contigs=True)
    w = c.work_dir.resolve()
    assert m["config"]["trusted_contigs"] and m["config"]["select_from"] == "contigs"
    calls = spades_calls(w)  # B(3) over 7 rounds assembles after rounds 3, 6, 7 (internal 2, 5, 6)
    assert len(calls) == 3 and "--trusted-contigs" not in calls[0]
    assert f"--trusted-contigs {w}/round_002/selected.fasta " in calls[1]
    assert f"--trusted-contigs {w}/round_005/selected.fasta " in calls[2]
    assert selection_inputs(w) == ["contigs.fasta"] * 3
    plain, _ = run_schedule(env, "bp", "B")  # without the option: B exactly as before
    assert not any("--trusted-contigs" in line for line in spades_calls(plain.work_dir))
    assert set(selection_inputs(plain.work_dir)) == {"scaffolds.fasta"}


def test_b_trusted_contigs_resume_mid_cycle(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:  # noqa: F811
    whole, _ = run_schedule(env, "whole", "B", trusted_contigs=True)
    monkeypatch.setenv("FAKE_FAIL_ROUND", "4")  # inside the second cycle: round 5 needs round 2's contigs
    with pytest.raises(ToolError):
        run_schedule(env, "resumed", "B", trusted_contigs=True)
    monkeypatch.delenv("FAKE_FAIL_ROUND")
    broken = Path(env["tmp"] / "resumed" / "fx.argx_work")
    resume_workflow(broken)
    prefix = env["tmp"] / "resumed" / "fx"
    for suffix in (".fasta", ".gfa", ".schedule.tsv", ".targets.tsv", ".arg_hits.tsv"):
        assert Path(f"{whole.out_prefix}{suffix}").read_bytes() == Path(f"{prefix}{suffix}").read_bytes(), suffix
    assert f"--trusted-contigs {broken.resolve()}/round_002/selected.fasta " in spades_calls(broken)[-2]


@pytest.mark.parametrize("end_bp", [100, 0])
def test_t_contig_end_bp(env: dict[str, Any], end_bp: int) -> None:  # noqa: F811
    c, m = run_schedule(env, f"t{end_bp}", "T", profile="compat", target_source="scaffolds", contig_end_bp=end_bp)
    w = c.work_dir.resolve()
    assert m["config"]["contig_end_bp"] == end_bp
    for k in range(1, 7):
        (name, seq), *_ = read_fasta_records(w / f"round_{k - 1:03d}" / "selected.fasta")
        targets = read_fasta_records(w / f"round_{k:03d}" / "target.fasta")
        if end_bp:  # the ends at the chosen length
            assert targets == [(f"{name.split()[0]}_left", seq[:end_bp]), (f"{name.split()[0]}_right", seq[-end_bp:])]
        else:  # 0: the whole contigs, exactly A's targets
            assert (w / f"round_{k:03d}" / "target.fasta").read_bytes() == (
                w / f"round_{k - 1:03d}" / "selected.fasta"
            ).read_bytes()
        # either way SPAdes gets the complete previous selection as trusted contigs
        assert f"--trusted-contigs {w}/round_{k - 1:03d}/selected.fasta " in spades_calls(w)[k]
