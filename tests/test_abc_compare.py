"""slurm/abc_compare.py end to end: four arms run with the stand-in tools on a generated F1 scenario.

The fake KMA recruits the first k reads per round regardless of the templates and the fake SPAdes
writes fixed contigs, so the biological values are not meaningful; the test checks that every
strategy is scored by the same code from the same truth, the table structure (one row per round,
one assessment per scheduled assembly), the accounting (new / cumulative / pool reads), and that
missing, incomplete or mismatched runs are reported.
"""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path
from typing import Any

import pytest
from suite import DB_M2, make_scenario
from test_msg_workflow import fake_prefix

from argextender.config import RunConfig
from argextender.eval.legacy_score import read_clusters
from argextender.orchestrator import run_workflow

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "slurm"))
from abc_compare import analyse  # noqa: E402

SC = "F1_single_context"
CLUSTERS = Path(__file__).parent / "fixtures" / "data" / "panres2_filtered_subset_m2_clusters.tsv"
ROUNDS = 4
ARM_SETTINGS: dict[str, dict[str, Any]] = {
    "A-graph": {"profile": "msg", "target_source": "strain-graph", "schedule": "A"},
    "A-scaffold": {"profile": "compat", "target_source": "scaffolds", "schedule": "A"},
    "B3-graph": {"profile": "msg", "target_source": "strain-graph", "schedule": "B", "assemble_every": 3},
    "C": {"profile": "compat", "target_source": "scaffolds", "schedule": "C"},
}


@pytest.fixture(scope="module")
def pilot(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    root = tmp_path_factory.mktemp("abc")
    fixtures = root / "fixtures"
    make_scenario(SC, fixtures)
    from make_fixture import read_fasta

    gene = root / "gene.txt"
    gene.write_text(read_fasta(DB_M2)["pan_27"])
    mp = pytest.MonkeyPatch()
    mp.setenv("FAKE_GENE", str(gene))
    mp.setenv("FAKE_CALLS", str(root / "calls.txt"))
    mp.setenv("FAKE_PICKS", "5,10,15,15")
    prefix = fake_prefix(root / "env")
    runs = root / "runs"
    d = fixtures / SC
    for arm, settings in ARM_SETTINGS.items():
        cfg = RunConfig(
            reads_1=d / "reads_1.fastq",
            reads_2=d / "reads_2.fastq",
            singletons=d / "reads_singleton.fastq",
            targets=DB_M2,
            out_prefix=runs / arm / SC / SC,
            tool_prefix=prefix,
            stop_rule="fixed-rounds",
            max_loop_rounds=ROUNDS - 1,
            **settings,
        )
        run_workflow(cfg)
    mp.undo()
    return {"runs": runs, "fixtures": fixtures}


def run_analysis(pilot: dict[str, Path], **kw: Any) -> tuple[dict[str, list[dict[str, Any]]], list[str]]:
    args: dict[str, Any] = {"scenarios": [SC], "arms": list(ARM_SETTINGS), "seed": "pan_27", "rounds": ROUNDS}
    args.update(kw)
    return analyse(
        kw.pop("runs", pilot["runs"]),
        pilot["fixtures"],
        read_clusters(CLUSTERS),
        **{k: v for k, v in args.items() if k != "runs"},
    )


def test_every_strategy_is_scored_identically(pilot: dict[str, Path]) -> None:
    tables, problems = run_analysis(pilot)
    assert problems == []
    summary = {r["arm"]: r for r in tables["summary"]}
    assert {r["status"] for r in summary.values()} == {"completed"}
    assert summary["A-scaffold"]["settings"] == "reference"
    assert {summary[a]["settings"] for a in ("A-graph", "B3-graph", "C")} == {"identical settings"}
    assert {a: summary[a]["assembly_rounds"] for a in summary} == {
        "A-graph": "1,2,3,4",
        "A-scaffold": "1,2,3,4",
        "B3-graph": "3,4",
        "C": "4",
    }
    # one row per recruitment round and arm, the same columns for every strategy
    rounds: dict[str, list[dict[str, Any]]] = {}
    for r in tables["rounds"]:
        rounds.setdefault(r["arm"], []).append(r)
    assert {a: [r["recruitment_round"] for r in rs] for a, rs in rounds.items()} == {a: [1, 2, 3, 4] for a in summary}
    assert len({tuple(sorted(r)) for r in tables["rounds"]}) == 1
    for arm, rs in rounds.items():
        cum = [r["cumulative_reads"] for r in rs]
        assert cum == sorted(cum) and sum(r["new_reads"] for r in rs) == cum[-1], arm
        assert [r["frontier_max_bp"] for r in rs] == sorted(r["frontier_max_bp"] for r in rs), arm  # monotone
    # C: the pool is never reset, so it holds every read recruited so far
    assert [r["pool_reads"] for r in rounds["C"]] == [r["cumulative_reads"] for r in rounds["C"]]
    # assessments only at scheduled assemblies; C only at its endpoint
    assess = {a: [x["recruitment_round"] for x in tables["assemblies"] if x["arm"] == a] for a in summary}
    assert assess == {"A-graph": [1, 2, 3, 4], "A-scaffold": [1, 2, 3, 4], "B3-graph": [3, 4], "C": [4]}
    assert {"correct_flank_bp", "flank_precision", "incorrect_joins", "context_recall"} <= set(tables["assemblies"][0])
    # the frontier per instance and side, every round
    assert {(f["side"]) for f in tables["frontier"]} == {"up", "down"}
    assert len(tables["frontier"]) == 4 * ROUNDS * 2 * len({f["instance"] for f in tables["frontier"]})  # 2 sides


def test_missing_incomplete_and_mismatched_runs_are_reported(pilot: dict[str, Path], tmp_path: Path) -> None:
    runs = tmp_path / "runs"
    shutil.copytree(pilot["runs"], runs, symlinks=True)
    shutil.rmtree(runs / "C")
    manifest = runs / "B3-graph" / SC / f"{SC}.run_manifest.json"
    m = json.loads(manifest.read_text())
    m["config"]["threads"] = 2
    manifest.write_text(json.dumps(m))
    tables, problems = run_analysis(pilot, runs=runs, rounds=ROUNDS + 1)
    summary = {r["arm"]: r for r in tables["summary"]}
    assert summary["C"]["status"] == "MISSING: no run directory"
    assert summary["B3-graph"]["settings"] == "DIFFERENT: threads"
    assert summary["A-graph"]["status"] == f"INCOMPLETE: {ROUNDS} of {ROUNDS + 1} rounds"
    assert len(problems) == 1 + 1 + 3  # missing C, B3 settings, three incomplete runs


def test_history_compares_a_round_with_the_rounds_after_it(pilot: dict[str, Path]) -> None:
    from abc_compare import analyse_run
    from abc_history import beyond

    prefix = pilot["runs"] / "A-graph" / SC / SC
    res = analyse_run(prefix, pilot["fixtures"] / SC, read_clusters(CLUSTERS), "pan_27")
    out = beyond(res, prefix, at=2)  # the 4-round fake run: round 2 against rounds 3-4
    assert out["rounds"] == 4 and out["best_round_after"] in (3, 4)
    assert {
        "correct_flank_bp_at_2",
        "correct_flank_bp_at_4",
        "frontier_mean_bp_at_2",
        "wall_seconds_rounds_3_4",
    } <= set(out)
    assert out["verdict"].startswith(("no correct-flank gain", "correct flank +"))
    assert beyond(res, prefix, at=4)["verdict"].startswith("not informative")


def test_graph_arms_must_use_the_expected_anchor_rule(pilot: dict[str, Path], tmp_path: Path) -> None:
    runs = tmp_path / "runs"
    shutil.copytree(pilot["runs"], runs, symlinks=True)
    tables, problems = run_analysis(pilot, runs=runs)
    assert problems == [] and {r["arm"]: r["anchor_rule"] for r in tables["summary"]} == {
        "A-graph": "legacy-match",
        "A-scaffold": "",
        "B3-graph": "legacy-match",
        "C": "",
    }
    manifest = runs / "B3-graph" / SC / f"{SC}.run_manifest.json"
    m = json.loads(manifest.read_text())
    del m["config"]["graph_anchor_rule"]  # a run from before the setting existed: the D49 rule
    manifest.write_text(json.dumps(m))
    tables, problems = run_analysis(pilot, runs=runs)
    assert problems == [f"{SC}/B3-graph: graph anchor rule seed-consistent, expected legacy-match"]
    _, problems = run_analysis(pilot, runs=runs, expected_anchor_rule="seed-consistent")
    assert problems == [f"{SC}/A-graph: graph anchor rule legacy-match, expected seed-consistent"]
