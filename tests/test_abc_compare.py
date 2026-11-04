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
import subprocess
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
    "A-graph": {
        "profile": "msg",
        "target_source": "strain-graph",
        "schedule": "A",
    },
    "A-scaffold": {"profile": "compat", "target_source": "scaffolds", "schedule": "A"},
    "B3-graph": {
        "profile": "msg",
        "target_source": "strain-graph",
        "schedule": "B",
        "assemble_every": 3,
    },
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
            bandage_prefix=prefix if settings["target_source"] != "scaffolds" else None,  # the stand-in Bandage
            **settings,
        )
        run_workflow(cfg)
    mp.undo()
    return {"runs": runs, "fixtures": fixtures}


def run_analysis(pilot: dict[str, Path], **kw: Any) -> tuple[dict[str, list[dict[str, Any]]], list[str]]:
    args: dict[str, Any] = {
        "scenarios": [SC],
        "arms": list(ARM_SETTINGS),
        "seed": "pan_27",
        "rounds": ROUNDS,
    }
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
        "A-graph": "bandage-reduce",  # D56 runs record no anchor rule: always Bandage
        "A-scaffold": "",
        "B3-graph": "bandage-reduce",
        "C": "",
    }
    manifest = runs / "B3-graph" / SC / f"{SC}.run_manifest.json"
    m = json.loads(manifest.read_text())
    m["config"]["graph_anchor_rule"] = "legacy-match"  # a KMA-anchored run from before D56
    manifest.write_text(json.dumps(m))
    tables, problems = run_analysis(pilot, runs=runs)
    assert problems == [f"{SC}/B3-graph: graph anchor rule legacy-match, expected bandage-reduce"]
    del m["config"]["graph_anchor_rule"], m["config"]["bandage_filters"]  # a run from before D54: the D49 rule
    manifest.write_text(json.dumps(m))
    _, problems = run_analysis(pilot, runs=runs, expected_anchor_rule="seed-consistent")
    assert problems == [f"{SC}/A-graph: graph anchor rule bandage-reduce, expected seed-consistent"]


# --- the CAMI evaluation (slurm/cami_evaluate.py) on a CAMI-shaped truth built from the F1 fixture ----------------

MINIMAP2 = Path("/hpc/projects/2026/unseenbio/ARGprofiler2-envs/argextender-eval/bin/minimap2")


def cami_truth(fixture: Path, root: Path) -> Path:
    """genomes/, sequences.tsv, annotation/{loci.tsv, panres_vs_genomes.paf.gz}, reads_mapping.tsv.gz."""
    import gzip

    from argextender.eval.truth import load_truth, read_fasta

    t = root / "truth"
    (t / "genomes").mkdir(parents=True)
    (t / "annotation").mkdir()
    (t / "genomes" / "g.fna").write_text((fixture / "reference.fasta").read_text())
    seqs = read_fasta(fixture / "reference.fasta")
    (t / "sequences.tsv").write_text(
        "accession\tgenome_file\tasv\tlength\tgsa_bp\n"
        + "".join(f"{k}\tg.fna\tASV1.0\t{len(v)}\t{len(v)}\n" for k, v in seqs.items())
    )
    truth = load_truth(fixture)
    cols = "locus accession start end strand cluster status target recoverable gsa_up_bp gsa_down_bp"
    cols += " unique_up_bp unique_down_bp"
    lines = [cols.replace(" ", "\t")]
    for i, inst in enumerate(truth.instances):
        lines.append(
            f"L{i + 1}\t{inst.replicon}\t{inst.start}\t{inst.end}\t{inst.strand}\t{inst.gene_cluster or ''}\t"
            f"assigned\t{int(inst.in_database)}\t1\t5000\t5000\t5000\t5000"
        )
    (t / "annotation" / "loci.tsv").write_text("\n".join(lines) + "\n")
    with gzip.open(t / "annotation" / "panres_vs_genomes.paf.gz", "wt") as h:
        h.write("")
    with gzip.open(fixture / "reads_truth.tsv.gz", "rt") as src, gzip.open(t / "reads_mapping.tsv.gz", "wt") as dst:
        dst.write("#anonymous_read_id\tgenome_id\ttax_id\tread_id\n")
        next(src)
        for line in src:
            dst.write(f"{line.split(chr(9))[0]}\tASV1.0\t1\tx\n")
    (root / "x.mapstat.filtered").write_text("## method\tKMA\n# refSequence\treadCount\npan_27\t10\n")
    return t


@pytest.mark.skipif(not MINIMAP2.is_file(), reason="pinned minimap2 (argextender-eval) not installed")
def test_cami_evaluation_end_to_end(pilot: dict[str, Path], tmp_path: Path) -> None:
    import csv

    t = cami_truth(pilot["fixtures"] / SC, tmp_path)
    out = tmp_path / "eval"
    script = Path(__file__).resolve().parents[1] / "slurm" / "cami_evaluate.py"
    args = [
        "--runs",
        str(pilot["runs"]),
        "--sample",
        SC,
        "--truth",
        str(t),
        "--mapstat",
        str(tmp_path / "x.mapstat.filtered"),
    ]
    args += ["--minimap2", str(MINIMAP2), "--threads", "2"]
    # a run with fewer rounds than required is flagged with its stop reason and fails the evaluation
    short = subprocess.run(
        [sys.executable, str(script), *args, "--rounds", "5", "--out", str(tmp_path / "e5")],
        capture_output=True,
        text=True,
    )
    assert short.returncode == 1 and "INCOMPLETE: 4 of 5 rounds, stopped by max_rounds" in short.stdout
    res = subprocess.run(
        [sys.executable, str(script), *args, "--rounds", "4", "--out", str(out)], capture_output=True, text=True
    )
    assert res.returncode == 0, res.stderr[-2000:]
    tab = {
        n: list(csv.DictReader((out / f"{n}.tsv").open(), delimiter="\t")) for n in ("summary", "rounds", "assemblies")
    }
    assert [r["arm"] for r in tab["summary"]] == list(ARM_SETTINGS)
    asm = {a: [r["recruitment_round"] for r in tab["assemblies"] if r["arm"] == a] for a in ARM_SETTINGS}
    assert asm == {
        "A-graph": ["1", "2", "3", "4"],
        "A-scaffold": ["1", "2", "3", "4"],
        "B3-graph": ["3", "4"],
        "C": ["4"],
    }
    from argextender.eval.refreads import CATEGORIES

    for r in tab["rounds"]:
        assert sum(int(r[f"pool_{c}"]) for c in CATEGORIES) == int(r["pool_reads"])
        assert float(r["cumulative_recall_5kb_relative_to_union_of_arms"] or 0) <= 1.0
        if r["cumulative_placement_agrees_with_cami"]:
            assert float(r["cumulative_placement_agrees_with_cami"]) >= 0.95
    # the stand-in assembler writes synthetic flanks around the real gene: every assessed flank is a join
    final = {r["arm"]: r for r in tab["summary"]}
    assert all(int(final[a]["final_incorrect_joins"]) > 0 for a in ARM_SETTINGS)
    assert {final[a]["graph_anchor_rule"] for a in ("A-graph", "B3-graph")} == {"bandage-reduce"}
    for a in ARM_SETTINGS:  # resources and pool growth recorded per strategy
        r = final[a]
        assert r["status"] == "completed (4 rounds)" and int(r["disk_bytes_run"]) > 0 and int(r["pool_reads_max"]) > 0
        assert int(r["final_unique_context_targets"]) + int(r["final_shared_context_targets"]) == int(
            r["final_recoverable_targets"]
        )


@pytest.mark.skipif(not MINIMAP2.is_file(), reason="pinned minimap2 (argextender-eval) not installed")
def test_cami_validation_script_on_a_synthetic_truth(pilot: dict[str, Path], tmp_path: Path) -> None:
    from argextender.eval.truth import read_fasta

    fx = pilot["fixtures"] / SC
    t = cami_truth(fx, tmp_path)
    seqs = read_fasta(fx / "reference.fasta")
    (t / "gsa_intervals.tsv").write_text(
        "gsa_contig\tasv\taccession\tstart\tend\tlength\tmatches_genome\n"
        + "".join(f"{k}_from_1_to_{len(v)}\tASV1.0\t{k}\t1\t{len(v)}\t{len(v)}\t1\n" for k, v in seqs.items())
    )
    script = Path(__file__).resolve().parents[1] / "slurm" / "cami_validate.py"
    out = tmp_path / "val"
    args = ["--truth", str(t), "--reads-1", str(fx / "reads_1.fastq"), "--reads-2", str(fx / "reads_2.fastq")]
    args += ["--minimap2", str(MINIMAP2), "--threads", "2", "--pairs", "300", "--out", str(out)]
    res = subprocess.run([sys.executable, str(script), *args], capture_output=True, text=True)
    assert res.returncode == 0, res.stdout + res.stderr[-2000:]
    summ = (out / "summary.txt").read_text()
    for kind in ("gsa", "exact", "chimera", "subs", "ngap"):
        assert f"('{kind}', 'ok'): 1" in summ, summ
    assert "agreement among placed (mapq > 0, non-human): 1.0000" in summ


def test_targets_follow_the_runs_seeds(pilot: dict[str, Path], tmp_path: Path) -> None:
    """D52: with PanRes clusters, a run's targets are the loci in its own seeds' clusters."""
    from argextender.eval.cami import load_truth

    t = cami_truth(pilot["fixtures"] / SC, tmp_path)
    clusters = read_clusters(CLUSTERS)
    frozen = load_truth(t, ["pan_27"])
    assert [lc.target for lc in frozen.loci] == [True]  # the truth build's label
    other = next(g for g, c in clusters.items() if c != clusters["pan_27"])
    assert [lc.target for lc in load_truth(t, [other], clusters).loci] == [False]  # another cluster: not a target
    assert [lc.target for lc in load_truth(t, ["pan_27", other], clusters).loci] == [True]
