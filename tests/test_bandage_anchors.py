"""Graph anchors by Bandage (`bandage-reduce`, D54): segments with a BLAST hit of a seed.

Command building, filters and settings are tested without Bandage. The anchor calls and the workflow
run the real Bandage 0.9.0 / BLAST+ 2.17.0 from the pinned argextender-bandage environment (skipped if
it is absent; ARGX_BANDAGE_PREFIX overrides its location), with the stand-in KMA and SPAdes.
"""

from __future__ import annotations

import json
import os
import random
import sys
from pathlib import Path
from typing import Any

import pytest
from test_msg_workflow import cfg, env, records, targets_table  # noqa: F401  (env is a fixture)

from argextender.errors import ToolError
from argextender.graph.bandage import NO_HITS, BandageReduce, filter_args
from argextender.orchestrator import resume_workflow, run_workflow

PREFIX = Path(
    os.environ.get(
        "ARGX_BANDAGE_PREFIX", Path(__file__).resolve().parents[2] / "ARGprofiler2-envs" / "argextender-bandage"
    )
)
needs_bandage = pytest.mark.skipif(not (PREFIX / "bin" / "Bandage").is_file(), reason="argextender-bandage absent")
COMP = {"A": "C", "C": "G", "G": "T", "T": "A"}


# --- without Bandage --------------------------------------------------------------------------------


def test_filters_become_bandage_options_in_a_fixed_order() -> None:
    f = {"evalue": 1e-5, "identity": 95, "bitscore": 50.5, "alignment_length": 100.0, "query_coverage": 20}
    assert filter_args(f) == [
        "--ifilter", "95", "--alfilter", "100", "--qcfilter", "20", "--evfilter", "1.000e-05", "--bsfilter", "50.5",
    ]  # fmt: skip
    cmd = BandageReduce("/x/Bandage", filters={"identity": 90}).command(Path("g.gfa"), Path("s.fa"), Path("o.gfa"))
    assert cmd == [
        "/x/Bandage", "reduce", "g.gfa", "o.gfa", "--scope", "aroundblast", "--query", "s.fa", "--distance", "0",
        "--ifilter", "90",
    ]  # fmt: skip


@pytest.mark.parametrize(
    ("kw", "message"),
    [
        ({"bandage_filters": {"identity": 90}}, "bandage-reduce only"),
        ({"graph_anchor_rule": "bandage-reduce", "bandage_filters": {"pident": 90}}, "unknown Bandage filter"),
        ({"graph_anchor_rule": "bandage-reduce", "bandage_filters": {"identity": 101}}, "between 0 and 100"),
        ({"graph_anchor_rule": "bandage-reduce", "bandage_filters": {"evalue": 0}}, "evalue > 0"),
    ],
)
def test_bandage_settings_are_checked(env: dict[str, Any], kw: dict[str, Any], message: str) -> None:  # noqa: F811
    with pytest.raises(ValueError, match=message):
        cfg(env, **kw)


def fake_bandage(tmp: Path, body: str) -> str:
    exe = tmp / "Bandage"
    exe.write_text(f"#!{sys.executable}\nimport sys\n{body}\n")
    exe.chmod(0o755)
    return str(exe)


def test_other_bandage_failures_are_errors(tmp_path: Path) -> None:
    b = BandageReduce(fake_bandage(tmp_path, "print('Bandage error: bad graph'); sys.exit(1)"))
    with pytest.raises(ToolError, match="Bandage failed"):
        b.anchors(tmp_path / "g.gfa", tmp_path / "s.fa", tmp_path)
    # the no-hit message alone is accepted only when Bandage wrote no graph
    b = BandageReduce(fake_bandage(tmp_path, f"print({NO_HITS!r}); sys.exit(-11)"))
    assert b.anchors(tmp_path / "g.gfa", tmp_path / "s.fa", tmp_path) == ([], True)
    assert not (tmp_path / "bandage_run").exists()


# --- real Bandage -----------------------------------------------------------------------------------


@pytest.fixture
def small_graph(tmp_path: Path) -> tuple[Path, Path]:
    """Seed gene_1; segment A holds it exactly, B is a ~91% homolog, C is unrelated (linked to A)."""
    r = random.Random(1)
    rnd = lambda n: "".join(r.choice("ACGT") for _ in range(n))  # noqa: E731
    gene = rnd(900)
    m = random.Random(5)
    homolog = "".join(COMP[c] if m.random() < 0.08 else c for c in gene)
    seeds = tmp_path / "seeds.fasta"
    seeds.write_text(f">gene_1 description\n{gene}\n")
    gfa = tmp_path / "g.gfa"
    gfa.write_text(
        f"S\tA\t{rnd(200) + gene + rnd(200)}\tDP:f:10\nS\tB\t{homolog}\tDP:f:5\nS\tC\t{rnd(600)}\tDP:f:8\n"
        "L\tA\t+\tC\t+\t0M\n"
    )
    return gfa, seeds


@needs_bandage
@pytest.mark.parametrize(
    ("filters", "expected"),
    [
        ({}, ["A", "B"]),  # Bandage defaults: every hit, so the homolog too
        ({"identity": 95}, ["A"]),
        ({"evalue": 1e-50, "alignment_length": 500}, ["A", "B"]),
        ({"query_coverage": 99.9, "identity": 99}, ["A"]),
    ],
)
def test_bandage_anchors_and_filters(
    tmp_path: Path, small_graph: tuple[Path, Path], filters: dict[str, float], expected: list[str]
) -> None:
    gfa, seeds = small_graph
    b = BandageReduce(str(PREFIX / "bin" / "Bandage"), PREFIX / "bin", filters, tmp_path / "tools.log")
    names, no_hits = b.anchors(gfa, seeds, tmp_path)
    assert sorted(names) == expected and not no_hits
    assert not (tmp_path / "bandage_run").exists() and not list(tmp_path.glob("core*"))


@needs_bandage
def test_no_remaining_hit_gives_no_anchors(tmp_path: Path, small_graph: tuple[Path, Path]) -> None:
    gfa, seeds = small_graph
    b = BandageReduce(str(PREFIX / "bin" / "Bandage"), PREFIX / "bin", {"alignment_length": 100000})
    assert b.anchors(gfa, seeds, tmp_path) == ([], True)
    assert not (tmp_path / "bandage_run").exists() and not list(tmp_path.rglob("bandage_temp-*"))


@needs_bandage
def test_bandage_rule_end_to_end(env: dict[str, Any]) -> None:  # noqa: F811
    c = cfg(env, "bandage", graph_anchor_rule="bandage-reduce", bandage_prefix=PREFIX)
    m = run_workflow(c)
    assert m["config"]["graph_anchor_rule"] == "bandage-reduce" and m["target_fallbacks"] == []
    assert m["tools"]["Bandage"]["version"] == "0.9.0" and m["tools"]["blastn"]["version"] == "2.17.0"
    r0 = c.work_dir / "round_000"
    prov = json.loads((r0 / "targets_provenance.json").read_text())
    assert prov["anchor_rule"] == "bandage-reduce" and prov["bandage"]["anchors"] == ["2"]
    assert prov["bandage"]["filters"] == {"identity": 90.0, "alignment_length": 100.0}  # the D55 defaults
    assert prov["bandage"]["command"][-4:] == ["--ifilter", "90", "--alfilter", "100"]
    assert not (r0 / "graph_select.frag.gz").exists()  # no KMA selection on the segments
    # on this graph the same anchor, hence the same targets, as legacy-match
    legacy = cfg(env, "legacy", graph_anchor_rule="legacy-match")
    run_workflow(legacy)
    for rd in sorted(c.work_dir.glob("round_*")):
        other = legacy.work_dir / rd.name / "next_targets.fasta"
        assert (rd / "next_targets.fasta").read_bytes() == other.read_bytes()
    assert records(r0 / "next_targets.fasta")[0] == "seg_2_arg"


@needs_bandage
def test_bandage_rule_without_hit_falls_back(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:  # noqa: F811
    monkeypatch.setenv("FAKE_NO_ARG_GRAPH", "1")
    c = cfg(env, graph_anchor_rule="bandage-reduce", bandage_prefix=PREFIX)
    run_workflow(c)
    assert {r["fallback_reason"] for r in targets_table(c.out_prefix)} == {"no recruitment anchor in the graph"}
    prov = json.loads((c.work_dir / "round_000" / "targets_provenance.json").read_text())
    assert prov["bandage"]["no_blast_hit"] is True


@needs_bandage
def test_bandage_run_resumes_identically(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:  # noqa: F811
    kw = {"graph_anchor_rule": "bandage-reduce", "bandage_prefix": PREFIX, "bandage_filters": {"identity": 95}}
    whole = cfg(env, "whole", **kw)
    run_workflow(whole)
    monkeypatch.setenv("FAKE_FAIL_ROUND", "2")
    broken = cfg(env, "broken", **kw)
    with pytest.raises(ToolError):
        run_workflow(broken)
    monkeypatch.delenv("FAKE_FAIL_ROUND")
    resume_workflow(broken.work_dir)
    for rd in sorted(whole.work_dir.glob("round_*")):
        resumed = broken.work_dir / rd.name / "next_targets.fasta"
        assert (rd / "next_targets.fasta").read_bytes() == resumed.read_bytes()


@needs_bandage
def test_tuning_search_equals_bandage(tmp_path: Path, small_graph: tuple[Path, Path]) -> None:
    """slurm/bandage_tune.py's own BLAST search gives Bandage's anchors, unfiltered and with filters."""
    import importlib.util

    from argextender.graph.gfa import parse_gfa

    spec = importlib.util.spec_from_file_location(
        "bandage_tune", Path(__file__).parents[1] / "slurm" / "bandage_tune.py"
    )
    assert spec is not None and spec.loader is not None
    tune = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tune)
    gfa, seeds = small_graph
    segs = tmp_path / "segments.fasta"
    segs.write_text("".join(f">{k}\n{s.sequence}\n" for k, s in parse_gfa(gfa).segments.items()))
    hits = tune.blast(PREFIX / "bin", segs, seeds, tmp_path, 1)
    assert {h["segment"] for h in hits} == {"A", "B"} and not list(tmp_path.glob("segments_db.*"))
    for filters in ({}, {"identity": 90}, {"identity": 95}, {"alignment_length": 898}):
        names, _ = BandageReduce(str(PREFIX / "bin" / "Bandage"), PREFIX / "bin", dict(filters)).anchors(
            gfa, seeds, tmp_path
        )
        ours = tune.kept(hits, filters.get("identity", 0), filters.get("alignment_length", 0))
        assert set(names) == ours, filters


def test_bandage_reduce_with_the_tuned_filters_is_the_default(env: dict[str, Any]) -> None:  # noqa: F811
    """D55: graph runs anchor by Bandage with identity >= 90% and alignment >= 100 bp unless told otherwise."""
    from argextender.config import RunConfig

    c = cfg(env)
    d = RunConfig(**{k: v for k, v in c.model_dump().items() if k not in ("graph_anchor_rule", "bandage_filters")})
    assert d.graph_anchor_rule == "bandage-reduce" and d.bandage_filters is None and d.uses_bandage
    assert d.bandage_filter_values == {"identity": 90.0, "alignment_length": 100.0}
    nofilter = cfg(env, graph_anchor_rule="bandage-reduce", bandage_filters={})
    assert nofilter.bandage_filter_values == {}
    # scaffold targets (compat) need no Bandage although the default rule is bandage-reduce
    compat = RunConfig(**{**d.model_dump(), "profile": "compat", "target_source": "scaffolds"})
    assert compat.graph_anchor_rule == "bandage-reduce" and not compat.uses_bandage


def test_cli_bandage_filter_options(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:  # noqa: F811
    """No filter option: the defaults; any filter option: only those; --bandage-no-filters: none."""
    from click.testing import CliRunner

    import argextender.orchestrator as orch
    from argextender.cli import cli

    seen: list[Any] = []
    monkeypatch.setattr(orch, "run_workflow", lambda c, argv=None: seen.append(c) or {"rounds": 1, "stopped_by": "x"})
    fx = env["fx"]
    base = ["run", "--reads-1", str(fx["read_1"]), "--reads-2", str(fx["read_2"]), "--targets", str(fx["db"])]
    base += ["--profile", "msg", "--target-source", "strain-graph", "--tool-prefix", str(env["prefix"])]
    for extra, expected in (
        ([], {"identity": 90.0, "alignment_length": 100.0}),
        (["--bandage-min-identity", "95"], {"identity": 95.0}),
        (["--bandage-no-filters"], {}),
    ):
        r = CliRunner().invoke(cli, [*base, *extra, "--out-prefix", str(env["tmp"] / f"cli{len(seen)}" / "fx")])
        assert r.exit_code == 0, r.output
        assert seen[-1].graph_anchor_rule == "bandage-reduce" and seen[-1].bandage_filter_values == expected
    r = CliRunner().invoke(cli, [*base, "--bandage-no-filters", "--bandage-min-identity", "95", "--out-prefix", "x"])
    assert r.exit_code != 0 and "cannot be combined" in r.output
