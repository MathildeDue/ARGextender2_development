"""The graph-target mode (profile msg) end to end with stand-in KMA, SPAdes and Bandage.

The fake SPAdes writes scaffolds, a strain graph and a final graph: an ARG
segment (flank + gene + flank) with one neighbour on each side (87 bp
overlaps), or variants without the strain graph or without the gene. The
fake KMA answers recruitment from the round number and selection like
targetAsm.pl's KMA. The fake Bandage (`reduce`) reports the segments holding a
whole seed (either strand) and, like Bandage 0.9.0, crashes with its no-hit
message when none does; fake blastn/makeblastdb only report their versions.
The real Bandage is used in test_bandage_anchors.
"""

from __future__ import annotations

import csv
import gzip
import json
import sys
from pathlib import Path
from typing import Any

import pytest

from argextender.config import RunConfig
from argextender.errors import ToolError
from argextender.orchestrator import resume_workflow, run_workflow

FAKE_KMA = r"""
import gzip, os, re, sys
args = sys.argv[1:]
if args == ["-v"]:
    print("KMA-1.6.18"); sys.exit(0)
with open(os.environ["FAKE_CALLS"], "a") as log:
    log.write(" ".join(args) + "\n")
if args[:1] == ["index"]:
    sys.exit(0)
out = args[args.index("-o") + 1]
inputs = args[args.index("-i") + 1 : args.index("-o")]
gene = open(os.environ["FAKE_GENE"]).read()
comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
def records(path):
    name, seq = None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name: yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line)
    if name: yield name, "".join(seq)
if "-sam" in args:
    print("@HD\tVN:1.6\n@SQ\tSN:pan_27\tLN:%d" % len(gene))
    for name, seq in records(inputs[0]):
        for s in (seq, rc(seq)):
            i = s.find(gene)
            if i >= 0:
                tail = len(s) - i - len(gene)
                cigar = (f"{i}S" if i else "") + f"{len(gene)}=" + (f"{tail}S" if tail else "")
                print(f"{name}\t0\tpan_27\t1\t255\t{cigar}\t*\t0\t0\t{s}\t*")
                break
    sys.exit(0)
if "-mem_mode" in args:
    rnd = int(re.search(r"round_(\d+)", out).group(1))
    if os.environ.get("FAKE_FAIL_ROUND") == str(rnd):
        sys.exit(9)
    picks = [int(x) for x in os.environ["FAKE_PICKS"].split(",")]
    k = picks[min(rnd, len(picks) - 1)]
    names = []
    with open(inputs[0]) as fq:
        for i, line in enumerate(fq):
            if i % 4 == 0 and len(names) < k:
                names.append(line[1:].split()[0])
    with gzip.open(out + ".frag.gz", "wt") as f:
        for name in names:
            f.write(f"ACGT\t1\t100\t0\t100\ttarget\t{name}\n")
    with open(out + ".mapstat", "w") as f:
        f.write("## method\tKMA\n# refSequence\n" + "\t".join(["target"] + ["0"] * 12 + [str(k), "0"]) + "\n")
    sys.exit(0)
recs = list(records(inputs[0]))
if "graph_segments" in inputs[0]:  # graph segments: like KMA, only those holding the gene
    recs = [(n, s) for n, s in recs if gene in s or gene in rc(s)]
else:  # scaffold selection: the first scaffold
    recs = recs[:1]
for suffix in (".frag.gz", ".frag_raw.gz"):
    with gzip.open(out + suffix, "wt") as f:
        for name, seq in recs:
            f.write(f"{seq}\t1\t100\t0\t{len(seq)}\tpan_27\t{name}\n")
"""

FAKE_SPADES = r"""
import os, sys
args = sys.argv[1:]
if args == ["--version"]:
    print("SPAdes genome assembler v3.15.5"); sys.exit(0)
out = args[args.index("-o") + 1]
os.makedirs(out, exist_ok=True)
gene = open(os.environ["FAKE_GENE"]).read()
left, right = "ACGTTGCA" * 40, "TTGACCAG" * 40
if os.environ.get("FAKE_NO_ARG_GRAPH") == "1":
    gene = "GGGAAACCC" * 100
arg = left[-100:] + gene + right[:100]
for fasta in ("scaffolds.fasta", "contigs.fasta"):  # SPAdes writes both (equal here: nothing scaffolded)
    with open(os.path.join(out, fasta), "w") as f:
        f.write(f">NODE_1_length_{len(left + gene + right)}_cov_10.0\n{left + gene + right}\n")
graph = (f"S\t2\t{arg}\tDP:f:20.0\tKC:i:1000\nS\t1\t{left}\tDP:f:10.0\nS\t3\t{right}\tDP:f:10.0\n"
         "L\t1\t+\t2\t+\t87M\nL\t2\t+\t3\t+\t87M\n")
if os.environ.get("FAKE_GRAPH") == "multi":
    # ARG -- {4 | 5} -- 6 -- 7 (outermost flank, 3 links away), plus a disconnected pair 8 -- 9
    s = lambda n, k: "".join("ACGT"[(i * k + i // 7) % 4] for i in range(n))
    graph += (f"S\t4\t{s(150, 5)}\tDP:f:9.0\nS\t5\t{s(150, 7)}\tDP:f:11.0\nS\t6\t{s(500, 11)}\tDP:f:10.0\n"
              f"S\t7\t{s(700, 13)}\tDP:f:10.0\nS\t8\t{s(300, 17)}\tDP:f:4.0\nS\t9\t{s(200, 19)}\tDP:f:4.0\n"
              "L\t3\t+\t4\t+\t87M\nL\t3\t+\t5\t+\t87M\nL\t4\t+\t6\t+\t87M\nL\t5\t+\t6\t+\t87M\n"
              "L\t6\t+\t7\t-\t87M\nL\t8\t+\t9\t+\t87M\n")
with open(os.path.join(out, "assembly_graph_with_scaffolds.gfa"), "w") as f:
    f.write(graph.replace("S\t2\t", "S\t20\t").replace("\t2\t", "\t20\t"))
if os.environ.get("FAKE_NO_STRAIN") != "1":
    with open(os.path.join(out, "strain_graph.gfa"), "w") as f:
        f.write(graph)
"""


FAKE_BANDAGE = r"""
import os, sys
args = sys.argv[1:]
if args == ["--version"]:
    print("Version: 0.9.0"); sys.exit(0)
with open(os.environ["FAKE_CALLS"], "a") as log:
    log.write("Bandage " + " ".join(args) + "\n")
assert args[0] == "reduce" and args[args.index("--scope") + 1] == "aroundblast"
graph, out, query = args[1], args[2], args[args.index("--query") + 1]
comp = str.maketrans("ACGT", "TGCA")
seeds = "".join("\n" if l.startswith(">") else l.strip() for l in open(query)).split()
segs = [l.rstrip("\n").split("\t") for l in open(graph) if l.startswith("S\t")]
hits = [f for f in segs if any(x in f[2] or x.translate(comp)[::-1] in f[2] for x in seeds)]
if not hits:
    print("To draw the graph around BLAST hits, you must first conduct a BLAST search."); sys.exit(139)
with open(out, "w") as f:
    f.write("".join("\t".join(h) + "\n" for h in hits))
"""
FAKE_BLAST = r"""
import sys
print(sys.argv[0].rsplit("/", 1)[-1] + ": 2.17.0+")
"""


def fake_prefix(root: Path) -> Path:
    bin_dir = root / "bin"
    bin_dir.mkdir(parents=True)
    tools = (("kma", FAKE_KMA), ("spades.py", FAKE_SPADES), ("Bandage", FAKE_BANDAGE))
    for name, body in (*tools, ("blastn", FAKE_BLAST), ("makeblastdb", FAKE_BLAST)):
        exe = bin_dir / name
        exe.write_text(f"#!{sys.executable}\n{body}")
        exe.chmod(0o755)
    return root


@pytest.fixture
def env(tmp_path: Path, fixture1: dict[str, Path], monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    from make_fixture import read_fasta

    gene = tmp_path / "gene.txt"
    gene.write_text(read_fasta(fixture1["db"])["pan_27"])
    monkeypatch.setenv("FAKE_GENE", str(gene))
    monkeypatch.setenv("FAKE_CALLS", str(tmp_path / "calls.txt"))
    monkeypatch.setenv("FAKE_PICKS", "5,10,15,15")
    return {"tmp": tmp_path, "prefix": fake_prefix(tmp_path / "env"), "fx": fixture1}


def cfg(e: dict[str, Any], name: str = "run", **kw: Any) -> RunConfig:
    fx = e["fx"]
    base: dict[str, Any] = {
        "reads_1": fx["read_1"],
        "reads_2": fx["read_2"],
        "singletons": fx["singletons"],
        "targets": fx["db"],
        "out_prefix": e["tmp"] / name / "fx",
        "tool_prefix": e["prefix"],
        "profile": "msg",
        "target_source": "strain-graph",
        "bandage_prefix": e["prefix"],  # the stand-in Bandage; the real one: test_bandage_anchors
    }
    return RunConfig(**{**base, **kw})


def targets_table(prefix: Path) -> list[dict[str, str]]:
    return list(csv.DictReader(Path(f"{prefix}.targets.tsv").open(), delimiter="\t"))


def records(path: Path) -> list[str]:
    return [line[1:] for line in path.read_text().splitlines() if line.startswith(">")]


def test_strain_graph_targets_are_the_anchored_component(env: dict[str, Any]) -> None:
    c = cfg(env)
    m = run_workflow(c)
    assert m["target_source"] == "strain-graph" and m["profile"] == "msg" and m["target_fallbacks"] == []
    assert m["tools"]["Bandage"]["version"] == "0.9.0" and m["config"]["bandage_filters"] is None
    r0 = c.work_dir / "round_000"
    assert records(r0 / "next_targets.fasta") == ["seg_2_arg", "seg_1_component", "seg_3_component"]
    # the next round recruits against exactly these segments, unchanged
    assert (c.work_dir / "round_001" / "target.fasta").read_bytes() == (r0 / "next_targets.fasta").read_bytes()
    prov = json.loads((r0 / "targets_provenance.json").read_text())
    assert (
        prov["source"] == "strain-graph"
        and prov["graph"].endswith("strain_graph.gfa")
        and len(prov["graph_sha256"]) == 64
        and prov["selection"].startswith("networkx ")
    )
    assert prov["bandage"]["anchors"] == ["2"] and prov["bandage"]["filters"] == {
        "identity": 90.0,
        "alignment_length": 100.0,
    }
    assert prov["bandage"]["command"][-4:] == ["--ifilter", "90", "--alfilter", "100"]
    assert [(lk["a"], lk["a_orient"], lk["b"], lk["b_orient"], lk["overlap"]) for lk in prov["links"]] == [
        ("1", "+", "2", "+", 87),
        ("2", "+", "3", "+", 87),
    ]
    assert prov["branching_ends"] == {"2": {"left": 1, "right": 1}} and not prov["ambiguous"]
    assert not (r0 / "graph_segments.fasta").exists() and not (r0 / "graph_select.frag.gz").exists()
    rows = targets_table(c.out_prefix)
    assert {r["source"] for r in rows} == {"strain-graph"} and rows[0]["arg_segments"] == "1"
    assert rows[0]["neighbour_segments"] == "2" and rows[0]["fallback_reason"] == ""
    assert "policy" not in rows[0] and "candidate_only_segments" not in rows[0]
    # no KMA call on the graph: Bandage alone finds the anchors
    calls = (env["tmp"] / "calls.txt").read_text().splitlines()
    assert not any("graph_s" in x for x in calls) and sum(x.startswith("Bandage reduce") for x in calls) == m["rounds"]
    # the four outputs still come from the legacy scaffold selection (D39)
    final = Path(m["outputs"][".fasta"]["path"]).read_text()
    assert final.startswith(">NODE_1_length_") and m["outputs_from_round"] == m["rounds"] - 1


def test_final_graph_source_reads_the_final_graph(env: dict[str, Any]) -> None:
    c = cfg(env, target_source="final-graph")
    run_workflow(c)
    r0 = c.work_dir / "round_000"
    assert records(r0 / "next_targets.fasta")[0] == "seg_20_arg"
    assert json.loads((r0 / "targets_provenance.json").read_text())["graph"].endswith(
        "assembly_graph_with_scaffolds.gfa"
    )


def test_missing_strain_graph_falls_back_to_scaffolds(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("FAKE_NO_STRAIN", "1")
    c = cfg(env)
    m = run_workflow(c)
    rows = targets_table(c.out_prefix)
    assert {r["source"] for r in rows} == {"scaffolds (fallback)"}
    assert all("strain_graph.gfa missing" in r["fallback_reason"] for r in rows)
    assert len(m["target_fallbacks"]) == m["rounds"]
    r0 = c.work_dir / "round_000"
    assert (r0 / "next_targets.fasta").read_bytes() == (r0 / "selected.fasta").read_bytes()


def test_graph_without_anchor_falls_back(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("FAKE_NO_ARG_GRAPH", "1")
    c = cfg(env)
    run_workflow(c)
    assert {r["fallback_reason"] for r in targets_table(c.out_prefix)} == {"no recruitment anchor in the graph"}
    prov = json.loads((c.work_dir / "round_000" / "targets_provenance.json").read_text())
    assert prov["bandage"]["no_blast_hit"] is True and prov["source"] == "scaffolds (fallback)"


def test_scaffold_control_is_unchanged(env: dict[str, Any]) -> None:
    c = cfg(env, profile="compat", target_source="scaffolds")
    m = run_workflow(c)
    assert {r["source"] for r in targets_table(c.out_prefix)} == {"scaffolds"} and m["target_source"] == "scaffolds"
    for rd in sorted(c.work_dir.glob("round_*")):
        assert (rd / "next_targets.fasta").read_bytes() == (rd / "selected.fasta").read_bytes()
    calls = (env["tmp"] / "calls.txt").read_text()
    assert "Bandage" not in calls and "graph_s" not in calls  # no graph step in the control


@pytest.mark.parametrize(("profile", "source"), [("compat", "strain-graph"), ("msg", "scaffolds")])
def test_profile_and_target_source_must_match(env: dict[str, Any], profile: str, source: str) -> None:
    with pytest.raises(ValueError, match="profile"):
        cfg(env, profile=profile, target_source=source)


def test_graph_mode_resumes_to_identical_outputs(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    whole = cfg(env, "whole")
    run_workflow(whole)
    monkeypatch.setenv("FAKE_FAIL_ROUND", "2")
    broken = cfg(env, "resumed")
    with pytest.raises(ToolError):
        run_workflow(broken)
    monkeypatch.delenv("FAKE_FAIL_ROUND")
    resume_workflow(broken.work_dir)
    for suffix in (".fasta", ".gfa", ".targets.tsv", ".arg_hits.tsv"):
        assert Path(f"{whole.out_prefix}{suffix}").read_bytes() == Path(f"{broken.out_prefix}{suffix}").read_bytes()
    a = gzip.decompress(Path(f"{whole.out_prefix}.reads_history.tsv.gz").read_bytes())
    b = gzip.decompress(Path(f"{broken.out_prefix}.reads_history.tsv.gz").read_bytes())
    assert a == b


def test_whole_components_reach_the_outermost_flank(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    """Several links between the ARG and the outermost flank: the whole component is targeted."""
    monkeypatch.setenv("FAKE_GRAPH", "multi")
    c = cfg(env)
    m = run_workflow(c)
    assert records(c.work_dir / "round_000" / "next_targets.fasta") == [
        "seg_2_arg",
        "seg_1_component",
        "seg_3_component",
        "seg_4_component",
        "seg_5_component",
        "seg_6_component",
        "seg_7_component",
    ]
    t = targets_table(c.out_prefix)[0]
    assert (t["max_link_distance"], t["excluded_components"], t["excluded_segments"], t["excluded_bp"]) == (
        "4",
        "1",
        "2",
        "500",
    )
    assert t["branching_segments"] == "2" and t["arg_components"] == "1"
    prov = json.loads((c.work_dir / "round_000" / "targets_provenance.json").read_text())
    assert prov["link_distance"]["7"] == 4 and prov["excluded"] == {"components": 1, "segments": 2, "bp": 500}
    assert len(prov["links"]) == 7  # the whole component, all links kept
    rows = targets_table(c.out_prefix)
    assert rows[0]["growth_ratio"] == "" and all(r["growth_ratio"] for r in rows[1:])
    # the four outputs are unaffected by the targets (legacy scaffold selection, D39)
    assert Path(m["outputs"][".fasta"]["path"]).read_text().startswith(">NODE_1_length_")


def test_graph_targets_need_bandage(env: dict[str, Any]) -> None:
    from argextender.errors import ToolNotFoundError

    c = cfg(env, bandage_prefix=env["tmp"])  # no bin/Bandage there
    with pytest.raises(ToolNotFoundError, match="--bandage-prefix"):
        run_workflow(c)


def test_checkpoints_from_before_d56(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    """A checkpoint with the retired graph settings resumes if they match D56, and is refused otherwise."""
    from argextender.errors import InputError

    monkeypatch.setenv("FAKE_FAIL_ROUND", "2")
    broken = cfg(env, "old")
    with pytest.raises(ToolError):
        run_workflow(broken)
    monkeypatch.delenv("FAKE_FAIL_ROUND")
    ck = broken.work_dir / "checkpoint.json"
    state = json.loads(ck.read_text())
    retired = {"graph_policy": "component", "graph_depth": 1, "graph_min_length": 0}
    ck.write_text(json.dumps({**state, "config": {**state["config"], **retired, "graph_anchor_rule": "legacy-match"}}))
    with pytest.raises(InputError, match="graph_anchor_rule='legacy-match'"):
        resume_workflow(broken.work_dir)
    ck.write_text(
        json.dumps({**state, "config": {**state["config"], **retired, "graph_anchor_rule": "bandage-reduce"}})
    )
    m = resume_workflow(broken.work_dir)
    assert "graph_policy" not in m["config"] and m["target_fallbacks"] == [] and m["rounds"] > 2
