"""M3 features: arg_hits.tsv, seeds from the unfiltered mapstat (D2, D52) with D34 annotation, checkpoint/resume, CLI.

Workflow tests use stand-in KMA and SPAdes executables. Here the fake KMA
chooses what to recruit from the round number in its output path, so a
resumed run sees exactly the same tool behaviour as an uninterrupted one; it
can be made to fail in a given round (FAKE_FAIL_ROUND) to simulate a kill.
"""

from __future__ import annotations

import csv
import gzip
import json
import random
import sys
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner

from argextender.arg_hits import find_arg_hits
from argextender.cli import cli
from argextender.config import RunConfig
from argextender.errors import ConfigError, InputError, ToolError
from argextender.orchestrator import resume_workflow, run_workflow
from argextender.targets import detected_references, select_seeds

COMP = str.maketrans("ACGT", "TGCA")


def rnd(n: int, seed: int) -> str:
    return "".join(random.Random(seed).choices("ACGT", k=n))


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


# --- arg_hits.tsv ----------------------------------------------------------------------

GENE = rnd(900, 1)


def mutate(seq: str, every: int, block: int = 1) -> str:
    """Substitute `block` consecutive bases every `every` bases (identity 1 - block/every)."""
    return "".join(("C" if c == "A" else "A") if i % every < block else c for i, c in enumerate(seq))


def test_arg_hit_classes_and_flanks() -> None:
    contigs = [
        ("complete", rnd(300, 2) + GENE + rnd(500, 3)),
        ("reverse", revcomp(rnd(300, 2) + GENE + rnd(500, 3))),
        ("truncated", GENE[450:] + rnd(400, 4)),  # contig starts inside the gene
        ("internal", rnd(200, 5) + GENE[200:600] + rnd(200, 6)),  # gene part inside the contig
        ("divergent", rnd(100, 7) + mutate(GENE, 25, 3) + rnd(100, 8)),  # 88% identity, exact 22-mers between
        ("nothing", rnd(1500, 9)),
    ]
    hits = {h.contig: h for h in find_arg_hits(contigs, [("pan_1 description", GENE)])}
    # the 88%-identity copy is below the candidate criterion (>= 90% over >= 100 bp) and not reported
    assert set(hits) == {"complete", "reverse", "truncated", "internal"}
    c = hits["complete"]
    assert (c.hit_class, c.seed, c.strand, c.upstream_flank_bp, c.downstream_flank_bp) == (
        "complete",
        "pan_1",
        "+",
        300,
        500,
    )
    assert (c.seed_start, c.seed_end, c.contig_start, c.contig_end, c.identity, c.seed_coverage) == (
        1,
        900,
        301,
        1200,
        1.0,
        1.0,
    )
    r = hits["reverse"]
    assert (r.hit_class, r.strand, r.upstream_flank_bp, r.downstream_flank_bp) == ("complete", "-", 300, 500)
    t = hits["truncated"]
    assert (t.hit_class, t.truncated_5p, t.truncated_3p, t.upstream_flank_bp) == ("partial-truncated", True, False, 0)
    assert hits["internal"].hit_class == "partial-internal" and not hits["internal"].truncated_5p
    near = find_arg_hits([("near", rnd(100, 7) + mutate(GENE, 25, 2) + rnd(100, 8))], [("pan_1", GENE)])
    # ~92% identity (over the seeded stretch): reported
    assert [h.hit_class for h in near] == ["complete"] and 0.90 <= near[0].identity < 0.93
    assert all(h.best_for_contig for h in hits.values())


def test_best_hit_per_contig_among_alleles() -> None:
    allele = mutate(GENE, 50)  # 98% identical allele
    hits = find_arg_hits([("c", rnd(100, 2) + GENE + rnd(100, 3))], [("pan_1", GENE), ("pan_2", allele)])
    assert {(h.seed, h.best_for_contig) for h in hits} == {("pan_1", True), ("pan_2", False)}


# --- seeds from the unfiltered mapstat (D2, D52) ------------------------------------------

KMA_COLUMNS = (
    "refSequence readCount fragmentCount mapScoreSum refCoveredPositions refConsensusSum bpTotal depthVariance "
    "nucHighDepthVariance depthMax snpSum insertSum deletionSum readCountAln fragmentCountAln"
).split()
# an unfiltered KMA mapstat (the 15 KMA columns); pan_5 has weak support and is still a seed
MAPSTAT = (
    "## method\tKMA\n## version\t1.4.9\n## database\tpanres\n## command\tkma -ipe r1 r2 -t_db panres -ef -1t1\n"
    "# " + "\t".join(KMA_COLUMNS) + "\n"
    "pan_27\t200\t100\t30000\t876\t870\t30000\t1.0\t0\t40\t60\t0\t0\t198\t99\n"
    "pan_5\t3\t2\t200\t300\t240\t450\t0.1\t300\t2\t40\t5\t5\t3\t2\n"
)
# the filter's output adds derived columns: it is refused
MAPSTAT_FILTERED = (
    "## method\tKMA\n# " + "\t".join(KMA_COLUMNS) + "\tlength\tmeanDepthCovered\tpropCovered\n"
    "pan_27\t200\t100\t30000\t876\t870\t30000\t1.0\t0\t40\t60\t0\t0\t198\t99\t876\t34.2\t1\n"
)


def test_detected_references_and_seed_selection(tmp_path: Path, fixture1: dict[str, Path]) -> None:
    ms = tmp_path / "s.mapstat"
    ms.write_text(MAPSTAT)
    assert detected_references(ms) == ["pan_27", "pan_5"]  # every listed gene, no threshold
    seeds = select_seeds(["pan_27", "pan_5"], fixture1["db"])
    assert [h for h, _ in seeds] == ["pan_27", "pan_5"] and len(seeds[0][1]) == 876
    with pytest.raises(InputError, match="1 detected reference.*pan_99999"):
        select_seeds(["pan_27", "pan_99999"], fixture1["db"])
    empty = tmp_path / "empty.mapstat"
    empty.write_text("## method\tKMA\n# refSequence\treadCount\n")
    assert detected_references(empty) == []


def test_filtered_mapstat_is_refused(tmp_path: Path) -> None:
    ms = tmp_path / "s.mapstat"  # recognised by its columns, whatever the file name
    ms.write_text(MAPSTAT_FILTERED)
    with pytest.raises(InputError, match="filtered mapstat.*meanDepthCovered, propCovered.*unfiltered"):
        detected_references(ms)


def test_seed_statistics_use_the_upstream_formulas(tmp_path: Path, fixture1: dict[str, Path]) -> None:
    from argextender.targets import seed_statistics

    ms = tmp_path / "s.mapstat"
    ms.write_text(MAPSTAT)
    stats = {r["seed"]: r for r in seed_statistics(ms, select_seeds(["pan_27", "pan_5"], fixture1["db"]))}
    a = stats["pan_27"]
    assert (a["length"], a["readCount"], a["readCountAln"]) == (876, "200", "198")
    assert a["coverage"] == 1.0 and a["readRefIdentity"] == round((30000 - 60) / 30000, 4)
    assert a["consensusIdentity"] == round(870 / 876, 4) and a["meanDepth"] == round(30000 / 876, 4)
    assert a["spuriousCovRatio"] == 0.0
    b = stats["pan_5"]  # weak upstream support is recorded, not acted on
    assert b["coverage"] == round(300 / len(dict(select_seeds(["pan_5"], fixture1["db"]))["pan_5"]), 4)
    assert b["readRefIdentity"] == round((450 - 50) / 450, 4) and b["spuriousCovRatio"] == 1.0


def test_seed_matching_by_full_header_or_first_token(tmp_path: Path) -> None:
    fa = tmp_path / "db.fasta"
    fa.write_text(">pan_1 some description\nACGT\n>pan_2\nGGCC\n")
    assert select_seeds(["pan_1 some description", "pan_2"], fa) == [
        ("pan_1 some description", "ACGT"),
        ("pan_2", "GGCC"),
    ]
    assert select_seeds(["pan_1"], fa) == [("pan_1 some description", "ACGT")]


# --- workflow with stand-in tools ---------------------------------------------------------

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
if "-mem_mode" in args:
    rnd = int(re.search(r"round_(\d+)", out).group(1))
    if os.environ.get("FAKE_FAIL_ROUND") == str(rnd):
        print("fake kma: simulated kill", file=sys.stderr); sys.exit(9)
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
else:
    with open(inputs[0]) as fa:
        name = fa.readline()[1:].split()[0]
        seq = fa.readline().strip()
    template = "annotated" if "annotation" in out else "pan_27"
    for suffix in (".frag.gz", ".frag_raw.gz"):
        with gzip.open(out + suffix, "wt") as f:
            f.write(f"{seq}\t1\t100\t0\t{len(seq)}\t{template}\t{name}\n")
"""

FAKE_SPADES = r"""
import os, sys
args = sys.argv[1:]
if args == ["--version"]:
    print("SPAdes genome assembler v3.15.5"); sys.exit(0)
out = args[args.index("-o") + 1]
os.makedirs(out, exist_ok=True)
n = sum(1 for _ in open(args[args.index("-1") + 1])) // 4
gene = open(os.environ["FAKE_GENE"]).read()
seq = "ACGTTGCA" * (20 + n) + gene + "TTGACCAG" * (20 + n)
with open(os.path.join(out, "scaffolds.fasta"), "w") as f:
    f.write(f">NODE_1_length_{len(seq)}_cov_10.000000\n{seq}\n")
with open(os.path.join(out, "assembly_graph_with_scaffolds.gfa"), "w") as f:
    f.write(f"S\t1\t{seq}\n")
"""


def fake_prefix(root: Path, kma: str = FAKE_KMA) -> Path:
    bin_dir = root / "bin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    for name, body in (("kma", kma), ("spades.py", FAKE_SPADES)):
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
        "graph_anchor_rule": "legacy-match",  # graph runs here use the stand-in KMA selection
    }
    return RunConfig(**{**base, **kw})


def outputs(prefix: Path) -> dict[str, Any]:
    """Everything a run produces, minus timing and run-specific paths."""
    out: dict[str, Any] = {}
    for s in (".fasta", ".gfa", ".frag.gz", ".frag_raw.gz", ".arg_hits.tsv"):
        data = Path(f"{prefix}{s}").read_bytes()
        out[s] = gzip.decompress(data) if s.endswith(".gz") and data else data
    rows = list(csv.DictReader(Path(f"{prefix}.rounds.tsv").open(), delimiter="\t"))
    out["rounds"] = [{k: v for k, v in r.items() if k != "seconds"} for r in rows]
    out["history"] = gzip.decompress(Path(f"{prefix}.reads_history.tsv.gz").read_bytes())
    m = json.loads(Path(f"{prefix}.run_manifest.json").read_text())
    out["manifest"] = {k: m[k] for k in ("rounds", "loop_rounds", "stopped_by", "outputs_from_round")}
    return out


def test_arg_hits_written_for_final_contigs(env: dict[str, Any]) -> None:
    m = run_workflow(cfg(env))
    rows = list(csv.DictReader(Path(m["arg_hits"]["file"]).open(), delimiter="\t"))
    best = [r for r in rows if r["best_for_contig"] == "1"]
    assert len(best) == 1 and best[0]["seed"] == "pan_27" and best[0]["class"] == "complete"
    assert int(best[0]["upstream_flank_bp"]) > 0 and m["arg_hits"]["rows"] == len(rows)


def test_seeds_from_the_unfiltered_mapstat_with_d34_annotation(env: dict[str, Any]) -> None:
    ms = env["tmp"] / "s.mapstat"
    ms.write_text(MAPSTAT)
    m = run_workflow(cfg(env, targets=None, mapstat=ms, panres=env["fx"]["db"]))
    assert m["inputs"]["seeds"] == ["pan_27", "pan_5"]
    # the upstream screening and every seed's upstream statistics are recorded
    assert m["inputs"]["seed_source"]["version"] == "1.4.9" and "-t_db panres" in m["inputs"]["seed_source"]["command"]
    table = Path(f"{m['config']['out_prefix']}.seeds.tsv").read_text().splitlines()
    assert table[0].split("\t")[:3] == ["seed", "length", "readCount"]
    assert [x.split("\t")[0] for x in table[1:]] == ["pan_27", "pan_5"]
    seeds = Path(m["work_dir"]) / "seeds.fasta"
    assert seeds.read_text().count(">") == 2
    assert m["frag_annotation"] == str(env["fx"]["db"])
    frag = gzip.decompress(Path(m["outputs"][".frag.gz"]["path"]).read_bytes()).decode()
    assert "\tannotated\t" in frag  # the final .frag comes from the annotation run against complete PanRes
    calls = (env["tmp"] / "calls.txt").read_text().splitlines()
    assert any("annotation" in c and c.startswith("index") for c in calls)


def test_nothing_detected_writes_empty_outputs_without_running(env: dict[str, Any]) -> None:
    ms = env["tmp"] / "empty.mapstat"
    ms.write_text("## method\tKMA\n# refSequence\treadCount\n")
    m = run_workflow(cfg(env, targets=None, mapstat=ms, panres=env["fx"]["db"]))
    assert (m["rounds"], m["stopped_by"], m["outputs_from_round"]) == (0, "no_detected_references", None)
    assert all(m["outputs"][s]["bytes"] == 0 for s in m["outputs"])
    assert not (env["tmp"] / "calls.txt").exists()  # no KMA or SPAdes call


# --- checkpoint / resume -------------------------------------------------------------------


def test_resumed_run_gives_the_same_outputs(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    whole = run_workflow(cfg(env, "whole"))
    monkeypatch.setenv("FAKE_FAIL_ROUND", "2")  # killed during round 2's recruitment
    broken = cfg(env, "resumed")
    with pytest.raises(ToolError):
        run_workflow(broken)
    cp = json.loads((broken.work_dir / "checkpoint.json").read_text())
    assert [r["round"] for r in cp["rounds"]] == [0, 1] and not cp["finished"]
    assert (broken.work_dir / "round_002").is_dir()  # the interrupted round
    monkeypatch.delenv("FAKE_FAIL_ROUND")
    resumed = resume_workflow(broken.work_dir)
    assert resumed["resumed"] and len(resumed["sessions"]) == 2
    assert outputs(broken.out_prefix) == outputs(cfg(env, "whole").out_prefix)
    assert (whole["rounds"], whole["stopped_by"]) == (4, "no_improvement")
    events = [json.loads(line)["event"] for line in (broken.work_dir / "events.jsonl").read_text().splitlines()]
    assert "discarded_incomplete_round" in events and events.count("round_done") == 4


def test_resume_of_a_finished_run_rewrites_identical_outputs(env: dict[str, Any]) -> None:
    c = cfg(env)
    run_workflow(c)
    before = outputs(c.out_prefix)
    resume_workflow(c.work_dir)
    assert outputs(c.out_prefix) == before


def test_resume_refuses_changed_inputs_and_tools(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    reads_2 = env["tmp"] / "r2.fastq"
    reads_2.write_bytes(env["fx"]["read_2"].read_bytes())
    monkeypatch.setenv("FAKE_FAIL_ROUND", "1")
    c = cfg(env, reads_2=reads_2)
    with pytest.raises(ToolError):
        run_workflow(c)
    monkeypatch.delenv("FAKE_FAIL_ROUND")
    original = reads_2.read_text()
    reads_2.write_text(original.replace("A", "C", 1))
    with pytest.raises(ConfigError, match="input reads_2 changed"):
        resume_workflow(c.work_dir)
    reads_2.write_text(original)
    kma = env["prefix"] / "bin" / "kma"
    kma.write_text(kma.read_text() + "\n# a different build\n")
    with pytest.raises(ConfigError, match="kma executable changed"):
        resume_workflow(c.work_dir)


def test_resume_without_checkpoint(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="No checkpoint"):
        resume_workflow(tmp_path)


# --- command line --------------------------------------------------------------------------


def invoke(*args: str) -> Any:
    return CliRunner().invoke(cli, list(args), standalone_mode=False, catch_exceptions=True)


def test_cli_validate_inputs(env: dict[str, Any], tmp_path: Path) -> None:
    fx = env["fx"]
    ms = tmp_path / "s.mapstat"
    ms.write_text(MAPSTAT)
    r = invoke(
        "validate-inputs",
        "--reads-1",
        str(fx["read_1"]),
        "--reads-2",
        str(fx["read_2"]),
        "--singletons",
        str(fx["singletons_empty"]),
        "--mapstat",
        str(ms),
        "--panres",
        str(fx["db"]),
        "--tool-prefix",
        str(env["prefix"]),
    )
    assert r.exit_code == 0, r.output
    summary = json.loads(r.output)
    assert summary == {
        "pairs": 3000,
        "singletons": 0,
        "seeds": ["pan_27", "pan_5"],
        "mate_naming": "slash",
        "tools": {"kma": "1.6.18", "spades.py": "3.15.5"},
    }
    shifted = tmp_path / "r2.fastq"
    lines = fx["read_2"].read_text().splitlines()
    shifted.write_text("\n".join(lines[4:] + lines[:4]) + "\n")
    r = invoke(
        "validate-inputs",
        "--reads-1",
        str(fx["read_1"]),
        "--reads-2",
        str(shifted),
        "--targets",
        str(fx["db"]),
        "--no-check-tools",
    )
    assert isinstance(r.exception, InputError)


def test_cli_rejects_inconsistent_input_options(env: dict[str, Any], tmp_path: Path) -> None:
    fx = env["fx"]
    ms = tmp_path / "s.mapstat"
    ms.write_text(MAPSTAT)
    base = ["run", "--reads-1", str(fx["read_1"]), "--reads-2", str(fx["read_2"]), "--out-prefix", str(tmp_path / "o")]
    r = invoke(*base, "--mapstat", str(ms))
    assert r.exception is not None and "needs panres" in str(r.exception)
    r = invoke(*base, "--mapstat", str(ms), "--panres", str(fx["db"]), "--targets", str(fx["db"]))
    assert r.exception is not None and "either targets or mapstat" in str(r.exception)
    r = invoke(*base, "--mapstat-filtered", str(ms), "--panres", str(fx["db"]))  # no longer an option (D52)
    assert r.exception is not None and "no such option" in str(r.exception).lower()


def test_cli_run_then_resume(env: dict[str, Any], monkeypatch: pytest.MonkeyPatch) -> None:
    fx = env["fx"]
    out = env["tmp"] / "cli" / "fx"
    args = [
        "run",
        "--reads-1",
        str(fx["read_1"]),
        "--reads-2",
        str(fx["read_2"]),
        "--targets",
        str(fx["db"]),
        "--out-prefix",
        str(out),
        "--tool-prefix",
        str(env["prefix"]),
    ]
    monkeypatch.setenv("FAKE_FAIL_ROUND", "1")
    assert isinstance(invoke(*args).exception, ToolError)
    monkeypatch.delenv("FAKE_FAIL_ROUND")
    r = invoke("resume", "--work-dir", str(out.parent / "fx.argx_work"))
    assert r.exit_code == 0, r.output and "Finished after resume" in r.output
