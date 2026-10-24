"""M2 scoring of legacy runs (argextender.eval.legacy_score) on hand-built truth and run files.

Deterministic cases with known answers: correct flanks, incorrect joins,
reverse orientation, several genomic contexts, ties, scaffold gaps (N), no
combining of flanks across source contexts or contigs, the non-target ARG
classification (assembled vs annotated), B13 provenance, and the independent
annotation.
"""

from __future__ import annotations

import gzip
import json
import random
from pathlib import Path
from typing import Any

from argextender.eval.align import revcomp
from argextender.eval.legacy_score import (
    annotate_contigs,
    b13_verdict,
    first_no_improvement,
    legacy_annotation,
    output_provenance,
    score_run,
)


def rnd(n: int, seed: int) -> str:
    return "".join(random.Random(seed).choices("ACGT", k=n))


GENE = rnd(876, 1)  # target ARG, cluster cl_a
OTHER = rnd(600, 2)  # a second ARG of another cluster (like F5's pan_2)
UP_A, DOWN_A = rnd(2000, 3), rnd(3000, 4)
UP_B, DOWN_B = rnd(1500, 5), rnd(2500, 6)
CHR_A = UP_A + GENE + OTHER + DOWN_A  # GENE at 2001-2876 (+), OTHER at 2877-3476 (+)
CHR_B = UP_B + revcomp(GENE) + DOWN_B  # second context, GENE on the minus strand at 1501-2376
CLUSTERS = {"g": "cl_a", "o": "cl_b"}
DB = {"g": GENE, "o": OTHER}


def write_fixture(root: Path, replicons: dict[str, str], instances: list[tuple[str, str, str, int, int, str]]) -> Path:
    root.mkdir(parents=True)
    (root / "reference.fasta").write_text("".join(f">{k}\n{v}\n" for k, v in replicons.items()))
    (root / "replicons.tsv").write_text(
        "replicon\tlength\ttopology\tcoverage\n"
        + "".join(f"{k}\t{len(v)}\tlinear\t30.0\n" for k, v in replicons.items())
    )
    rows = "".join(
        f"{iid}\t{gene}\t{CLUSTERS[gene]}\tTrue\t1.0\t{rep}\t{s}\t{e}\t{strand}\n"
        for iid, gene, rep, s, e, strand in instances
    )
    (root / "instances.tsv").write_text(
        "instance_id\tgene_id\tgene_cluster\tin_database\tidentity_to_gene\treplicon\tstart\tend\tstrand\n" + rows
    )
    (root / "features.tsv").write_text("feature\tname\treplicon\tstart\tend\tstrand\tdetail\n")
    return root


def two_context_fixture(tmp: Path) -> Path:
    return write_fixture(
        tmp / "fixture",
        {"chrA": CHR_A, "chrB": CHR_B},
        [
            ("chrA:g", "g", "chrA", 2001, 2876, "+"),
            ("chrA:o", "o", "chrA", 2877, 3476, "+"),
            ("chrB:g", "g", "chrB", 1501, 2376, "-"),
        ],
    )


def write_frag(path: Path, hits: dict[str, list[str]]) -> None:
    lines = [f"ACGT\t1\t100\t0\t100\t{t}\t{c}\n" for c, ts in hits.items() for t in ts]
    path.write_bytes(gzip.compress("".join(lines).encode()))


def write_run(
    tmp: Path,
    contigs: dict[str, str],
    run_db: dict[str, str] | None = None,
    frag: dict[str, list[str]] | None = None,
    snapshots: int = 2,
    stale_fasta: bool = False,
) -> Path:
    """A fake instrumented legacy run: final outputs, manifest, and iteration snapshots."""
    run = tmp / "run"
    work = run / "x.legacy_work"
    iters = work / "out.iters"
    iters.mkdir(parents=True)
    prefix = run / "x"
    fasta = "".join(f">{k}\n{v}\n" for k, v in contigs.items())
    db_path = run / "run_db.fasta"
    db_path.write_text("".join(f">{k}\n{v}\n" for k, v in (run_db or DB).items()))
    Path(f"{prefix}.fasta").write_text(fasta)
    Path(f"{prefix}.gfa").write_text("S\t1\tACGT\n")
    write_frag(Path(f"{prefix}.frag.gz"), frag or {c: ["g"] for c in contigs})
    write_frag(Path(f"{prefix}.frag_raw.gz"), frag or {c: ["g"] for c in contigs})
    for i in range(snapshots):
        snap = iters / f"iter_{i:03d}"
        snap.mkdir()
        last = i == snapshots - 1
        (snap / "select.tmp.target.index.fasta").write_text(fasta if last != stale_fasta else ">old\nACGT\n")
        (snap / "spades.assembly_graph_with_scaffolds.gfa").write_text("S\t1\tACGT\n" if last else "S\t1\tAAAA\n")
        for name, final in (
            ("select.tmp.target.kma.frag.gz", ".frag.gz"),
            ("select.tmp.target.kma.frag_raw.gz", ".frag_raw.gz"),
        ):
            if last:
                (snap / name).write_bytes(Path(f"{prefix}{final}").read_bytes())
            else:
                write_frag(snap / name, {"old": ["g"]})
    manifest = {
        "exit_code": 0,
        "work_dir": str(work),
        "inputs": {"db": {"path": str(db_path)}},
        "tools": {"kma": {"version": "1.4.9"}},
        "resources": {"wall_seconds": 1.0},
        "legacy_reported_iterations": snapshots - 1,
        "iterations_run": snapshots,
    }
    Path(f"{prefix}.run_manifest.json").write_text(json.dumps(manifest))
    return prefix


def score(tmp: Path, contigs: dict[str, str], **kw: Any) -> dict[str, Any]:
    fixture = two_context_fixture(tmp)
    db = tmp / "annotation_db.fasta"
    db.write_text("".join(f">{k}\n{v}\n" for k, v in DB.items()))
    return score_run(write_run(tmp, contigs, **kw), fixture, db, ["g"], CLUSTERS)


def instance(s: dict[str, Any], iid: str) -> dict[str, Any]:
    return next(r for r in s["instances"] if r["instance"] == iid)


# chrA context of the target, read in genome order: 1000 bp up, the gene, then OTHER + DOWN_A
PERFECT_A = UP_A[1000:] + GENE + (OTHER + DOWN_A)[:1000]
PERFECT_B = UP_B[500:] + revcomp(GENE) + DOWN_B[:1000]  # chrB, genome order (gene on the minus strand)


def test_correct_flanks(tmp_path: Path) -> None:
    s = score(tmp_path, {"c1": PERFECT_A})
    a = instance(s, "chrA:g")
    assert (a["correct_up_bp"], a["correct_down_bp"], a["recovered"]) == (1000, 1000, True)
    assert s["summary"]["flank_precision"] == 1.0
    assert s["summary"]["incorrect_joins"] == 0


def test_incorrect_join_stops_counting(tmp_path: Path) -> None:
    true_down = OTHER + DOWN_A
    # a wrong join that differs from the true context at every base (no chance matches), then true sequence again
    wrong = true_down[400:700].translate(str.maketrans("ACGT", "CGTA"))
    contig = UP_A[1000:] + GENE + true_down[:400] + wrong + true_down[700:1000]
    s = score(tmp_path, {"c1": contig})
    a = instance(s, "chrA:g")
    assert a["correct_down_bp"] == 400  # not resumed after the join
    assert s["summary"]["incorrect_flank_bp"] == 600
    assert s["summary"]["incorrect_joins"] == 1
    assert s["summary"]["flank_precision"] == (1000 + 400) / (1000 + 400 + 600)


def test_reverse_orientation_scores_the_same(tmp_path: Path) -> None:
    s = score(tmp_path, {"c1": revcomp(PERFECT_A)})
    a = instance(s, "chrA:g")
    assert (a["correct_up_bp"], a["correct_down_bp"]) == (1000, 1000)


def test_multiple_contexts_each_recovered(tmp_path: Path) -> None:
    s = score(tmp_path, {"c1": PERFECT_A, "c2": PERFECT_B})
    assert instance(s, "chrA:g")["correct_up_bp"] == 1000
    b = instance(s, "chrB:g")
    assert (b["correct_up_bp"], b["correct_down_bp"]) == (1000, 1000)  # minus strand: up = the DOWN_B side
    assert s["summary"]["contexts_total"] == 2
    assert s["summary"]["context_recall"] == 1.0
    assert s["summary"]["instance_recall"] == 1.0


def test_no_switching_between_source_contexts_in_one_contig(tmp_path: Path) -> None:
    """Upstream of context A + gene + downstream of context B: one side is correct, the other an incorrect join."""
    # gene orientation: up of chrA:g = UP_A; down of chrB:g = revcomp(UP_B) read outwards
    chimera = UP_A[1000:] + GENE + revcomp(UP_B)[:1200]
    s = score(tmp_path, {"c1": chimera})
    a, b = instance(s, "chrA:g"), instance(s, "chrB:g")
    credited = a["correct_up_bp"] + a["correct_down_bp"] + b["correct_up_bp"] + b["correct_down_bp"]
    assert credited == 1200  # the better single context (B's downstream), never 1000 + 1200
    assert s["summary"]["incorrect_flank_bp"] == 1000
    assert s["summary"]["incorrect_joins"] == 1


def test_no_combining_flanks_from_different_contigs(tmp_path: Path) -> None:
    """Each contig has one correct side of the same occurrence; the occurrence gets one contig's flanks."""
    up_only = UP_A[1000:] + GENE + rnd(800, 98)
    down_only = rnd(700, 97) + GENE + (OTHER + DOWN_A)[:1100]
    s = score(tmp_path, {"c1": up_only, "c2": down_only})
    a = instance(s, "chrA:g")
    assert (a["correct_up_bp"], a["correct_down_bp"]) == (0, 1100)
    assert a["best_contig"] == "c2"


def test_tie_between_identical_contexts_is_credited_once(tmp_path: Path) -> None:
    fixture = write_fixture(
        tmp_path / "fixture",
        {"chrA": CHR_A, "copy": CHR_A},
        [("chrA:g", "g", "chrA", 2001, 2876, "+"), ("copy:g", "g", "copy", 2001, 2876, "+")],
    )
    db = tmp_path / "db.fasta"
    db.write_text(f">g\n{GENE}\n")
    s = score_run(write_run(tmp_path, {"c1": PERFECT_A}, run_db={"g": GENE}), fixture, db, ["g"], CLUSTERS)
    assert instance(s, "chrA:g")["correct_up_bp"] == 1000  # first in instance-id order
    assert instance(s, "copy:g")["correct_up_bp"] == 0  # not double counted
    assert s["summary"]["ambiguous_assignments"] == 1
    assert s["contigs"][0]["tied_with"] == "copy:g"


def test_scaffold_gap_ends_scoring(tmp_path: Path) -> None:
    contig = UP_A[1000:] + GENE + (OTHER + DOWN_A)[:300] + "N" * 10 + (OTHER + DOWN_A)[310:800]
    s = score(tmp_path, {"c1": contig})
    a = instance(s, "chrA:g")
    assert a["correct_down_bp"] == 300
    assert s["summary"]["incorrect_flank_bp"] == 0
    assert s["summary"]["unscored_bp"] == 500


def test_non_target_assembled_but_absent_from_run_database(tmp_path: Path) -> None:
    """F5 case: the second ARG is on the contig but the control-2 database held only the seed."""
    s = score(tmp_path, {"c1": PERFECT_A}, run_db={"g": GENE}, frag={"c1": ["g"]})
    (nt,) = s["non_targets"]
    assert nt["gene"] == "o" and nt["assembled"] and nt["independently_annotated"]
    assert not nt["in_run_database"] and not nt["legacy_annotated"]
    assert nt["status"] == "assembled_not_annotated_absent_from_run_database"


def test_non_target_assembled_and_annotated(tmp_path: Path) -> None:
    s = score(tmp_path, {"c1": PERFECT_A}, frag={"c1": ["g", "o"]})
    assert s["non_targets"][0]["status"] == "assembled_and_annotated"


def test_non_target_not_assembled(tmp_path: Path) -> None:
    s = score(tmp_path, {"c2": PERFECT_B})
    assert s["non_targets"][0]["status"] == "not_assembled"
    assert not s["non_targets"][0]["independently_annotated"]


def test_independent_annotation_ignores_the_run_database() -> None:
    hits = annotate_contigs({"c1": PERFECT_A}, DB, CLUSTERS)
    assert [(h.gene, h.cluster, h.complete) for h in hits] == [("g", "cl_a", True), ("o", "cl_b", True)]


def test_b13_consistent_when_all_outputs_come_from_the_last_iteration(tmp_path: Path) -> None:
    s = score(tmp_path, {"c1": PERFECT_A}, snapshots=3)
    assert s["b13"]["last_iteration"] == "iter_002"
    assert s["b13"]["verdict"] == "consistent"
    assert s["b13"]["provenance"][".fasta"] == ["iter_002/select.tmp.target.index.fasta"]


def test_b13_mixed_when_an_output_comes_from_an_earlier_iteration(tmp_path: Path) -> None:
    prefix = write_run(tmp_path, {"c1": PERFECT_A}, snapshots=3, stale_fasta=True)
    # the final .fasta equals the earlier iterations' selections, the other outputs the last iteration's
    prov = output_provenance(prefix, prefix.parent / "x.legacy_work" / "out.iters")
    assert prov[".fasta"] == ["iter_000/select.tmp.target.index.fasta", "iter_001/select.tmp.target.index.fasta"]
    assert prov[".gfa"] == ["iter_002/spades.assembly_graph_with_scaffolds.gfa"]
    assert b13_verdict(prov, "iter_002") == "mixed"
    prov[".fasta"] = []
    assert b13_verdict(prov, "iter_002") == "undetermined"


def test_legacy_annotation_reads_template_and_contig(tmp_path: Path) -> None:
    frag = tmp_path / "x.frag.gz"
    write_frag(frag, {"NODE_1 extra": ["pan_27 desc"], "NODE_2": ["pan_2"]})
    assert legacy_annotation(frag) == {"NODE_1": {"pan_27"}, "NODE_2": {"pan_2"}}


def test_scoring_is_deterministic(tmp_path: Path) -> None:
    contigs = {"c2": PERFECT_B, "c1": PERFECT_A}
    first = score(tmp_path / "a", contigs)
    second = score(tmp_path / "b", contigs)
    paths = ("prefix", "run_database", "annotation_database")  # differ between the two temporary directories

    def strip(s: dict[str, Any]) -> str:
        return json.dumps({k: v for k, v in s.items() if k not in paths}, sort_keys=True, default=str)

    assert strip(first) == strip(second)


def test_first_no_improvement_follows_the_perl_stop_rule() -> None:
    # index 0 is the call before the loop; the loop stops at the first value not above the best so far
    assert first_no_improvement([335, 359, 359, 359]) == 2
    assert first_no_improvement([542, 809, 1307, 1270]) == 3
    assert first_no_improvement([424, 553, 641, 750]) is None
    assert first_no_improvement([10]) is None


def test_killed_run_without_manifest_is_scored_from_its_snapshots(tmp_path: Path) -> None:
    """A job killed at its time limit leaves no manifest and no final outputs, only iteration snapshots."""
    prefix = write_run(tmp_path, {"c1": PERFECT_A}, snapshots=3)
    for suffix in (".run_manifest.json", ".fasta", ".gfa", ".frag.gz", ".frag_raw.gz"):
        Path(f"{prefix}{suffix}").unlink()
    fixture = two_context_fixture(tmp_path)
    db = tmp_path / "db.fasta"
    db.write_text("".join(f">{k}\n{v}\n" for k, v in DB.items()))
    s = score_run(prefix, fixture, db, ["g"], CLUSTERS)
    assert s["exit_code"] is None and s["final_outputs"] is False
    assert s["run_class"].startswith("no final outputs")
    assert s["final_contigs"] is None and s["instances"] == [] and s["non_targets"] == []
    assert all(v is None for v in s["summary"].values())  # no final scores from snapshots
    assert s["snapshots"] == 3
    assert s["b13"]["verdict"] == "undetermined"
    last = s["iterations"][-1]
    assert last["iteration"] == "iter_002" and last["selected_contigs"] == 1
    assert {row["kind"] for row in s["iterations"]} == {"intermediate snapshot"}
    assert last["correct_flank_bp"] == 2000  # the last selection still holds the perfect contig


def test_context_in_any_scaffold_separates_unassembled_from_disconnected_flanks(tmp_path: Path) -> None:
    """B4: flank sequence assembled on separate scaffolds counts as present, but not as correct flank."""
    from argextender.eval.legacy_score import context_coverage
    from argextender.eval.truth import load_truth

    truth = load_truth(two_context_fixture(tmp_path))
    targets = [i for i in truth.instances if i.gene_id == "g"]
    split = {"arg": GENE, "left": UP_A[1000:], "right": (OTHER + DOWN_A)[:1000]}  # broken at the ARG
    cov = context_coverage(split, truth, targets)
    assert cov["chrA:g"] == (1000, 1000)
    assert cov["chrB:g"] == (0, 0)
    s = score(tmp_path / "run", split)
    assert instance(s, "chrA:g")["correct_up_bp"] == 0  # the ARG contig itself has no flank


def test_arg_segment_links_count_branching_at_each_end(tmp_path: Path) -> None:
    from argextender.eval.legacy_score import arg_segment_links

    gfa = tmp_path / "g.gfa"
    gfa.write_text(
        f"S\targ\t{GENE}\nS\ta1\tACGT\nS\ta2\tACGT\nS\tb1\tACGT\nS\tb2\tACGT\n"
        "L\ta1\t+\targ\t+\t87M\nL\ta2\t+\targ\t+\t87M\n"  # two contexts upstream
        "L\targ\t+\tb1\t+\t87M\nL\tb2\t-\targ\t-\t87M\n"  # two contexts downstream (one written reversed)
    )
    (seg,) = arg_segment_links(gfa, [GENE])
    assert (seg["segment"], seg["left_links"], seg["right_links"]) == ("arg", 2, 2)
