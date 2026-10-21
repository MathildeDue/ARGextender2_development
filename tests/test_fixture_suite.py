"""The M2 synthetic fixture suite: truth consistency, determinism, and the metrics on ideal contigs."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from suite import DB_M2, SCENARIOS, make_scenario

from argextender.eval.align import flank_agreement, revcomp
from argextender.eval.metrics import (
    context_groups,
    evaluate_contigs,
    feature_recruitment,
    recruitment_scores,
    target_instances,
)
from argextender.eval.truth import load_read_origins, load_truth, read_fasta

EXPECTED = Path(__file__).resolve().parent / "fixtures" / "suite_expected_sha256.json"


@pytest.fixture(scope="module")
def suite_dir(tmp_path_factory: pytest.TempPathFactory) -> Path:
    root = tmp_path_factory.mktemp("suite")
    for name in SCENARIOS:
        make_scenario(name, root)
    return root


def read_sequences(d: Path) -> dict[str, str]:
    seqs = {}
    for f in ("reads_1.fastq", "reads_2.fastq", "reads_singleton.fastq"):
        lines = (d / f).read_text().splitlines()
        for i in range(0, len(lines), 4):
            seqs.setdefault(lines[i][1:], []).append(lines[i + 1])
    return seqs


@pytest.mark.parametrize("name", sorted(SCENARIOS))
def test_reads_match_their_recorded_origin(suite_dir: Path, name: str) -> None:
    d = suite_dir / name
    truth = load_truth(d)
    seqs = read_sequences(d)
    origins = load_read_origins(d)
    error_free = SCENARIOS[name].error_rate == 0
    for read, ors in origins.items():
        for o in ors:
            g = truth.replicons[o.replicon].sequence
            window = (g + g)[o.start - 1 : o.end]
            assert len(window) == o.end - o.start + 1
            if error_free:
                assert any(s in (window, revcomp(window)) for s in seqs[read]), read


@pytest.mark.parametrize("name", sorted(SCENARIOS))
def test_instances_hold_their_genes(suite_dir: Path, name: str) -> None:
    truth = load_truth(suite_dir / name)
    db = read_fasta(DB_M2)
    for inst in truth.instances:
        seq = truth.gene_sequence(inst)
        gene = db[inst.gene_id]
        if inst.in_database:
            assert seq == gene
        else:
            assert len(seq) == len(gene) and seq != gene


def test_generator_is_deterministic(suite_dir: Path) -> None:
    expected = json.loads(EXPECTED.read_text())
    actual = {n: json.loads((suite_dir / n / "scenario.json").read_text())["sha256"] for n in SCENARIOS}
    assert actual == expected


def test_f2_plasmid_reads_wrap_the_origin(suite_dir: Path) -> None:
    truth = load_truth(suite_dir / "F2_is_flanked_plasmid")
    length = len(truth.replicons["pls1"].sequence)
    origins = load_read_origins(suite_dir / "F2_is_flanked_plasmid")
    assert any(o.replicon == "pls1" and o.end > length for ors in origins.values() for o in ors)
    assert [f.replicon for f in truth.features if f.name == "IS1"] == ["chr1", "pls1", "pls1"]


def test_ideal_contigs_score_perfectly(suite_dir: Path) -> None:
    """Whole replicons as contigs: every flank is correct out to the replicon end (or around a plasmid)."""
    d = suite_dir / "F3_two_contexts"
    truth = load_truth(d)
    res = evaluate_contigs({r.id: r.sequence for r in truth.replicons.values()}, truth)
    assert res.flank_precision == 1.0
    assert res.instance_recall == 1.0 and res.context_recall == 1.0
    chr_inst = next(i for i in truth.instances if i.replicon == "chr1")
    r = res.instances[chr_inst.id]
    assert (r.correct_up, r.correct_down) == (chr_inst.start - 1, len(truth.replicons["chr1"].sequence) - chr_inst.end)


def test_contexts(suite_dir: Path) -> None:
    f3 = load_truth(suite_dir / "F3_two_contexts")
    assert len(set(context_groups(f3).values())) == 2
    f4 = load_truth(suite_dir / "F4_near_identical_alleles")
    assert len(set(context_groups(f4).values())) == 2  # alleles in different contexts


def test_recruitment_truth_on_f6(suite_dir: Path) -> None:
    d = suite_dir / "F6_homologs_and_paralogs"
    truth = load_truth(d)
    origins = load_read_origins(d)
    recruit_all = list(origins)
    targets = target_instances(truth, {"pan_27"})
    scores = {s.window_bp: s for s in recruitment_scores(recruit_all, origins, truth, targets=targets)}
    assert scores[1000].recall == 1.0 and 0 < scores[1000].precision < 0.2
    feats = feature_recruitment(recruit_all, origins, truth)
    assert feats["paralog_recruited"] == feats["paralog_reads"] > 0
    assert feats["homolog_gene_recruited"] == feats["homolog_gene_reads"] > 0


def test_seeded_targets_include_alleles_but_not_homologs_or_decoys(suite_dir: Path) -> None:
    for name, expected in (
        ("F4_near_identical_alleles", {"pan_27", "pan_81"}),  # same PanRes cluster: allele, a target
        ("F6_homologs_and_paralogs", {"pan_27"}),  # 90% homolog that is not a PanRes gene: off-target
        ("F7_decoy", {"pan_27"}),  # other PanRes clusters: off-target
    ):
        truth = load_truth(suite_dir / name)
        targets = target_instances(truth, {"pan_27"})  # PanRes cluster rule (spec §3.5)
        res = evaluate_contigs({r.id: r.sequence for r in truth.replicons.values()}, truth, targets)
        assert {truth_inst.gene_id for truth_inst in truth.instances if truth_inst.id in res.instances} == expected
        assert res.flank_precision == 1.0 and res.instance_recall == 1.0


def test_contig_with_two_different_args_credits_both(suite_dir: Path) -> None:
    truth = load_truth(suite_dir / "F5_ambiguous_overlapping_hits")
    res = evaluate_contigs({r.id: r.sequence for r in truth.replicons.values()}, truth)
    assert len(res.instances) == 2 and res.instance_recall == 1.0


def test_flank_beyond_reference_end_is_incorrect() -> None:
    target = "ACGT" * 50
    res = flank_agreement(target + "TTTTTTTTTT", target)
    assert (res.correct, res.incorrect) == (200, 10)
