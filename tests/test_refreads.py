"""Recruited-read evaluation (argextender.eval.refreads): categories, precision, frontier (no external tools)."""

from __future__ import annotations

from argextender.eval.refreads import Placement, ReadClassifier, read_placements, read_set_metrics
from argextender.eval.refscore import Locus

LOCI = [
    Locus("T1", "acc1", 10_001, 10_900, "+", "cl1", "assigned", True, True),
    Locus("T2", "acc2", 5_001, 5_900, "-", "cl1", "assigned", True, True),
    Locus("H1", "acc3", 2_001, 2_900, "+", "cl9", "unassigned", False, False),  # a non-target homolog
]
SEQ_GENOME = {"acc1": "ASV1.0", "acc1b": "ASV1.0", "acc2": "ASV2.0", "acc3": "ASV3.0", "acc4": "ASV4.0"}


def test_categories() -> None:
    cls = ReadClassifier(LOCI, SEQ_GENOME)
    p = {
        "gene": Placement("acc1", 10_100, 10_250, 60),
        "near": Placement("acc1", 14_000, 14_150, 60),  # 3.1 kb after the gene: within 5 kb
        "mid": Placement("acc1", 20_000, 20_150, 60),  # ~9 kb: 5-20 kb
        "far": Placement("acc1b", 1, 150, 60),  # another sequence of the target genome
        "homolog": Placement("acc3", 3_500, 3_650, 60),
        "other": Placement("acc4", 100, 250, 60),
        "multi": Placement("acc1", 10_100, 10_250, 0),
    }
    cami = {k: "ASV1.0" for k in p} | {"human": "hASV1.0"}
    got = {n: cls.category(n, p.get(n), cami.get(n)) for n in [*p, "human", "lost"]}
    assert got == {
        "gene": "target_5kb",
        "near": "target_5kb",
        "mid": "target_20kb",
        "far": "target_genome_far",
        "homolog": "nontarget_arg_5kb",
        "other": "other",
        "multi": "ambiguous",
        "human": "human",
        "lost": "unplaced",
    }
    m = read_set_metrics(set(got), p, cami, cls, "pool")
    assert m["pool_reads"] == 9 and m["pool_target_5kb"] == 2 and m["pool_precision_5kb"] == round(2 / 9, 4)
    assert m["pool_precision_20kb"] == round(3 / 9, 4)


def test_frontier_follows_chained_reads_in_gene_orientation() -> None:
    cls = ReadClassifier(LOCI, SEQ_GENOME)
    reads = [
        Placement("acc1", 10_850, 10_999, 60),  # overlaps the end of T1 (+): downstream
        Placement("acc1", 11_200, 11_349, 60),  # 300 bp gap: chained -> 449 bp
        Placement("acc1", 12_500, 12_649, 60),  # 1.15 kb gap: not chained
        Placement("acc2", 5_901, 6_100, 60),  # after the end coordinate of T2 (-): upstream in gene terms
    ]
    fr = cls.frontier(reads)
    assert fr[("T1", "down")] == 449 and fr[("T1", "up")] == 0
    assert fr[("T2", "up")] == 200 and fr[("T2", "down")] == 0


def test_primary_placements_from_paf() -> None:
    paf = [
        "r1\t150\t0\t150\t+\tacc1\t50000\t99\t249\t150\t150\t60\ttp:A:P",
        "r1\t150\t0\t150\t+\tacc4\t50000\t9\t159\t140\t150\t0\ttp:A:S",
        "r2\t150\t0\t150\t-\tacc2\t50000\t0\t150\t150\t150\t0\ttp:A:P",
    ]
    p = read_placements(paf)
    assert p == {"r1": Placement("acc1", 100, 249, 60), "r2": Placement("acc2", 1, 150, 0)}
