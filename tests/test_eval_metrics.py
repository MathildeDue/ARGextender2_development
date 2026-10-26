"""Evaluation metrics on hand-built contigs with known answers (plan M2)."""

from __future__ import annotations

import random
from typing import Any

import pytest

from argextender.eval.align import find_gene, flank_agreement, revcomp
from argextender.eval.metrics import (
    assess_contig,
    circular_distance,
    context_groups,
    evaluate_contigs,
    feature_recruitment,
    recruitment_scores,
    target_instances,
)
from argextender.eval.truth import Feature, Instance, ReadOrigin, Replicon, Truth

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def rnd(n: int, seed: int) -> str:
    return "".join(random.Random(seed).choices("ACGT", k=n))


GENE = rnd(876, 1)
CHR = rnd(2000, 2) + GENE + rnd(3000, 3)  # gene at 2001-2876 (+)
PLS = rnd(100, 4) + GENE + rnd(4024, 5)  # circular, 5000 bp, gene at 101-976 (+)
CHR2 = rnd(1500, 6) + revcomp(GENE) + rnd(2500, 7)  # second context, gene on the minus strand at 1501-2376


def truth(*extra: Instance) -> Truth:
    return Truth(
        {
            "chr": Replicon("chr", CHR, False, 30.0),
            "pls": Replicon("pls", PLS, True, 90.0),
            "chr2": Replicon("chr2", CHR2, False, 30.0),
        },
        [
            Instance("chr:g", "g", "chr", 2001, 2876, "+"),
            Instance("pls:g", "g", "pls", 101, 976, "+"),
            Instance("chr2:g", "g", "chr2", 1501, 2376, "-"),
            *extra,
        ],
        [Feature("paralog", "p", "chr", 4000, 4500)],
    )


T = truth()


def test_perfect_contig() -> None:
    contig = CHR[1000:3876]  # 1000 bp up, gene, 1000 bp down
    a = assess_contig("c", contig, T)
    assert a.instance == "chr:g"
    assert (a.up.correct, a.up.incorrect, a.down.correct, a.down.incorrect) == (1000, 0, 1000, 0)


def test_reverse_strand_contig() -> None:
    a = assess_contig("c", revcomp(CHR[1000:3876]), T)
    assert a.instance == "chr:g" and a.hit.strand == "-"
    assert (a.up.correct, a.down.correct) == (1000, 1000)


def test_chimeric_contig() -> None:
    true_down = CHR[2876:3676]  # 800 bp
    wrong = CHR[3676:4176].translate(COMPLEMENT)  # 500 bp that differ from the true continuation at every base
    a = assess_contig("c", CHR[1000:2876] + true_down + wrong, T)
    assert (a.down.correct, a.down.incorrect) == (800, 500)
    assert a.up.correct == 1000


def test_truncated_gene_has_no_flank_on_that_side() -> None:
    a = assess_contig("c", CHR[1000:2500], T)  # ends inside the gene
    assert a.instance == "chr:g"
    assert a.down is None and a.up.correct == 1000
    res = evaluate_contigs({"c": CHR[1000:2500]}, T)
    assert res.instances["chr:g"].candidate is True and res.instances["chr:g"].recovered is False


def test_one_difference_per_100bp_window_is_tolerated() -> None:
    target = rnd(400, 8)
    q = list(target)
    for pos in (50, 150, 250, 350):
        q[pos] = "A" if q[pos] != "A" else "C"
    assert flank_agreement("".join(q), target).correct == 400
    q[60] = "A" if target[60] != "A" else "C"  # second difference in the first window
    assert flank_agreement("".join(q), target).correct == 50  # stops at the window's first difference


def test_indel_is_bridged_by_banded_alignment() -> None:
    target = rnd(2000, 9)
    query = target[:700] + target[701:]  # 1 bp deletion at 700
    res = flank_agreement(query, target)
    assert res.gapped and res.correct >= len(query) - 1


def test_circular_flank_wraps_the_origin() -> None:
    contig = PLS[4000:] + PLS[:2500]  # 1000 bp before the origin + 100 bp + gene + 1524 bp
    a = assess_contig("c", contig, T)
    assert a.instance == "pls:g"
    assert (a.up.correct, a.down.correct) == (1100, 1524)


def test_contig_is_assigned_to_the_context_it_matches() -> None:
    contig = revcomp(CHR2[500:3376])  # gene forward, with chr2's context
    a = assess_contig("c", contig, T)
    assert a.instance == "chr2:g"
    assert (a.up.correct, a.down.correct) == (1000, 1000)


def test_allele_contig_goes_to_its_own_instance() -> None:
    allele = GENE[:400] + ("A" if GENE[400] != "A" else "C") + GENE[401:]
    chr3 = rnd(1000, 10) + allele + rnd(1000, 11)
    t = Truth(
        {**T.replicons, "chr3": Replicon("chr3", chr3, False, 30.0)},
        [*T.instances, Instance("chr3:g2", "g2", "chr3", 1001, 1876, "+")],
        [],
    )
    a = assess_contig("c", chr3[200:2676], t)
    assert a.instance == "chr3:g2"
    assert (a.up.correct, a.down.correct) == (800, 800)


def test_context_groups() -> None:
    dup = Instance("chr:g_copy", "g", "chr", 2001, 2876, "+")  # same place, same context
    groups = context_groups(truth(dup))
    assert groups["chr:g"] == groups["chr:g_copy"]
    assert len({groups["chr:g"], groups["pls:g"], groups["chr2:g"]}) == 3


def test_sample_summary() -> None:
    contigs = {
        "perfect": CHR[1000:3876],
        "chimera": CHR[1000:2876] + CHR[2876:3676] + CHR[3676:4176].translate(COMPLEMENT),
    }
    res = evaluate_contigs(contigs, T)
    r = res.instances["chr:g"]
    assert (r.correct_up, r.correct_down, r.best_contig, r.recovered) == (1000, 1000, "perfect", True)
    assert res.flank_precision == pytest.approx((2000 + 1800) / (2000 + 2300))
    # chr:g recovered with 2000 bp; pls:g and chr2:g not recovered
    assert res.primary_metric == pytest.approx(2000 / 3)
    assert res.instance_recall == pytest.approx(1 / 3)
    assert res.context_recall == pytest.approx(1 / 3)


def test_find_gene_reports_strand_and_coverage() -> None:
    hit = find_gene(revcomp(CHR[1000:2500]), GENE)
    assert hit is not None and hit.strand == "-"
    assert (hit.gene_start, hit.gene_end) == (0, 500)


def test_circular_distance() -> None:
    assert circular_distance(10, 20, 30, 40, 100, False) == 10
    assert circular_distance(95, 99, 2, 5, 100, True) == 3  # across the origin
    assert circular_distance(10, 20, 15, 30, 100, True) == 0


def test_recruitment_scores_and_features() -> None:
    origins = {
        "near": [ReadOrigin("near", 1, "chr", 2900, 3049)],  # 24 bp past the gene end
        "far": [ReadOrigin("far", 1, "chr", 4100, 4249)],  # 1224 bp away, inside the paralog feature
        "wrap": [
            ReadOrigin("wrap", 2, "pls", 4950, 5099)
        ],  # wraps the plasmid origin, overlaps nothing at 1 kb? no: 0 bp to gene start 101
        "chr2": [ReadOrigin("chr2", 1, "chr2", 100, 249)],  # 1252 bp before the chr2 instance
    }
    scores = {s.window_bp: s for s in recruitment_scores(["near", "far", "wrap"], origins, T, windows=(1000, 5000))}
    assert (scores[1000].positives, scores[1000].true_positives, scores[1000].recruited) == (2, 2, 3)
    assert scores[1000].precision == pytest.approx(2 / 3) and scores[1000].recall == 1.0
    assert (scores[5000].positives, scores[5000].true_positives) == (4, 3)
    feats = feature_recruitment(["far"], origins, T)
    assert feats["paralog_reads"] == 1 and feats["paralog_recruited"] == 1


def test_scaffold_gap_ends_scoring() -> None:
    contig = CHR[1000:2876] + CHR[2876:3176] + "N" * 20 + CHR[3196:3876]  # 300 bp, a 20 bp gap, 680 bp
    a = assess_contig("c", contig, T)
    assert (a.down.correct, a.down.incorrect, a.down.unscored) == (300, 0, 700)
    assert evaluate_contigs({"c": contig}, T).flank_precision == 1.0


def test_identical_contexts_are_flagged_ambiguous() -> None:
    copy = CHR + "A" * 50 + CHR  # the same 5876 bp context twice
    t = Truth(
        {"dup": Replicon("dup", copy, False, 30.0)},
        [Instance("dup:1", "g", "dup", 2001, 2876, "+"), Instance("dup:2", "g", "dup", 5927 + 2000, 5927 + 2875, "+")],
        [],
    )
    a = assess_contig("c", CHR[1000:3876], t)
    assert a.instance == "dup:1" and a.tied == ("dup:2",)
    assert evaluate_contigs({"c": CHR[1000:3876]}, t).ambiguous_assignments == 1


def test_candidate_hit_is_not_a_recovered_arg() -> None:
    rng = random.Random(12)
    mutated = list(CHR[1000:3876])
    for pos in rng.sample(range(1000, 1876), 44):  # 5% of the gene
        mutated[pos] = "A" if mutated[pos] != "A" else "C"
    a = assess_contig("c", "".join(mutated), T)
    assert a.instance == "chr:g" and 0.94 <= a.hit.identity < 0.99
    assert a.recovered is False
    r = evaluate_contigs({"c": "".join(mutated)}, T).instances["chr:g"]
    assert r.candidate and not r.recovered


def test_cluster_rule_excludes_homologs_of_other_clusters() -> None:
    positions = set(random.Random(15).sample(range(len(GENE)), 61))  # 93% identity, random positions
    homolog = "".join(("A" if b != "A" else "C") if i in positions else b for i, b in enumerate(GENE))
    rep2 = rnd(1000, 13) + homolog + rnd(1000, 14)
    t = Truth(
        {"chr": T.replicons["chr"], "h": Replicon("h", rep2, False, 30.0)},
        [
            Instance("chr:g", "g", "chr", 2001, 2876, "+", True, "cl_A"),
            Instance("h:h", "h", "h", 1001, 1876, "+", True, "cl_B"),  # a PanRes gene of another cluster
        ],
        [],
    )
    assert [i.id for i in target_instances(t, {"g"})] == ["chr:g"]
    assert [i.id for i in target_instances(t, {"g"}, rule="identity", seed_sequences={"g": GENE})] == ["chr:g", "h:h"]
    with pytest.raises(ValueError):
        target_instances(t, {"unknown_seed"})


# --- recruitment frontier ------------------------------------------------------------------------


def frontier_truth(circular: bool, strand: str = "+") -> tuple[Any, Any]:
    from argextender.eval.truth import Instance, Replicon, Truth

    rep = Replicon("r", "A" * 10_000, circular)
    inst = Instance("i1", "pan_27", "r", 4_001, 5_000, strand)
    return Truth({"r": rep}, [inst], []), inst


def origins_of(spans: list[tuple[int, int]]) -> dict[str, list[Any]]:
    from argextender.eval.truth import ReadOrigin

    return {f"q{k}": [ReadOrigin(f"q{k}", 1, "r", a, b)] for k, (a, b) in enumerate(spans)}


def test_frontier_follows_a_chain_of_reads_and_stops_at_a_gap() -> None:
    from argextender.eval.metrics import recruitment_frontier

    truth, inst = frontier_truth(circular=False)
    # downstream: a chain of reads to 749 bp, then a 2 kb gap (a far copy does not extend it);
    # upstream: one read 151-300 bp before the gene start
    o = origins_of([(4_900, 5_049), (5_100, 5_249), (5_600, 5_749), (7_800, 7_949), (3_701, 3_850)])
    fr = recruitment_frontier(o, o, truth, [inst])
    assert fr[("i1", "down")] == 749 and fr[("i1", "up")] == 300
    # a gap larger than max_gap stops the chain
    assert recruitment_frontier(o, o, truth, [inst], max_gap=100)[("i1", "down")] == 249


def test_frontier_minus_strand_and_circular_wrap() -> None:
    from argextender.eval.metrics import recruitment_frontier

    truth, inst = frontier_truth(circular=False, strand="-")
    o = origins_of([(5_001, 5_200)])
    assert recruitment_frontier(o, o, truth, [inst]) == {("i1", "up"): 200, ("i1", "down"): 0}
    # circular: a read just before position 1 continues past the replicon end downstream of a gene near it
    from argextender.eval.truth import Instance

    truth, _ = frontier_truth(circular=True)
    near_end = Instance("i2", "pan_27", "r", 9_001, 9_900, "+")
    o = origins_of([(9_850, 10_049), (10_040, 10_199)])  # the second read wraps to positions 40-199
    fr = recruitment_frontier(o, o, truth, [near_end])
    assert fr[("i2", "down")] == 299 and fr[("i2", "up")] == 0
    o = origins_of([(150, 349)])  # after the origin: 250-449 bp downstream of the gene end
    assert recruitment_frontier(o, o, truth, [near_end], max_gap=300)[("i2", "down")] == 449
