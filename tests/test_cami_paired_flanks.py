"""slurm/cami_paired_flanks.py: context groups, projection, matching rules, flank pairing and primary rows."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "slurm"))

from cami_flank_lengths import flank_rows  # noqa: E402
from cami_paired_flanks import (  # noqa: E402
    AssembledArg,
    assembled_args,
    compare_flanks,
    context_groups,
    context_key,
    group_ids,
    match_arg,
    primary_rows,
    project,
    revcomp,
)

from argextender.arg_hits import ArgHit  # noqa: E402
from argextender.eval.refscore import Aln  # noqa: E402


def rand_seq(n: int, seed: int) -> str:
    import random

    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


# ---------------------------------------------------------------- context groups


def test_circular_rotations_share_a_context_and_linear_ones_do_not():
    plasmid = rand_seq(12_000, 1)
    gene = (1000, 1900)  # near the start: the upstream window wraps around
    rot = 3000
    rotated = plasmid[rot:] + plasmid[:rot]  # the gene now sits at 10000..10900
    s2 = gene[0] + len(plasmid) - rot
    k1 = context_key(plasmid, *gene, "+", circular=True, window=5000)
    k2 = context_key(rotated, s2, s2 + 900, "+", circular=True, window=5000)
    assert k1 == k2
    assert context_key(plasmid, *gene, "+", False, 5000) != context_key(rotated, s2, s2 + 900, "+", False, 5000)


def test_reverse_strand_copy_has_the_same_context():
    s = rand_seq(20_000, 2)
    rc = revcomp(s)
    # gene at 8001..9000 on + equals, on the reverse complement, 11001..12000 on -
    assert context_key(s, 8001, 9000, "+", False) == context_key(rc, 11001, 12000, "-", False)


def test_identical_gene_in_a_different_context_is_its_own_group():
    gene = rand_seq(900, 3)
    a = rand_seq(6000, 4) + gene + rand_seq(6000, 5)
    b = a[:2000] + ("A" if a[2000] != "A" else "C") + a[2001:]  # one SNP 4 kb upstream
    c = a  # identical sequence and context
    seqs = {"a": a, "b": b, "c": c}
    loci = [
        {"locus": f"L{i}", "accession": acc, "start": "6001", "end": "6900", "strand": "+"}
        for i, acc in enumerate("abc", 1)
    ]
    ctx, genes = context_groups(loci, seqs)
    assert ctx == {"L1": ("CG_L1", 2), "L2": ("L2", 1), "L3": ("CG_L1", 2)}
    assert {g for g, _ in genes.values()} == {"CG_L1"}


def test_group_ids_name_after_first_locus_in_order():
    assert group_ids({"L2": "x", "L1": "x", "L3": "y"}, ["L1", "L2", "L3"]) == {
        "L1": ("CG_L1", 2),
        "L2": ("CG_L1", 2),
        "L3": ("L3", 1),
    }


# ---------------------------------------------------------------- projection


def aln(contig="c", q0=0, q1=1000, strand="+", target="g", t0=0, t1=1000, matches=1000, cigar="1000=", length=1000):
    return Aln(contig, length, q0, q1, strand, target, 100_000, t0, t1, matches, q1 - q0, cigar)


def test_project_forward_with_indels():
    a = aln(q0=0, q1=1000, t0=5000, t1=5000 + 1000 - 10 + 5, cigar="400=10I300=5D290=")
    # contig 101..200 (0-based 100..199) -> genome 5100..5199 (0-based) -> 5101..5200
    assert project(a, 101, 200) == (5101, 5200)
    # contig 501..600: after the 10 bp insertion at contig 400..409 -> genome offset 490
    assert project(a, 501, 600) == (5000 + 490 + 1, 5000 + 589 + 1)
    # inside the insertion only: nothing aligned
    assert project(a, 402, 408) is None


def test_project_reverse_strand():
    a = aln(q0=0, q1=1000, strand="-", t0=0, t1=1000)
    # column i pairs contig 999 - i with genome i: contig 1..100 (0..99) -> genome 900..999 -> 901..1000
    assert project(a, 1, 100) == (901, 1000)


# ---------------------------------------------------------------- matching


def arg(start=101, end=900, contig="c") -> AssembledArg:
    return AssembledArg(contig, 1000, 1, "pan_1", "pan_1", "complete", "+", start, end)


LOCI = {"g": [(101, 900, "L1")], "h": [(101, 900, "L2")], "k": [(101, 900, "L3")]}


def test_single_placement_on_a_locus_is_matched():
    m = match_arg(arg(), [aln()], LOCI, {"L1": ("L1", 1)})
    assert (m.status, m.loci, m.placements) == ("matched", ["L1"], 1)


def test_exact_tie_within_one_context_group_is_matched():
    groups = {"L1": ("CG_L1", 2), "L2": ("CG_L1", 2)}
    m = match_arg(arg(), [aln(), aln(target="h")], LOCI, groups)
    assert (m.status, m.loci, m.groups) == ("matched", ["L1", "L2"], ["CG_L1"])


def test_tie_across_context_groups_is_ambiguous_but_a_better_placement_wins():
    groups = {"L1": ("L1", 1), "L2": ("L2", 1)}
    m = match_arg(arg(), [aln(), aln(target="h")], LOCI, groups)
    assert (m.status, m.groups) == ("ambiguous", ["L1", "L2"])
    m = match_arg(arg(), [aln(), aln(target="h", matches=999)], LOCI, groups)
    assert (m.status, m.loci) == ("matched", ["L1"])


def test_tie_with_a_placement_off_any_locus_is_ambiguous():
    m = match_arg(arg(), [aln(), aln(target="z")], LOCI, {"L1": ("L1", 1)})
    assert (m.status, m.without_locus) == ("ambiguous", 1)


def test_no_locus_and_unplaced():
    assert match_arg(arg(), [aln(target="z")], LOCI, {}).status == "no_locus"
    # alignment covering only half of the ARG
    assert match_arg(arg(), [aln(q0=500, q1=1000, t0=500, t1=1000, cigar="500=")], LOCI, {}).status == "unplaced"
    assert match_arg(arg(), [], LOCI, {}).status == "unplaced"


def test_locus_overlap_below_100_bp_is_no_locus():
    loci = {"g": [(850, 2000, "L1")]}  # 51 bp overlap with 101..900
    assert match_arg(arg(), [aln()], loci, {"L1": ("L1", 1)}).status == "no_locus"


# ---------------------------------------------------------------- flanks and primary rows


def hit(start, end, seed="pan_1", strand="+"):
    return ArgHit("c", 3000, seed, 900, 1.0, 1.0, 1, 900, start, end, strand, False, False, 0, 0, "complete")


def test_flank_rows_pair_into_args_with_strand_aware_up_and_down():
    rows = flank_rows("c", 3000, [hit(101, 900, strand="-"), hit(1201, 2000)])
    args = assembled_args(rows)
    assert [(x.start, x.end) for x in args] == [(101, 900), (1201, 2000)]
    f1, f2 = (x.flank_fields() for x in args)
    # first ARG on the - strand: upstream is the right side (to the next ARG), downstream the contig start
    assert (f1["upstream_bp"], f1["upstream_type"], f1["downstream_bp"], f1["downstream_type"]) == (
        300,
        "between_args",
        100,
        "contig_end",
    )
    assert (f2["upstream_bp"], f2["downstream_bp"]) == (300, 1000)


def test_compare_flanks_counts_differences_and_missing_rows():
    rows = flank_rows("c", 3000, [hit(101, 900)])
    ref = {(r["scaffold_id"], r["locus_index"], r["flank_side"]): {k: str(v) for k, v in r.items()} for r in rows}
    assert compare_flanks(rows, ref) == 0
    ref[("c", 1, "left")]["flank_bp"] = "99"
    ref[("d", 1, "left")] = dict(ref[("c", 1, "right")])
    assert compare_flanks(rows, ref) == 2


def row(match_id, up, down, occ, cm=1):
    return {
        "sample": "s",
        "strategy": "A",
        "match_id": match_id,
        "upstream_bp": up,
        "downstream_bp": down,
        "occurrence": occ,
        "cluster_match": cm,
    }


def test_primary_rows_take_the_longest_cluster_matched_occurrence():
    rows = [row("L1", 10, 10, 1), row("L1", 50, 0, 2), row("L1", 500, 500, 3, cm=0), row("L2", 5, 5, 1, cm=0)]
    out = primary_rows(rows)
    assert len(out) == 1  # L2 has no cluster-matched occurrence
    assert (out[0]["occurrence"], out[0]["occurrences_cluster_match"]) == (2, 2)
    # ties keep the first occurrence
    assert primary_rows([row("L1", 5, 5, 1), row("L1", 10, 0, 2)])[0]["occurrence"] == 1
