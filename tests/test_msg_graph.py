"""M-sg graph handling on real SPAdes 3.15.5 graphs of the synthetic fixtures and on hand-made GFA."""

from __future__ import annotations

from pathlib import Path

import pytest

from argextender.eval.truth import read_fasta
from argextender.graph.gfa import GraphError, parse_gfa
from argextender.graph.neighbourhood import find_arg_segments, neighbourhood, write_targets

DATA = Path(__file__).resolve().parent / "fixtures" / "data"
GRAPHS = DATA / "strain_graphs"
DB = read_fasta(DATA / "panres2_filtered_subset_m2.fasta")
SEED = [("pan_27", DB["pan_27"])]


# --- parsing --------------------------------------------------------------------------------


def test_parse_spades_strain_graph() -> None:
    g = parse_gfa(GRAPHS / "F3_round000_strain_graph.gfa")
    assert sorted(g.segments, key=int) == ["3", "5", "7", "9", "11"]
    assert len(g.links) == 4 and g.max_overlap == 87 and not g.paths and not g.header
    s = g.segments["11"]
    assert len(s.sequence) == 879 and s.depth == pytest.approx(23.5859) and s.kmer_count == 18680
    assert g.ends("11") == {"left": set(), "right": {("3", "right"), ("5", "right"), ("7", "left"), ("9", "left")}} or (
        len(g.ends("11")["left"]) == 2 and len(g.ends("11")["right"]) == 2
    )


def test_link_ends_follow_orientation(tmp_path: Path) -> None:
    gfa = tmp_path / "g.gfa"
    gfa.write_text("S\ta\tACGT\nS\tb\tACGT\nS\tc\tACGT\nL\ta\t+\tb\t+\t2M\nL\tc\t-\ta\t-\t2M\n")
    g = parse_gfa(gfa)
    assert g.ends("a") == {"left": set(), "right": {("b", "left"), ("c", "left")}}
    assert g.ends("b") == {"left": {("a", "right")}, "right": set()}
    # c- -> a- is a+ -> c+ read backwards: it joins a's right end to c's left end
    assert g.ends("c") == {"left": {("a", "right")}, "right": set()}


def test_final_graph_paths_are_parsed() -> None:
    g = parse_gfa(GRAPHS / "F4_round000_assembly_graph.gfa")
    assert len(g.paths) == 5 and all(len(p) == 1 for p in g.paths.values())


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("S\ta\tACGT\nL\ta\t+\tz\t+\t2M\n", "missing segments"),
        ("S\ta\tACGT\nS\ta\tACGT\n", "duplicate"),
        ("S\ta\tACGT\nS\tb\tACGT\nL\ta\t+\tb\t+\t2X\n", "unsupported overlap"),
        ("W\tsample\n", "unsupported GFA record"),
    ],
)
def test_malformed_graphs_are_rejected(tmp_path: Path, text: str, message: str) -> None:
    gfa = tmp_path / "bad.gfa"
    gfa.write_text(text)
    with pytest.raises(GraphError, match=message):
        parse_gfa(gfa)


def test_missing_graph_file(tmp_path: Path) -> None:
    with pytest.raises(GraphError, match="not found"):
        parse_gfa(tmp_path / "strain_graph.gfa")


# --- ARG segments and neighbourhoods on the fixtures' real graphs --------------------------------


def test_f3_two_contexts_branch_at_both_ends() -> None:
    g = parse_gfa(GRAPHS / "F3_round000_strain_graph.gfa")
    args = find_arg_segments(g, SEED)
    assert [(a.segment, a.partial, a.identity) for a in args] == [("11", False, 1.0)]
    hood = neighbourhood(g, args)
    assert hood.segments == ["11", "3", "5", "7", "9"]
    assert hood.branching_ends["11"] == {"left": 2, "right": 2}  # two contexts on each side
    assert hood.ambiguous and not hood.disconnected and not hood.bubbles and not hood.repeats


def test_neighbours_sharing_only_the_link_overlap_are_not_arg_segments() -> None:
    """Each flank segment shares one 87 bp k-mer overlap with the ARG segment (mostly gene sequence); not an ARG hit."""
    g = parse_gfa(GRAPHS / "F3_round000_strain_graph.gfa")
    arg = g.segments["11"].sequence
    comp = str.maketrans("ACGT", "TGCA")
    arg_ends = {arg[:87], arg[-87:], arg[:87].translate(comp)[::-1], arg[-87:].translate(comp)[::-1]}
    for flank in ("3", "5", "7", "9"):
        seq = g.segments[flank].sequence
        assert seq[:87] in arg_ends or seq[-87:] in arg_ends  # the shared k-mer
    assert {a.segment for a in find_arg_segments(g, SEED)} == {"11"}


def test_f4_allele_bubble_in_the_strain_graph_only() -> None:
    g = parse_gfa(GRAPHS / "F4_round000_strain_graph.gfa")
    args = find_arg_segments(g, SEED)
    assert sorted(a.segment for a in args) == ["11", "13", "15", "17"]
    assert all(a.partial for a in args)  # the gene is split over four segments
    covered = sorted((a.gene_start, a.gene_end) for a in args)
    assert covered[0][0] == 0 and covered[-1][1] == 876
    hood = neighbourhood(g, args)
    assert hood.bubbles == [("15", "17")]  # one branch per allele, between the shared parts 13 and 11
    assert [s for s in hood.segments if hood.roles[s] == "neighbour"] == ["3", "5", "7", "9"]
    # the flanks of both contexts attach to the shared parts, not to an allele branch
    assert hood.branching_ends["13"]["left"] + hood.branching_ends["13"]["right"] == 4
    final = parse_gfa(GRAPHS / "F4_round000_assembly_graph.gfa")
    assert [a.segment for a in find_arg_segments(final, SEED)] == ["23"]  # collapsed in the final graph


def test_f4_allele_seeds_mark_multi_seed_segments() -> None:
    g = parse_gfa(GRAPHS / "F4_round000_strain_graph.gfa")
    seeds = [("pan_27", DB["pan_27"]), ("pan_81", DB["pan_81"])]
    hood = neighbourhood(g, find_arg_segments(g, seeds))
    assert set(hood.multi_seed_segments) >= {"11", "13"}  # the shared parts carry both alleles


def test_f2_repeat_linked_to_both_ends() -> None:
    g = parse_gfa(GRAPHS / "F2_round003_strain_graph.gfa")
    args = find_arg_segments(g, SEED)
    assert [a.segment for a in args] == ["5"]
    hood = neighbourhood(g, args)
    assert hood.repeats == ["3"] and hood.segments == ["5", "3"] and hood.ambiguous


def test_targets_are_segments_unchanged_never_joined(tmp_path: Path) -> None:
    g = parse_gfa(GRAPHS / "F3_round000_strain_graph.gfa")
    hood = neighbourhood(g, find_arg_segments(g, SEED))
    out = tmp_path / "targets.fasta"
    write_targets(g, hood, out)
    records = read_fasta(out)
    assert list(records) == ["seg_11_arg", "seg_3_neighbour", "seg_5_neighbour", "seg_7_neighbour", "seg_9_neighbour"]
    assert all(records[f"seg_{s}_{hood.roles[s]}"] == g.segments[s].sequence for s in hood.segments)


# --- hand-made cases --------------------------------------------------------------------------


def chain(tmp_path: Path, extra: str = "") -> Path:
    gene = DB["pan_27"]
    gfa = tmp_path / "g.gfa"
    gfa.write_text(
        f"S\targ\t{gene}\nS\tn1\t{'ACGT' * 60}\nS\tn2\t{'TTGA' * 60}\nS\tfar\t{'GGCC' * 60}\nS\tshort\tACGTACGTAC\n"
        "L\tn1\t+\targ\t+\t0M\nL\targ\t+\tn2\t+\t0M\nL\tn2\t+\tfar\t+\t0M\nL\targ\t+\tshort\t+\t0M\n" + extra
    )
    return gfa


def test_depth_and_minimum_length(tmp_path: Path) -> None:
    g = parse_gfa(chain(tmp_path))
    args = find_arg_segments(g, SEED)
    assert neighbourhood(g, args).segments == ["arg", "n1", "n2", "short"]
    assert neighbourhood(g, args, min_length=100).segments == ["arg", "n1", "n2"]
    assert neighbourhood(g, args, depth=2).segments == ["arg", "n1", "n2", "short", "far"]  # by link distance


def test_disconnected_arg_segment(tmp_path: Path) -> None:
    gfa = tmp_path / "g.gfa"
    gfa.write_text(f"S\targ\t{DB['pan_27']}\nS\tother\t{'ACGT' * 60}\n")
    g = parse_gfa(gfa)
    hood = neighbourhood(g, find_arg_segments(g, SEED))
    assert hood.segments == ["arg"] and hood.disconnected == ["arg"] and not hood.ambiguous


def test_no_arg_segment(tmp_path: Path) -> None:
    gfa = tmp_path / "g.gfa"
    gfa.write_text(f"S\tother\t{'ACGT' * 300}\n")
    g = parse_gfa(gfa)
    assert find_arg_segments(g, SEED) == [] and neighbourhood(g, []).segments == []


# --- KMA-based ARG-segment detection (argextender.graph.kma_segments) ------------------------


def test_kma_sam_detection_on_the_f4_strain_graph() -> None:
    from argextender.graph.kma_segments import arg_alignments, parse_sam

    sam = GRAPHS / "F4_round000_segments_vs_pan27_pan81.kma1.6.18.sam"
    g = parse_gfa(GRAPHS / "F4_round000_strain_graph.gfa")
    alignments = {a.query: a for a in parse_sam(sam)}
    assert set(alignments) == {"3", "5", "7", "9", "11", "13", "15", "17"}
    kept = {a.query for a in arg_alignments(list(alignments.values()), g.max_overlap)}
    assert kept == {"11", "13", "15", "17"}  # the flanks' 87 bp overlap alone is not an ARG hit
    a15 = alignments["15"]
    assert (a15.matches, a15.mismatches, a15.identity) == (174, 1, pytest.approx(174 / 175))  # the allele branch
    # KMA 1.6.18 leaves the flag at 0 although SEQ is reverse-complemented: strand comes from SEQ
    assert not a15.reverse and a15.strand(g.segments["15"].sequence) == "-"
    assert alignments["9"].strand(g.segments["9"].sequence) == "+"


def test_local_window_trims_unrelated_flank() -> None:
    from argextender.graph.kma_segments import best_window, cigar_ops

    # 400 matching bases, then an unrelated tail forced into the alignment (mismatches and gaps)
    ops = cigar_ops("400=" + "1X2=3I1X1D" * 40)
    i, j = best_window(ops) or (0, 0)
    assert (i, j) == (0, 400)
    # isolated mismatches or a short indel inside a gene do not split it (window identity stays >= 90%)
    assert best_window(cigar_ops("300=1X300=3I276=")) == (0, 880)
    assert best_window(cigar_ops("5X")) is None


def test_cigar_with_plain_m_is_refused(tmp_path: Path) -> None:
    from argextender.graph.kma_segments import parse_cigar

    with pytest.raises(ValueError, match="uses M"):
        parse_cigar("100M")
    with pytest.raises(ValueError, match="bad CIGAR"):
        parse_cigar("10=Z")


# --- whole-component policy (plan D48) ---------------------------------------------------------


def multi_link_graph(tmp_path: Path) -> Path:
    """ARG -- {b1a | b1b} -- n2 -- outer (the outermost genuine flank, 3 links away), plus a disconnected pair.

    The two first-link segments are alternative branches (a bubble) that rejoin at n2; the left side has its
    own flank. Links are written in both orientations on purpose.
    """
    gene = DB["pan_27"]
    seg = lambda n, seed: "".join("ACGT"[(i * seed + i // 7) % 4] for i in range(n))  # noqa: E731
    gfa = tmp_path / "multi.gfa"
    gfa.write_text(
        f"S\targ\t{gene}\tDP:f:20\n"
        f"S\tleft\t{seg(400, 3)}\tDP:f:10\n"
        f"S\tb1a\t{seg(150, 5)}\tDP:f:9\n"
        f"S\tb1b\t{seg(150, 7)}\tDP:f:11\n"
        f"S\tn2\t{seg(500, 11)}\tDP:f:10\n"
        f"S\touter\t{seg(700, 13)}\tDP:f:10\n"
        f"S\tx1\t{seg(300, 17)}\tDP:f:4\n"
        f"S\tx2\t{seg(200, 19)}\tDP:f:4\n"
        "L\tleft\t+\targ\t+\t87M\n"
        "L\targ\t+\tb1a\t+\t87M\n"
        "L\tb1b\t-\targ\t-\t87M\n"  # = arg+ -> b1b+
        "L\tb1a\t+\tn2\t+\t87M\n"
        "L\tb1b\t+\tn2\t+\t87M\n"
        "L\tn2\t+\touter\t-\t87M\n"
        "L\tx1\t+\tx2\t+\t87M\n"
    )
    return gfa


def test_component_and_one_link_select_different_targets(tmp_path: Path) -> None:
    g = parse_gfa(multi_link_graph(tmp_path))
    args = find_arg_segments(g, SEED)
    assert [a.segment for a in args] == ["arg"]
    one = neighbourhood(g, args, policy="one-link")
    comp = neighbourhood(g, args, policy="component")
    assert one.segments == ["arg", "b1a", "b1b", "left"]
    assert comp.segments == ["arg", "b1a", "b1b", "left", "n2", "outer"]  # both branches and the outermost flank
    assert comp.distance == {"arg": 0, "b1a": 1, "b1b": 1, "left": 1, "n2": 2, "outer": 3}
    assert {comp.roles[s] for s in comp.segments[1:]} == {"component"}
    # the disconnected pair is excluded and counted; one-link also leaves n2 and outer of the ARG component out
    assert (comp.excluded_components, comp.excluded_segments, comp.excluded_bp) == (1, 2, 500)
    assert (one.excluded_components, one.excluded_segments, one.excluded_bp) == (1, 4, 1700)
    assert comp.components_included == [
        {"segments": 6, "bp": 876 + 400 + 150 + 150 + 500 + 700, "arg_segments": 1, "selected_segments": 6, "links": 6}
    ]
    # branching is recorded, never removed: arg has two links at its right end, n2 two at its left
    assert comp.branching_segments == ["arg", "n2"] and comp.max_end_degree == 2


def test_component_policy_is_deterministic(tmp_path: Path) -> None:
    gfa = multi_link_graph(tmp_path)
    runs = [
        neighbourhood(parse_gfa(gfa), find_arg_segments(parse_gfa(gfa), SEED), policy="component") for _ in range(3)
    ]
    assert all(r.segments == runs[0].segments and r.distance == runs[0].distance for r in runs)


def test_component_targets_are_unchanged_segments(tmp_path: Path) -> None:
    g = parse_gfa(multi_link_graph(tmp_path))
    hood = neighbourhood(g, find_arg_segments(g, SEED), policy="component")
    out = tmp_path / "t.fasta"
    write_targets(g, hood, out)
    records = read_fasta(out)
    assert list(records) == [f"seg_{s}_{hood.roles[s]}" for s in hood.segments]
    assert all(records[f"seg_{s}_{hood.roles[s]}"] == g.segments[s].sequence for s in hood.segments)  # never joined


def test_repeat_suspects_are_flagged_not_removed(tmp_path: Path) -> None:
    gfa = multi_link_graph(tmp_path)
    gfa.write_text(gfa.read_text().replace("\tDP:f:9\n", "\tDP:f:40\n"))  # b1a at 4x the component's median depth
    g = parse_gfa(gfa)
    hood = neighbourhood(g, find_arg_segments(g, SEED), policy="component")
    assert hood.repeat_suspects == ["b1a"] and "b1a" in hood.segments


def test_f6_off_target_components_are_excluded_and_counted() -> None:
    g = parse_gfa(GRAPHS / "F6_round025_strain_graph.gfa")
    hood = neighbourhood(g, find_arg_segments(g, SEED), policy="component")
    assert hood.segments == ["7"]  # the ARG context only
    assert (hood.excluded_components, hood.excluded_segments, hood.excluded_bp) == (2, 2, 3264 + 1182)


@pytest.mark.parametrize(
    "name", ["F3_round000_strain_graph.gfa", "F4_round000_strain_graph.gfa", "F2_round003_strain_graph.gfa"]
)
def test_policies_agree_on_the_small_fixture_graphs(name: str) -> None:
    """In these 1-8 segment graphs one link already reaches the whole ARG component (as the inventory found)."""
    g = parse_gfa(GRAPHS / name)
    args = find_arg_segments(g, SEED)
    assert set(neighbourhood(g, args, policy="component").segments) == set(neighbourhood(g, args).segments)


# --- recruitment anchors vs candidate ARG hits (kma_segments.anchor_call) --------------------

ANCHORS = Path(__file__).parent / "fixtures" / "data" / "anchor_criteria"


def anchor_labels() -> dict[str, str]:
    from argextender.graph.kma_segments import anchor_call, parse_sam

    calls = {a.query: anchor_call(a, 87) for a in parse_sam(ANCHORS / "cases_vs_27genes.kma1.6.18.sam", local=False)}
    return {q: "anchor" if c.anchor else "reject" for q, c in calls.items()}


def test_anchor_criterion_matches_every_labelled_case() -> None:
    expected = dict(line.split("\t") for line in (ANCHORS / "expected.tsv").read_text().splitlines()[1:])
    got = anchor_labels()
    wrong = {
        c: (e, got.get(c, "reject")) for c, e in expected.items() if e != "undecided" and got.get(c, "reject") != e
    }
    assert wrong == {}


def test_f6_homolog_is_a_candidate_but_not_an_anchor() -> None:
    from argextender.graph.kma_segments import anchor_call, parse_sam

    alignments = {a.query: a for a in parse_sam(ANCHORS / "cases_vs_27genes.kma1.6.18.sam", local=False)}
    homolog = anchor_call(alignments["F6_round025_seg5"], 87)
    assert homolog.candidate and not homolog.anchor  # the 90% homolog: a >= 90% local window, divergent overall
    assert homolog.substitution_identity == pytest.approx(0.8995) and homolog.related_bp == 876
    arg = anchor_call(alignments["F6_round025_seg7"], 87)
    assert arg.candidate and arg.anchor and arg.substitution_identity == 1.0


def test_anchor_keeps_partials_reverse_indels_and_allele_branches() -> None:
    labels = anchor_labels()
    for case in (
        "partial_5prime_400",
        "partial_3prime_reverse",
        "short_120",
        "insertion_30bp",
        "deletion_30bp",
        "indels_near_ends",
        "allele_pan_81",
        "F4_round000_seg15",  # the two 175 bp allele branches of the F4 bubble
        "F4_round000_seg17",
    ):
        assert labels[case] == "anchor", case
    for case in ("F4_round000_seg3", "overlap_87_only", "short_95", "homolog_95pct", "substitutions_5pct_random"):
        assert labels.get(case, "reject") == "reject", case


def test_anchor_window_trims_forced_flank_but_not_divergence() -> None:
    from argextender.graph.kma_segments import SamAlignment, anchor_call

    def aln(cigar: str) -> SamAlignment:
        return SamAlignment("q", "pan_27", False, 0, 0, 0, 0, 0, 0, 0, 0, "", cigar)

    # 400 identical bases, then unrelated flank KMA forced past the gene end: the flank is trimmed
    flank = anchor_call(aln("400=" + "1X1=2I1X1D" * 40), 87)
    assert flank.anchor and flank.related_bp == 400 and (flank.related_start, flank.related_end) == (0, 400)
    # a 90% homolog (a mismatch every 10 bp) is kept whole and rejected, though it has 9-bp-perfect stretches
    homolog = anchor_call(aln("9=1X" * 87), 87)
    assert not homolog.anchor and homolog.related_bp == 869  # the trailing mismatch is trimmed
    assert homolog.substitution_identity == pytest.approx(0.901)
    # a 30 bp insertion does not count against an otherwise identical allele
    assert anchor_call(aln("400=30I446="), 87).anchor
