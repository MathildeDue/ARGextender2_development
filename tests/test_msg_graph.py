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
    assert neighbourhood(g, args, depth=2).segments == ["arg", "far", "n1", "n2", "short"]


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
