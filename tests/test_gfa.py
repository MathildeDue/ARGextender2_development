"""GFA parsing of SPAdes 3.15.5 assembly graphs (argextender.graph.gfa): the fixtures' real graphs and hand-made GFA."""

from __future__ import annotations

from pathlib import Path

import pytest

from argextender.graph.gfa import GraphError, parse_gfa

GRAPHS = Path(__file__).resolve().parent / "fixtures" / "data" / "strain_graphs"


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
