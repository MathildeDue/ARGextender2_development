"""Graph targets by Bandage anchors + NetworkX connected components (argextender.graph.graph_selection, D56).

The selection is tested on hand-made GFA and on the fixtures' real SPAdes 3.15.5 graphs; on every graph
it must equal the retired traversal (argextender.graph.archive.neighbourhood, policy `component`, D48).
The anchors here are given directly (Bandage itself: test_bandage_anchors, test_msg_workflow).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest

from argextender.eval.truth import read_fasta
from argextender.graph.archive.neighbourhood import find_arg_segments, neighbourhood
from argextender.graph.gfa import Graph, parse_gfa
from argextender.graph.graph_selection import GraphTargets, select_components, to_networkx, write_targets

DATA = Path(__file__).resolve().parent / "fixtures" / "data"
GRAPHS = DATA / "strain_graphs"
GENE = read_fasta(DATA / "panres2_filtered_subset_m2.fasta")["pan_27"]


def seg(n: int, k: int) -> str:
    return "".join("ACGT"[(i * k + i // 7) % 4] for i in range(n))


def gfa(tmp_path: Path, text: str) -> Graph:
    path = tmp_path / "g.gfa"
    path.write_text(text)
    return parse_gfa(path)


def multi_link(tmp_path: Path, b1a_depth: int = 9) -> Graph:
    """ARG -- {b1a | b1b} -- n2 -- outer (3 links away), a left flank, and a component without an ARG."""
    return gfa(
        tmp_path,
        f"S\targ\t{GENE}\tDP:f:20\nS\tleft\t{seg(400, 3)}\tDP:f:10\nS\tb1a\t{seg(150, 5)}\tDP:f:{b1a_depth}\n"
        f"S\tb1b\t{seg(150, 7)}\tDP:f:11\nS\tn2\t{seg(500, 11)}\tDP:f:10\nS\touter\t{seg(700, 13)}\tDP:f:10\n"
        f"S\tx1\t{seg(300, 17)}\tDP:f:4\nS\tx2\t{seg(200, 19)}\tDP:f:4\n"
        "L\tleft\t+\targ\t+\t87M\nL\targ\t+\tb1a\t+\t87M\nL\tb1b\t-\targ\t-\t87M\n"
        "L\tb1a\t+\tn2\t+\t87M\nL\tb1b\t+\tn2\t+\t87M\nL\tn2\t+\touter\t-\t87M\nL\tx1\t+\tx2\t+\t87M\n",
    )


# --- the selection ------------------------------------------------------------------------------------


def test_networkx_graph_has_one_node_per_segment_and_one_edge_per_linked_pair(tmp_path: Path) -> None:
    g = to_networkx(multi_link(tmp_path))
    assert sorted(g.nodes) == sorted(["arg", "left", "b1a", "b1b", "n2", "outer", "x1", "x2"])
    assert g.number_of_edges() == 7 and g.has_edge("arg", "b1b")  # orientation ignored (b1b- -> arg-)


def test_the_whole_anchored_component_is_selected(tmp_path: Path) -> None:
    sel = select_components(multi_link(tmp_path), ["arg"])
    assert sel.segments == ["arg", "b1a", "b1b", "left", "n2", "outer"]  # anchors, then distance, then name
    assert sel.roles == {"arg": "arg", **{s: "component" for s in ("b1a", "b1b", "left", "n2", "outer")}}
    assert sel.distance == {"arg": 0, "b1a": 1, "b1b": 1, "left": 1, "n2": 2, "outer": 3}
    assert sel.components_included == [
        {"segments": 6, "bp": len(GENE) + 400 + 150 + 150 + 500 + 700, "arg_segments": 1, "links": 6}
    ]
    assert (sel.excluded_components, sel.excluded_segments, sel.excluded_bp) == (1, 2, 500)
    # branching is recorded, never removed
    assert sel.branching_segments == ["arg", "n2"] and sel.max_end_degree == 2
    assert sel.branching_ends == {"arg": {"left": 1, "right": 2}} and sel.ambiguous


def test_segments_are_kept_regardless_of_length_or_distance(tmp_path: Path) -> None:
    # a 5-link chain ending in a 1 bp segment: everything connected to the anchor is a target
    chain = "".join(f"S\tc{i}\t{seg(300, 3 + i)}\n" for i in range(1, 5)) + "S\ttiny\tA\n"
    links = "L\tA\t+\tc1\t+\t0M\n" + "".join(f"L\tc{i}\t+\tc{i + 1}\t+\t0M\n" for i in range(1, 4))
    g = gfa(tmp_path, f"S\tA\t{GENE}\n{chain}{links}L\tc4\t+\ttiny\t+\t0M\n")
    sel = select_components(g, ["A"])
    assert sel.segments == ["A", "c1", "c2", "c3", "c4", "tiny"] and sel.distance["tiny"] == 5


def test_every_anchored_component_is_kept_and_the_others_excluded(tmp_path: Path) -> None:
    g = gfa(
        tmp_path,
        f"S\t1\t{seg(100, 3)}\nS\t2\t{seg(200, 5)}\nS\t3\t{seg(300, 7)}\nS\t4\t{seg(400, 11)}\nS\t5\t{seg(50, 13)}\n"
        "L\t1\t+\t2\t+\t0M\nL\t3\t+\t4\t-\t0M\n",
    )
    sel = select_components(g, ["4", "1"])
    assert sel.anchors == ["1", "4"] and sel.segments == ["1", "4", "2", "3"]
    assert [c["segments"] for c in sel.components_included] == [2, 2]  # largest component first
    assert (sel.excluded_components, sel.excluded_segments, sel.excluded_bp) == (1, 1, 50)
    assert sel.disconnected == []
    lone = select_components(g, ["5"])
    assert lone.segments == ["5"] and lone.disconnected == ["5"] and lone.excluded_components == 2


def test_no_anchor_selects_nothing_and_unknown_anchors_are_errors(tmp_path: Path) -> None:
    g = multi_link(tmp_path)
    sel = select_components(g, [])
    assert sel.segments == [] and sel.excluded_components == 2 and not sel.ambiguous
    with pytest.raises(ValueError, match="not in the graph"):
        select_components(g, ["nope"])


def test_bubbles_repeats_and_repeat_suspects_are_flagged(tmp_path: Path) -> None:
    # two parallel ARG segments between the same neighbours (an allele bubble)
    g = gfa(
        tmp_path,
        f"S\tL\t{seg(300, 3)}\nS\ta1\t{GENE}\nS\ta2\t{GENE[:-1]}T\nS\tR\t{seg(300, 5)}\n"
        "L\tL\t+\ta1\t+\t0M\nL\tL\t+\ta2\t+\t0M\nL\ta1\t+\tR\t+\t0M\nL\ta2\t+\tR\t+\t0M\n",
    )
    assert select_components(g, ["a1", "a2"]).bubbles == [("a1", "a2")]
    # a segment linked to both ends of the anchor (a repeat)
    g = gfa(tmp_path, f"S\tA\t{GENE}\nS\tr\t{seg(300, 3)}\nL\tA\t+\tr\t+\t0M\nL\tr\t+\tA\t+\t0M\n")
    assert select_components(g, ["A"]).repeats == ["r"]
    # depth >= 2x the median of the non-anchor segments: flagged, still selected
    sel = select_components(multi_link(tmp_path, b1a_depth=40), ["arg"])
    assert sel.repeat_suspects == ["b1a"] and "b1a" in sel.segments


def test_targets_are_the_segments_unchanged(tmp_path: Path) -> None:
    g = multi_link(tmp_path)
    sel = select_components(g, ["arg"])
    out = tmp_path / "t.fasta"
    write_targets(g, sel, out)
    records = read_fasta(out)
    assert list(records) == [f"seg_{s}_{sel.roles[s]}" for s in sel.segments]
    assert all(records[f"seg_{s}_{sel.roles[s]}"] == g.segments[s].sequence for s in sel.segments)  # never joined


def test_selection_is_deterministic(tmp_path: Path) -> None:
    runs = [select_components(multi_link(tmp_path), ["arg"]) for _ in range(3)]
    assert all(r == runs[0] for r in runs)


def test_graph_sources_need_bandage_and_seeds() -> None:
    assert GraphTargets("scaffolds").source == "scaffolds"
    with pytest.raises(ValueError, match="Bandage"):
        GraphTargets("strain-graph")
    with pytest.raises(ValueError, match="unknown target source"):
        GraphTargets("graph")


# --- equal to the retired traversal (D48) -------------------------------------------------------------


def retired(graph: Graph, anchors: list[str]) -> dict[str, Any]:
    """The retired component traversal's result for these anchors, in the new selection's terms."""
    from argextender.graph.archive.neighbourhood import ArgSegment

    hood = neighbourhood(graph, [ArgSegment(a, "x", 1.0, 1, 0, 1, 1, "+") for a in anchors], policy="component")
    return {
        "segments": hood.segments,
        "roles": hood.roles,
        "distance": hood.distance,
        "components": [{k: v for k, v in c.items() if k != "selected_segments"} for c in hood.components_included],
        "excluded": (hood.excluded_components, hood.excluded_segments, hood.excluded_bp),
        "branching": (hood.branching_segments, hood.max_end_degree, hood.branching_ends),
        "flags": (hood.bubbles, hood.repeats, hood.disconnected, hood.repeat_suspects, hood.ambiguous),
    }


def new(graph: Graph, anchors: list[str]) -> dict[str, Any]:
    sel = select_components(graph, anchors)
    return {
        "segments": sel.segments,
        "roles": sel.roles,
        "distance": sel.distance,
        "components": sel.components_included,
        "excluded": (sel.excluded_components, sel.excluded_segments, sel.excluded_bp),
        "branching": (sel.branching_segments, sel.max_end_degree, sel.branching_ends),
        "flags": (sel.bubbles, sel.repeats, sel.disconnected, sel.repeat_suspects, sel.ambiguous),
    }


@pytest.mark.parametrize("name", sorted(p.name for p in GRAPHS.glob("*.gfa")))
def test_equals_the_retired_traversal_on_the_fixture_graphs(name: str) -> None:
    g = parse_gfa(GRAPHS / name)
    seeds = [(n, s) for n, s in read_fasta(DATA / "panres2_filtered_subset_m2.fasta").items()]
    anchors = sorted({a.segment for a in find_arg_segments(g, seeds)})
    assert anchors, name
    assert new(g, anchors) == retired(g, anchors)
    for a in g.segments:  # and from every single segment as the anchor
        assert new(g, [a]) == retired(g, [a]), (name, a)


def test_equals_the_retired_traversal_on_hand_made_graphs(tmp_path: Path) -> None:
    g = multi_link(tmp_path, b1a_depth=40)
    for anchors in (["arg"], ["arg", "x1"], ["outer"], ["b1a", "b1b"], list(g.segments)):
        assert new(g, anchors) == retired(g, anchors), anchors


# --- checkpoints and manifests from before D56 ----------------------------------------------------------


def test_old_checkpoints_resume_only_if_they_mean_the_same_now() -> None:
    from argextender.config import upgrade_config

    old = {"target_source": "strain-graph", "graph_policy": "component", "graph_depth": 1, "graph_min_length": 0}
    # (every upgraded config also gains contig_end_bp's default, select_from scaffolds and no trusted
    # contigs: older checkpoints predate these settings)
    assert upgrade_config({**old, "graph_anchor_rule": "bandage-reduce"}) == {
        "target_source": "strain-graph",
        "contig_end_bp": 400,
        "select_from": "scaffolds",
        "trusted_contigs": False,
    }
    for retired_value in ({"graph_policy": "one-link"}, {"graph_anchor_rule": "legacy-match"}):
        with pytest.raises(ValueError, match="retired graph settings"):
            upgrade_config({**old, **retired_value})
    # scaffold-target runs never used the graph settings
    assert upgrade_config({"target_source": "scaffolds", "graph_anchor_rule": "legacy-match"}) == {
        "target_source": "scaffolds",
        "contig_end_bp": 400,
        "select_from": "scaffolds",
        "trusted_contigs": False,
    }


def test_the_anchor_rule_of_recorded_runs() -> None:
    from argextender.config import graph_anchor_rule

    assert graph_anchor_rule({"target_source": "scaffolds", "bandage_filters": None}) is None
    assert graph_anchor_rule({"target_source": "strain-graph", "graph_anchor_rule": "legacy-match"}) == "legacy-match"
    assert graph_anchor_rule({"target_source": "strain-graph", "bandage_filters": None}) == "bandage-reduce"  # D56
    assert graph_anchor_rule({"target_source": "strain-graph"}) == "seed-consistent"  # before D54
