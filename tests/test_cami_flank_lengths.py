"""slurm/cami_flank_lengths.py: flanks of hand-built contigs, and their sum against the base mask."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "slurm"))

from cami_flank_lengths import check_row, flank_rows, mask_flank_bp, merge_loci  # noqa: E402

from argextender.arg_hits import ArgHit  # noqa: E402


def hit(start: int, end: int, seed: str = "pan_1", strand: str = "+", cut5: bool = False, cut3: bool = False) -> ArgHit:
    n = 1000
    return ArgHit("c", n, seed, 900, 1.0, 1.0, 1, 900, start, end, strand, cut5, cut3, 0, 0, "complete")


def flanks(rows: list[dict]) -> list[tuple]:
    return [(r["locus_index"], r["flank_side"], r["flank_type"], r["flank_bp"], r["count_once"]) for r in rows]


def test_single_arg_excludes_the_gene():
    rows = flank_rows("c", 1000, [hit(101, 900)])
    assert flanks(rows) == [(1, "left", "contig_end", 100, 1), (1, "right", "contig_end", 100, 1)]
    assert (rows[0]["flank_start"], rows[0]["flank_end"]) == (1, 100)
    assert (rows[1]["flank_start"], rows[1]["flank_end"]) == (901, 1000)


def test_arg_at_contig_ends_gives_measured_zero_flanks():
    rows = flank_rows("c", 1000, [hit(1, 1000, cut5=True)])
    assert [r["flank_bp"] for r in rows] == [0, 0]
    assert [r["flank_start"] for r in rows] == ["", ""]
    assert [r["arg_cut_by_contig_end"] for r in rows] == [1, 0]  # complete at the right end


def test_truncation_side_follows_the_strand():
    rows = flank_rows("c", 1000, [hit(501, 1000, strand="-", cut5=True)])
    assert [r["arg_cut_by_contig_end"] for r in rows] == [0, 1]  # 5' end of a - strand gene is on the right


def test_overlapping_homolog_hits_are_one_locus():
    hits = [hit(101, 900, "pan_1"), hit(151, 850, "pan_2"), hit(800, 950, "pan_3")]
    assert len(merge_loci(hits)) == 1
    rows = flank_rows("c", 1000, hits)
    assert [r["flank_bp"] for r in rows] == [100, 50]
    assert rows[0]["all_arg_ids"] == "pan_1,pan_2,pan_3"
    assert (rows[0]["arg_start"], rows[0]["arg_end"]) == (101, 950)


def test_bases_between_args_appear_twice_and_count_once():
    hits = [hit(101, 300, "pan_1"), hit(401, 600, "pan_2"), hit(651, 800, "pan_3")]
    rows = flank_rows("c", 1000, hits)
    assert flanks(rows) == [
        (1, "left", "contig_end", 100, 1),
        (1, "right", "between_args", 100, 1),
        (2, "left", "between_args", 100, 0),
        (2, "right", "between_args", 50, 1),
        (3, "left", "between_args", 50, 0),
        (3, "right", "contig_end", 200, 1),
    ]
    assert sum(r["flank_bp"] for r in rows if r["count_once"]) == mask_flank_bp(1000, hits) == 450


def test_touching_args_stay_separate_with_a_zero_flank_between():
    rows = flank_rows("c", 1000, [hit(101, 300, "pan_1"), hit(301, 500, "pan_2")])
    assert flanks(rows)[1:3] == [(1, "right", "between_args", 0, 1), (2, "left", "between_args", 0, 0)]
    assert [r["arg_cut_by_contig_end"] for r in rows] == [0, 0, 0, 0]


def test_check_row():
    ok = {"status": "ok", "total_flank_bp": 100, "mask_flank_bp": 100, "contigs": 5, "contigs_with_arg": 4}
    ref = {"contigs": "5", "contigs_with_arg": "4", "total_flank_bp": "100", "correct_flank_bp": "80"}
    good, off = dict(ok), {**ok, "total_flank_bp": 99}
    check_row(good, {**ref, "unscored_bp": "20"})
    check_row(off, {**ref, "unscored_bp": "20"})
    assert good["check"] == "match"
    assert "total_flank_bp" in off["check"] and "rows_vs_mask" in off["check"]
    too_much = dict(ok)
    check_row(too_much, {**ref, "unscored_bp": "21"})
    assert too_much["check"] == "correct_plus_unscored_exceeds_total"
    missing = {"status": "no_run"}
    check_row(missing, None)
    assert missing["check"] == "no_data"
