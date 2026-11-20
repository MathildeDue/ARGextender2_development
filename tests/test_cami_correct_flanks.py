"""slurm/cami_correct_flanks.py: window rule (<= 5 differences per 100 bp), trailing trim, indels, stop reasons,
circular wrap, copies."""

from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "slurm"))

from cami_correct_flanks import (  # noqa: E402
    WIDE_KEYS,
    SideScore,
    Walk,
    combine,
    first_failure,
    rule_check,
    score,
    score_side,
    walk,
    wide_row,
)

from argextender.eval.refscore import Aln  # noqa: E402

TL = 100_000  # target length of the linear test sequence


def aln(cigar: str, strand: str = "+", q0: int = 0, t0: int = 1000, tl: int = TL, target: str = "G1") -> Aln:
    ops = [(int(n), op) for n, op in re.findall(r"(\d+)([=XID])", cigar)]
    qn = sum(n for n, op in ops if op in "=XI")
    tn = sum(n for n, op in ops if op in "=XD")
    eq = sum(n for n, op in ops if op == "=")
    return Aln("c1", q0 + qn + 1000, q0, q0 + qn, strand, target, tl, t0, t0 + tn, eq, qn + tn, cigar)


def right(cigar_flank: str, raw: int, contig: str | None = None, alns: list[Aln] | None = None, **kw) -> SideScore:
    """ARG = contig 1..100 aligned as 100=, flank to the right (boundary q = 99)."""
    a = aln("100=" + cigar_flank, **kw)
    seq = contig or "A" * (100 + raw + 1000)
    return score_side(a, alns or [a], seq, "right", 99, raw, "contig_end", False)


def w(ops: str, dels: list[int] | None = None, end: str = "") -> Walk:
    return Walk(list(ops), dels or [0] * len(ops), end)


# ---------------------------------------------------------------- window rule and trim


def test_window_allows_five_and_stops_at_six():
    five = "=" * 10 + "X" + ("=" * 10 + "X") * 4 + "=" * 45  # 100 bases, 5 mismatches
    assert len(five) == 100
    s = score(w(five + "=" * 100), 200, "contig_end", 200)
    assert (s.correct, s.reason, s.mismatches) == (200, "contig_end", 5)
    six = five[:-1] + "X"  # 6th difference in the first window: stop at its first difference
    s = score(w(six + "=" * 100), 200, "contig_end", 200)
    assert (s.correct, s.diverged, s.reason) == (10, 190, "divergence")


def test_fixed_windows_count_per_window():
    diffs = [0] * 97 + [1, 1, 1] + [1, 1, 1] + [0] * 97  # 6 differences straddling the boundary: 3 + 3
    assert first_failure(diffs, 100, 5) is None
    assert first_failure([0] * 100 + [1] * 6, 100, 5) == 100


def test_trailing_trim_mismatch_and_insertion():
    s = score(w("=====XI"), 7, "contig_end", 7)
    assert (s.correct, s.diverged, s.reason) == (5, 2, "contig_end")


def test_trim_keeps_deletion_between_matches_and_drops_one_after():
    s = score(w("====", [0, 0, 0, 1]), 4, "contig_end", 4)  # ===<D>=
    assert (s.correct, s.dels, s.identity) == (4, 1, 0.8)
    s = score(w("===X", [0, 0, 0, 1]), 4, "contig_end", 4)  # ===X with the deletion before X: outside
    assert (s.correct, s.dels) == (3, 0)


def test_trim_after_a_failing_window_steps_back_over_differences():
    ops = "=" * 98 + "XX" + "X" * 6  # window 2 fails at its first base (index 100); 98, 99 are trimmed
    s = score(w(ops), len(ops), "contig_end", len(ops))
    assert (s.correct, s.reason) == (98, "divergence")


# ---------------------------------------------------------------- indels on real alignments


def test_insertions_and_deletions_count_per_base():
    assert right("50=5I50=", 105).correct == 105  # 5 inserted bases: 5 differences
    s = right("50=6I50=", 106)
    assert (s.correct, s.reason) == (50, "divergence")
    s = right("50=5D50=", 100)  # 5 deleted reference bases on base 50
    assert (s.correct, s.dels, s.reason) == (100, 5, "contig_end")
    assert right("50=6D50=", 100).correct == 50


def test_deletion_right_after_the_last_flank_base_is_ignored():
    s = right("30=3D20=", 30)
    assert (s.correct, s.dels) == (30, 0)


# ---------------------------------------------------------------- stop reasons


def test_alignment_end_is_not_counted_as_incorrect():
    s = right("300=", 500)
    assert (s.correct, s.diverged, s.unaligned, s.unscored) == (300, 0, 200, 0)
    assert (s.reason, s.beyond) == ("alignment_end", "none")


def test_alignment_end_reports_what_aligns_beyond():
    a = aln("100=300=")
    other = Aln("c1", 2000, 400, 600, "+", "G2", TL, 5000, 5200, 200, 200, "200=")
    s = score_side(a, [a, other], "A" * 2000, "right", 99, 500, "contig_end", False)
    assert (s.reason, s.beyond, s.beyond_target, s.unaligned) == ("alignment_end", "other_sequence", "G2", 200)


def test_linear_reference_end_is_unscored():
    s = right("300=", 500, t0=TL - 400)  # 100 + 300 columns reach the target end
    assert (s.correct, s.unaligned, s.unscored, s.reason) == (300, 0, 200, "reference_end")


def test_scaffold_gap_stops_scoring():
    seq = "A" * 250 + "N" * 10 + "A" * 1000
    s = right("400=", 400, contig=seq)
    assert (s.correct, s.unscored, s.reason) == (150, 250, "scaffold_gap")


def test_divergence_before_alignment_end():
    s = right("100=10X190=", 500)
    assert (s.correct, s.diverged, s.unaligned, s.reason) == (100, 200, 200, "divergence")


def test_between_args_flank_reason():
    a = aln("100=50=")
    s = score_side(a, [a], "A" * 2000, "right", 99, 50, "between_args", False)
    assert (s.correct, s.reason) == (50, "next_arg")


def test_boundary_not_aligned_gives_zero_correct_alignment_end():
    a = aln("95=")  # the ARG's last 5 bases are not aligned
    s = score_side(a, [a], "A" * 2000, "right", 99, 50, "contig_end", False)
    assert (s.correct, s.unaligned, s.reason) == (0, 50, "alignment_end")


def test_minus_strand_left_flank_runs_with_the_target():
    # contig 0..299, ARG at contig 200..299; '-' alignment: target order = contig 299 -> 0
    a = Aln("c1", 300, 0, 300, "-", "G1", TL, 1000, 1300, 299, 300, "100=50=1X149=")
    s = score_side(a, [a], "A" * 300, "left", 200, 200, "contig_end", False)
    assert (s.correct, s.mismatches, s.reason) == (200, 1, "contig_end")


# ---------------------------------------------------------------- circular wrap


def test_circular_wrap_continues_at_the_sequence_start():
    L = 5000
    a = aln("100=200=", q0=0, t0=L - 300, tl=L, target="0NZ_P")  # reaches the end after 200 flank bases
    b = Aln("c1", 2000, 300, 600, "+", "0NZ_P", L, 2, 302, 300, 300, "300=")  # 2 reference bases skipped
    seq = "A" * 2000
    s = score_side(a, [a, b], seq, "right", 99, 500, "contig_end", True)
    assert (s.correct, s.dels, s.wraps, s.reason) == (500, 2, 1, "contig_end")
    s = score_side(a, [a, b], seq, "right", 99, 500, "contig_end", False)  # linear: unscored
    assert (s.correct, s.unscored, s.reason) == (200, 300, "reference_end")


def test_walk_junction_gap_counts_insertions():
    L = 5000
    a = aln("100=200=", q0=0, t0=L - 300, tl=L, target="0NZ_P")
    b = Aln("c1", 2000, 303, 600, "+", "0NZ_P", L, 0, 297, 297, 297, "297=")  # contig 300..302 skipped
    wk = walk(a, [a, b], "right", 99, 400, True)
    assert "".join(wk.ops[200:203]) == "III" and len(wk.ops) == 400


# ---------------------------------------------------------------- copies


def _row() -> dict[str, str]:
    return {
        "sample": "sample_0",
        "strategy": "S",
        "match_id": "CG_L1",
        "contig": "c1",
        "upstream_bp": "6000",
        "upstream_type": "contig_end",
    }


def test_copies_agree_or_differ():
    a = aln("100=")
    same = SideScore(correct=6000, reason="contig_end")
    out, copies = combine(_row(), "upstream", "left", [("L1", a, same), ("L2", a, same)], 5)
    assert (out["copy_check"], out["correct_bp"], out["correct_fraction"], copies) == ("agree", 6000, 1.0, [])
    other = SideScore(correct=5500, diverged=500, reason="divergence")
    out, copies = combine(_row(), "upstream", "left", [("L1", a, same), ("L2", a, other)], 5)
    assert out["copy_check"] == "differ" and out["stop_reason"] == "copies_differ"
    assert "correct_bp" not in out and "correct_fraction" not in out  # empty in the table, never 0
    assert (out["correct_bp_min"], out["correct_bp_max"]) == (5500, 6000)
    assert [c["locus"] for c in copies] == ["L1", "L2"]


def test_fraction_includes_unaligned_bases_and_totals_skip_differing_copies():
    a = aln("100=")
    part = SideScore(correct=300, unaligned=200, reason="alignment_end")
    row = {**_row(), "upstream_bp": "500", "downstream_bp": "100", "downstream_type": "contig_end"}
    up, _ = combine(row, "upstream", "left", [("L1", a, part)], 5)
    assert up["correct_fraction"] == 0.6
    down, _ = combine(row, "downstream", "right", [("L1", a, SideScore(correct=100, reason="contig_end"))], 5)
    keys = {k: "" for k in WIDE_KEYS}
    wide = wide_row({**row, **keys}, [up, down], 5)
    assert (wide["total_bp"], wide["total_correct_bp"], wide["total_correct_fraction"]) == (600, 400, 0.6667)
    diff, _ = combine(row, "downstream", "right", [("L1", a, part), ("L2", a, SideScore(correct=1))], 5)
    wide = wide_row({**row, **keys}, [up, diff], 5)
    assert "total_correct_bp" not in wide and wide["total_bp"] == 600


def test_independent_rule_check_agrees_on_real_walks():
    for cigar, raw in (("50=5I50=", 105), ("50=6I50=", 106), ("100=10X190=", 500), ("300=", 500), ("30=3D20=", 30)):
        s = right(cigar, raw)
        assert rule_check(s, raw)[0] == 0, cigar
    s = right("10=1X10=1X10=1X10=1X10=1X55=" + "100=", 200)  # exactly 5 differences in window 1
    assert rule_check(s, 200) == (0, 1, 0)
    s = right("10=1X10=1X10=1X10=1X10=1X10=1X44=", 100)
    assert rule_check(s, 100) == (0, 0, 6)
    s.correct += 1  # a wrong score is caught
    assert rule_check(s, 100)[0] > 0
