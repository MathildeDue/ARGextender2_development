"""Checks of the V1 experiment's own truth (read coordinates, overlaps, identities)."""

from __future__ import annotations

import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments" / "v1"))

from v1_kma import Intervals, overlap_bin, rand_seq, revcomp, simulate_pairs, with_identity  # noqa: E402


def test_simulated_reads_match_their_coordinates() -> None:
    genome = rand_seq(random.Random(0), 5_000)
    reads = simulate_pairs(random.Random(1), {"g": genome}, "q")
    assert reads
    for r in reads:
        region = genome[r.start : r.end]
        assert r.seq in (region, revcomp(region))
        assert r.end - r.start == 150
    mates = {r.name.split("/")[0] for r in reads}
    assert len(mates) * 2 == len(reads)


def test_max_overlap_with_any_single_template() -> None:
    iv = Intervals([("g", 100, 250), ("g", 240, 390), ("h", 0, 50)])
    assert iv.max_overlap("g", 0, 150) == 50
    assert iv.max_overlap("g", 200, 350) == 110  # 240-350 with the second template
    assert iv.max_overlap("g", 400, 550) == 0
    assert iv.max_overlap("x", 0, 150) == 0


def test_overlap_bins() -> None:
    assert [overlap_bin(x) for x in (0, 1, 19, 20, 37, 38, 49, 50, 74, 75, 149, 150)] == [
        "0",
        "1-19",
        "1-19",
        "20-37",
        "20-37",
        "38-49",
        "38-49",
        "50-74",
        "50-74",
        "75-149",
        "75-149",
        ">=150",
    ]


def test_paralog_identity_is_exact() -> None:
    seq = rand_seq(random.Random(2), 3_000)
    copy = with_identity(random.Random(3), seq, 0.9)
    assert sum(a != b for a, b in zip(seq, copy, strict=True)) == 300
