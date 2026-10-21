from __future__ import annotations

import csv
from pathlib import Path

from make_fixture import DB_SUBSET, FixtureSpec, make_fixture, read_fasta, revcomp, sha256


def test_same_seed_gives_identical_files(tmp_path: Path) -> None:
    a = make_fixture(tmp_path / "a")
    b = make_fixture(tmp_path / "b")
    assert {k: sha256(p) for k, p in a.items()} == {k: sha256(p) for k, p in b.items()}


def test_different_seed_changes_reads(tmp_path: Path) -> None:
    a = make_fixture(tmp_path / "a")
    b = make_fixture(tmp_path / "b", FixtureSpec(seed=1))
    assert sha256(a["read_1"]) != sha256(b["read_1"])


def test_committed_fixture_matches_generator(tmp_path: Path, fixture1: dict[str, Path]) -> None:
    fresh = make_fixture(tmp_path / "fresh")
    for role in ("reference", "read_1", "read_2", "singletons", "singletons_empty", "truth"):
        assert sha256(fresh[role]) == sha256(fixture1[role]), role


def test_truth_coordinates_hold_the_arg(fixture1: dict[str, Path]) -> None:
    with fixture1["truth"].open() as handle:
        (truth,) = list(csv.DictReader(handle, delimiter="\t"))
    replicon = next(iter(read_fasta(fixture1["reference"]).values()))
    arg = read_fasta(DB_SUBSET)[truth["arg_id"]]
    start, end = int(truth["start"]), int(truth["end"])
    region = replicon[start - 1 : end]
    assert len(replicon) == int(truth["replicon_len"])
    assert region == (arg if truth["strand"] == "+" else revcomp(arg))


def test_reads_are_paired_and_error_free(fixture1: dict[str, Path]) -> None:
    replicon = next(iter(read_fasta(fixture1["reference"]).values()))
    both = replicon + "N" + revcomp(replicon)
    r1 = fixture1["read_1"].read_text().splitlines()
    r2 = fixture1["read_2"].read_text().splitlines()
    assert len(r1) == len(r2) > 0
    for i in range(0, len(r1), 4 * 97):  # a sample of records
        assert r1[i].removesuffix("/1") == r2[i].removesuffix("/2")
        assert r1[i + 1] in both and r2[i + 1] in both
        assert len(r1[i + 1]) == len(r1[i + 3]) == 150


def test_db_subset_has_20_genes_including_the_arg() -> None:
    genes = read_fasta(DB_SUBSET)
    assert len(genes) == 20
    assert "pan_27" in genes
