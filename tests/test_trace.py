from __future__ import annotations

from pathlib import Path

from argextender.legacy.trace import parse_trace, write_rounds_tsv


def make_iter(root: Path, n: int, *, reads: int, rca: list[int], scaffolds: list[str] | None) -> None:
    d = root / f"iter_{n:03d}"
    d.mkdir(parents=True)
    (d / "target.tmp.target.index.fasta").write_text(">t1\nACGT\n>t2\nAC\n")
    (d / "recruit.tmp.target.reads").write_text("".join(f"r{i}\n" for i in range(reads)))
    header = "## method\tKMA\n# refSequence\t" + "\t".join(f"c{i}" for i in range(15)) + "\n"
    rows = "".join("x\t" + "\t".join(["0"] * 12) + f"\t{v}\t0\n" for v in rca)
    (d / "recruit.tmp.target.kma.mapstat").write_text(header + rows)
    if scaffolds is not None:
        (d / "spades.scaffolds.fasta").write_text("".join(f">s{i}\n{s}\n" for i, s in enumerate(scaffolds)))
        (d / "select.tmp.target.index.fasta").write_text(f">s0\n{scaffolds[0]}\n" if scaffolds else "")


def test_parse_trace_rows(tmp_path: Path) -> None:
    make_iter(tmp_path, 0, reads=10, rca=[3, 4], scaffolds=["ACGTA", "AC"])
    make_iter(tmp_path, 1, reads=0, rca=[], scaffolds=None)
    rows = parse_trace(tmp_path)
    assert [r.iteration for r in rows] == [0, 1]
    first, second = rows
    assert (first.target_seqs, first.target_bp) == (2, 6)
    assert (first.recruited_read_ids, first.readcount_aln) == (10, 7)
    assert (first.assembled, first.scaffolds, first.scaffold_bp) == (True, 2, 7)
    assert (first.selected_contigs, first.selected_bp) == (1, 5)
    assert (second.assembled, second.recruited_read_ids, second.selected_contigs) == (False, 0, 0)


def test_rounds_tsv(tmp_path: Path) -> None:
    make_iter(tmp_path / "iters", 0, reads=2, rca=[1], scaffolds=["A"])
    out = tmp_path / "rounds.tsv"
    write_rounds_tsv(parse_trace(tmp_path / "iters"), out)
    lines = out.read_text().splitlines()
    assert lines[0].split("\t")[:3] == ["iteration", "target_seqs", "target_bp"]
    assert len(lines) == 2
