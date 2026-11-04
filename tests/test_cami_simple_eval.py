"""slurm/cami_simple_eval.py on the synthetic A/B/C pilot (stand-in tools) with a CAMI-shaped truth."""

from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

import pytest
from test_abc_compare import ARM_SETTINGS, CLUSTERS, MINIMAP2, SC, cami_truth, pilot  # noqa: F401  (pilot is a fixture)

from argextender.eval.legacy_score import read_clusters


@pytest.mark.skipif(not MINIMAP2.is_file(), reason="pinned minimap2 (argextender-eval) not installed")
def test_simple_evaluation(pilot: dict[str, Path], tmp_path: Path) -> None:  # noqa: F811
    root = tmp_path / "truth_root"
    root.mkdir()
    (root / SC).symlink_to(cami_truth(pilot["fixtures"] / SC, tmp_path / "t"))
    meta = tmp_path / "PanGenes.tsv"
    meta.write_text(
        "PanGene\tmember_of_PanGeneCluster\n" + "".join(f"{g}\t{c}\n" for g, c in read_clusters(CLUSTERS).items())
    )
    script = Path(__file__).resolve().parents[1] / "slurm" / "cami_simple_eval.py"
    args = [sys.executable, str(script), "--bench", str(pilot["runs"]), "--sample", SC, "--truth-root", str(root)]
    args += ["--panres-meta", str(meta), "--minimap2", str(MINIMAP2), "--threads", "2", "--out", str(tmp_path / "e")]
    res = subprocess.run(args, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-3000:]
    rows = {r["strategy"]: r for r in csv.DictReader((tmp_path / "e" / "simple.tsv").open(), delimiter="\t")}
    assert set(rows) == set(ARM_SETTINGS)
    for r in rows.values():
        assert r["status"] == "ok" and int(r["contigs"]) > 0 and int(r["n50"]) > 0
        flank, correct, unscored = int(r["total_flank_bp"]), int(r["correct_flank_bp"]), int(r["unscored_bp"])
        assert 0 < flank < int(r["output_bp"]) and 0 <= correct <= flank - unscored
        assert float(r["wall_h"]) >= 0
    assert not list((tmp_path / "e").glob("*.mmi"))  # the genome index is removed
    again = subprocess.run(args, capture_output=True, text=True)
    assert again.returncode != 0 and "already holds an evaluation" in again.stderr


def test_flank_bases_are_counted_once_on_contigs_with_two_genes() -> None:
    """Two genes on one contig: the stretch between them is on both genes' sides but counted once."""
    from types import SimpleNamespace as NS

    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "slurm"))
    from cami_simple_eval import flank_bases

    # contig of 1,000 bp: gene A at 100-199, gene B at 600-699 (0-based, half-open), both + / +
    contigs = {"c": "A" * 1000}
    spans = {"c": [(101, 200), (601, 700)]}  # 1-based inclusive, as arg_hits reports them
    fwd = NS(strand="+")

    def x(q0: int, q1: int, up: tuple[int, int, int], down: tuple[int, int, int]) -> NS:
        side = lambda c, i, u: NS(correct=c, incorrect=i, unscored=u)  # noqa: E731
        return NS(contig="c", locus=fwd, aln=fwd, gene_q0=q0, gene_q1=q1, up=side(*up), down=side(*down))

    # A: 100 bp correct upstream; downstream 400 correct (to B) then 400 incorrect
    # B: upstream 600 correct (over A to the start), downstream 250 correct then 50 unscored
    chosen = [x(100, 200, (100, 0, 0), (400, 400, 0)), x(600, 700, (600, 0, 0), (250, 0, 50))]
    total, correct, unscored = flank_bases(contigs, spans, chosen)
    assert total == 800  # 1,000 bp minus two 100 bp genes
    assert correct == 100 + 400 + 250  # start..A, A..B (once), B..+250
    assert unscored == 50
    # the per-side sum the old evaluation reports would be 1,350 here, more than the flank
    assert 100 + 400 + 600 + 250 > total
