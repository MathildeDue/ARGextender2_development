"""Reference-genome contig scoring (argextender.eval.refscore) with the pinned minimap2 on synthetic genomes.

Every contig is cut from known genomes (or made chimeric / mutated at known places), so each expected
correct, incorrect and unscored length is exact.
"""

from __future__ import annotations

import random
import subprocess
from pathlib import Path

import pytest

from argextender.eval.align import revcomp
from argextender.eval.refscore import MINIMAP2_CONTIGS, Locus, assess, parse_paf, per_locus, summary

MINIMAP2 = Path("/hpc/projects/2026/unseenbio/ARGprofiler2-envs/argextender-eval/bin/minimap2")
pytestmark = pytest.mark.skipif(not MINIMAP2.is_file(), reason="pinned minimap2 (argextender-eval) not installed")

rng = random.Random(11)


def rand(n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(s: str, positions: list[int]) -> str:
    x = list(s)
    for p in positions:
        x[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[x[p]]
    return "".join(x)


GENE = rand(900)
A = rand(8000) + GENE + rand(11100)  # gene at 8001-8900 (+)
B = rand(5000) + GENE + rand(14100)  # an identical copy, other contexts, at 5001-5900
C = rand(3000) + GENE + rand(300)  # a short draft sequence: only 300 bp after the gene
D = rand(4000) + GENE + rand(1500) + GENE + rand(4000)  # tandem copies at 4001-4900 and 6401-7300
TAIL = rand(400)
E = rand(2000) + GENE + C[3900:4200] + TAIL  # like seqC's copy, but its sequence continues where seqC ends
FOREIGN = mutate(TAIL[:200], list(range(200)))  # differs from seqE's continuation at every base
U, X = rand(1000), rand(2000)
F = U + GENE + X[:300]  # a copy whose draft sequence ends 300 bp after the gene
G = U + GENE + X + rand(500)  # the same context, continuing
LOCI = [
    Locus("LA", "seqA", 8001, 8900, "+", "cl1", "assigned", True, True, 8000, 11100, 5000, 5000, 1.0),
    Locus("LB", "seqB", 5001, 5900, "+", "cl1", "assigned", True, True, 5000, 14100, 0, 0, 0.95, True),
    Locus("LC", "seqC", 3001, 3900, "+", "cl1", "assigned", True, False, 3000, 300, 5000, 5000, 1.0),
    Locus("LE", "seqE", 2001, 2900, "+", "cl1", "assigned", True, False, 2000, 700, 0, 0, 1.0),
    Locus("LF", "seqF", 1001, 1900, "+", "cl1", "assigned", True, False, 1000, 300, 0, 0, 1.0),
    Locus("LG", "seqG", 1001, 1900, "+", "cl1", "assigned", True, False, 1000, 2500, 0, 0, 1.0),
    Locus("LD1", "seqD", 4001, 4900, "+", "cl1", "assigned", True, False, 4000, 5500, 0, 0, 1.0),
    Locus("LD2", "seqD", 6401, 7300, "+", "cl1", "assigned", True, False, 6400, 4000, 0, 0, 1.0),
]


def contigs() -> dict[str, str]:
    up, down = A[6000:8000], A[8900:10400]  # 2,000 bp upstream, 1,500 bp downstream
    dn = A[8900:10900]
    return {
        "exact": up + GENE + down,
        "exact_rc": revcomp(up + GENE + down),
        "chimera": GENE + A[8900:9900] + rand(800),  # 1,000 bp correct, then 800 bp foreign
        "subs": GENE + mutate(dn, [150, 520, 560]),  # window 500-599 has 2 differences: breakpoint at 520
        "subs_ok": GENE + mutate(dn, [150, 450, 1250]),  # one difference per window: all correct
        "ngap": GENE + A[8900:9900] + "N" * 50 + A[9950:10450],
        "copy_b": GENE + B[5900:7100],  # follows the copy in genome B
        # 300 bp to the end of seqC, then 200 bp beyond it (differing from seqE's continuation at every base)
        "ref_end": GENE + C[3900:4200] + FOREIGN,
        "indel1": GENE + dn[:700] + dn[703:],  # a 3 bp deletion: one difference, the window passes
        "indel2": GENE + dn[:700] + dn[703:740] + dn[742:],  # two deletions in one window: breakpoint
        "no_arg": rand(3000),
        "tandem": D[3000:8300],  # 1,000 bp + gene + 1,500 bp + gene + 1,000 bp
        # seqG's context with two substitutions in one window at 120 and 150: the same correct flank on seqF
        # and seqG, but only seqG holds the rest of the contig
        "subs_copy": U[500:] + GENE + mutate(X[:2000], [120, 150]),
        "end_tie": C[2500:3000]
        + GENE
        + C[3900:4200]
        + FOREIGN,  # = seqC to its end, then foreign  # 1,000 bp + gene + 1,500 bp + gene + 1,000 bp
    }


@pytest.fixture(scope="module")
def scored(tmp_path_factory: pytest.TempPathFactory) -> tuple[dict[str, object], dict[str, str], list[str]]:
    d = tmp_path_factory.mktemp("refscore")
    (d / "genomes.fa").write_text(
        f">seqA\n{A}\n>seqB\n{B}\n>seqC\n{C}\n>seqD\n{D}\n>seqE\n{E}\n>seqF\n{F}\n>seqG\n{G}\n"
    )
    cs = contigs()
    (d / "contigs.fa").write_text("".join(f">{k}\n{v}\n" for k, v in cs.items()))
    out = subprocess.run(
        [str(MINIMAP2), *MINIMAP2_CONTIGS, str(d / "genomes.fa"), str(d / "contigs.fa")],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    chosen, off = assess(parse_paf(out.splitlines()), cs, LOCI)
    by_contig = {}
    for x in chosen:
        by_contig.setdefault(x.contig, []).append(x)
    return (
        {k: v[0] for k, v in by_contig.items()} | {f"{k}#{x.locus.id}": x for k, v in by_contig.items() for x in v},
        cs,
        off,
    )


def sides(x: object) -> tuple[tuple[int, int, int], tuple[int, int, int]]:
    return (x.up.correct, x.up.incorrect, x.up.unscored), (x.down.correct, x.down.incorrect, x.down.unscored)  # type: ignore[attr-defined]


def test_exact_flanks_both_orientations(scored: tuple) -> None:
    got, _, _ = scored
    for name in ("exact", "exact_rc"):
        x = got[name]
        assert x.locus.id == "LA" and sides(x) == ((2000, 0, 0), (1500, 0, 0)), name
        assert x.instance_recovered and not x.up.join and not x.down.join


def test_chimera_is_an_incorrect_join(scored: tuple) -> None:
    x = scored[0]["chimera"]
    assert sides(x)[1] == (1000, 800, 0) and x.down.join and x.down.reason == "join (alignment ends)"


def test_substitution_windows(scored: tuple) -> None:
    got = scored[0]
    assert sides(got["subs"])[1] == (520, 2000 - 520, 0)
    assert sides(got["subs_ok"])[1] == (2000, 0, 0)


def test_indels_count_as_differences(scored: tuple) -> None:
    got = scored[0]
    assert sides(got["indel1"])[1] == (1997, 0, 0)
    x = got["indel2"]
    assert x.down.join and 700 <= x.down.correct <= 740 and x.down.correct + x.down.incorrect == 1995


def test_scaffold_gap_and_sequence_end_are_unscored(scored: tuple) -> None:
    got = scored[0]
    assert sides(got["ngap"])[1] == (1000, 0, 550)
    x = got["ref_end"]
    assert x.locus.id == "LC" and sides(x)[1] == (300, 0, 200) and x.down.reason == "genome sequence end"


def test_identical_copy_is_credited_to_the_occurrence_it_follows(scored: tuple) -> None:
    x = scored[0]["copy_b"]
    assert x.locus.id == "LB" and sides(x)[1] == (1200, 0, 0)


def test_contig_without_arg_is_off_target(scored: tuple) -> None:
    got, cs, off = scored
    assert off == ["no_arg"] and "no_arg" not in got


def test_summary_counts_each_locus_once(scored: tuple) -> None:
    got, cs, off = scored
    credited = per_locus(list(got.values()))
    assert credited["LA"].contig in ("exact", "exact_rc") and credited["LB"].contig == "copy_b"
    s = summary(list(got.values()), off, cs, LOCI)
    # recoverable assigned targets: LA (2000 + 1500) and LB (0 + 1200); LC is below 5x
    assert s["recoverable_targets"] == 2 and s["primary_metric_bp"] == 3500 + 1200
    assert s["unique_correct_bp"] == 3500 + 0  # LB's flanks are shared (unique distance 0)
    assert s["variants_0.92-0.97_targets"] == 1 and s["variants_0.92-0.97_with_context"] == 1
    assert s["incorrect_joins"] >= 3 and s["contigs_without_target"] == 1
    # identical copies / shared contexts reported apart from unique contexts
    assert (s["unique_context_targets"], s["unique_context_primary_metric_bp"]) == (1, 3500)
    assert (s["shared_context_targets"], s["shared_context_primary_metric_bp"]) == (1, 1200)


def test_two_genes_of_one_family_on_a_contig_are_both_assessed(scored: tuple) -> None:
    got = scored[0]
    a, b = got["tandem#LD1"], got["tandem#LD2"]
    # LD1: 1,000 bp upstream; downstream through the spacer, the second copy and its flank (all colinear)
    assert sides(a) == ((1000, 0, 0), (1500 + 900 + 1000, 0, 0))
    assert sides(b) == ((1500 + 900 + 1000, 0, 0), (1000, 0, 0))
    assert (a.gene_q0, a.gene_q1) == (1000, 1900) and (b.gene_q0, b.gene_q1) == (3400, 4300)


def test_tie_prefers_the_placement_without_a_join(scored: tuple) -> None:
    # seqC and seqE share the gene and the 300 bp after it; seqC ends there, seqE continues differently.
    # The 200 foreign bases are unscored on seqC (draft end) but a join on seqE: equal correct flank, so the
    # placement with fewer incorrect bases is credited.
    x = scored[0]["end_tie"]
    assert x.locus.id == "LC" and sides(x)[1] == (300, 0, 200)


def test_tie_prefers_the_placement_covering_more_of_the_contig(scored: tuple) -> None:
    # equal correct flank (500 + 120) on seqF and seqG; seqG aligns the whole contig, so it is credited and
    # the bases after the breakpoint are incorrect there (not unscored past seqF's end)
    x = scored[0]["subs_copy"]
    assert x.locus.id == "LG" and sides(x) == ((500, 0, 0), (120, 1880, 0))


def test_window_threshold_sensitivity(tmp_path: Path) -> None:
    """D60: max_diff differences allowed per 100 bp window; max_diff 1 is the spec rule."""
    dn = A[8900:10900]
    cs = {
        "subs": GENE + mutate(dn, [150, 520, 560]),  # 2 differences in window 500-599
        "dense": GENE + mutate(dn, [300, 310, 320, 330]),  # 4 differences in window 300-399
        "indel2": GENE + dn[:700] + dn[703:740] + dn[742:],  # two deletions in window 700-799
    }
    (tmp_path / "g.fa").write_text(f">seqA\n{A}\n")
    (tmp_path / "c.fa").write_text("".join(f">{k}\n{v}\n" for k, v in cs.items()))
    out = subprocess.run(
        [str(MINIMAP2), *MINIMAP2_CONTIGS, str(tmp_path / "g.fa"), str(tmp_path / "c.fa")],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    alns = parse_paf(out.splitlines())
    down = {}
    for d in (1, 2, 3, 5):
        chosen, _ = assess(alns, cs, LOCI[:1], d)
        down[d] = {x.contig: (x.down.correct, x.down.incorrect, x.down.unscored) for x in chosen}
    assert down[1] == {"subs": (520, 1480, 0), "dense": (300, 1700, 0), "indel2": down[1]["indel2"]}
    assert down[1]["indel2"][0] < 1995  # the spec rule breaks at the second deletion
    assert down[2] == {"subs": (2000, 0, 0), "dense": (300, 1700, 0), "indel2": (1995, 0, 0)}
    assert down[3]["dense"] == (300, 1700, 0) and down[5]["dense"] == (2000, 0, 0)
    assert all(down[a][c][0] <= down[b][c][0] for a, b in ((1, 2), (2, 3), (3, 5)) for c in cs)  # monotonic
    assert assess(alns, cs, LOCI[:1])[0][0].down.correct == down[1][assess(alns, cs, LOCI[:1])[0][0].contig][0]

