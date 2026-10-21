"""Small exact sequence comparison for evaluating contigs against known references.

Pure Python, deterministic, adequate for synthetic fixtures and for flanks up
to tens of kilobases. Two operations:

* `find_gene`: locate a gene in a contig (either strand) by k-mer anchors on
  one diagonal, then score the gapless overlap on that diagonal.
* `flank_agreement`: walk outwards from an ARG boundary and measure how many
  contig bases agree with the true context before the first breakpoint,
  where a breakpoint is the first window of `window` contig bases with more
  than `max_diff` differences (default: 100 bp windows at >= 99% identity).
  A gapless walk is tried first; if it stops early, a banded alignment
  (indels allowed) is tried and the longer agreement is kept.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


@dataclass(frozen=True)
class GeneHit:
    """A gene located in a contig, in contig coordinates (0-based, half-open)."""

    contig_start: int
    contig_end: int
    strand: str  # "+" if the contig carries the gene forward
    gene_start: int  # part of the gene covered (0-based, half-open, gene orientation)
    gene_end: int
    identity: float  # gapless identity over the covered part
    gene_length: int

    @property
    def coverage(self) -> float:
        return (self.gene_end - self.gene_start) / self.gene_length


def _kmer_positions(seq: str, k: int) -> dict[str, list[int]]:
    index: dict[str, list[int]] = {}
    for i in range(len(seq) - k + 1):
        index.setdefault(seq[i : i + k], []).append(i)
    return index


def find_gene(contig: str, gene: str, k: int = 15, min_identity: float = 0.9, min_length: int = 100) -> GeneHit | None:
    """Best placement of `gene` in `contig` on either strand, or None."""
    best: GeneHit | None = None
    contig_index = _kmer_positions(contig, k)
    for strand, g in (("+", gene), ("-", revcomp(gene))):
        diagonals: Counter[int] = Counter()
        for j in range(0, len(g) - k + 1):
            for i in contig_index.get(g[j : j + k], ()):
                diagonals[i - j] += 1
        if not diagonals:
            continue
        diag, _ = diagonals.most_common(1)[0]
        c0, c1 = max(0, diag), min(len(contig), diag + len(g))
        if c1 - c0 < min(min_length, len(g)):
            continue
        same = sum(a == b for a, b in zip(contig[c0:c1], g[c0 - diag : c1 - diag], strict=True))
        identity = same / (c1 - c0)
        if identity < min_identity:
            continue
        g0, g1 = c0 - diag, c1 - diag  # in the orientation of g
        if strand == "-":
            g0, g1 = len(g) - g1, len(g) - g0  # back to gene orientation
        hit = GeneHit(c0, c1, strand, g0, g1, identity, len(gene))
        if best is None or (hit.coverage, hit.identity) > (best.coverage, best.identity):
            best = hit
    return best


@dataclass(frozen=True)
class FlankAgreement:
    correct: int  # contig bases agreeing with the true context up to the first breakpoint
    incorrect: int  # scored contig bases after the breakpoint (before any scaffold gap)
    gapped: bool  # True if the banded alignment gave the result
    unscored: int = 0  # bases from the first scaffold gap (N) onwards: neither correct nor incorrect


def _gapless_correct(query: str, target: str, window: int, max_diff: int) -> int:
    """Contig bases before the first failing window, comparing position by position."""
    n = len(query)
    for w0 in range(0, n, window):
        w1 = min(n, w0 + window)
        diff = sum(1 for i in range(w0, w1) if i >= len(target) or query[i] != target[i])
        if diff > max_diff:
            # breakpoint inside this window: keep the agreeing prefix of the window up to the first difference
            first = next(i for i in range(w0, w1) if i >= len(target) or query[i] != target[i])
            return first
    return n


def _banded_columns(query: str, target: str, band: int) -> list[bool]:
    """Per query base: True if aligned to an identical target base (semi-global, banded, unit costs)."""
    n, m = len(query), len(target)
    inf = 10**9
    # cost[i][d]: best cost aligning query[:i] with target[:i + d - band]
    width = 2 * band + 1
    cost = [[inf] * width for _ in range(n + 1)]
    back = [[0] * width for _ in range(n + 1)]
    for d in range(width):
        j = d - band
        if 0 <= j <= m:
            cost[0][d] = j  # leading target bases are deletions
            back[0][d] = 2
    for i in range(1, n + 1):
        for d in range(width):
            j = i + d - band
            if j < 0 or j > m:
                continue
            best, how = inf, 0
            if j >= 1 and cost[i - 1][d] < inf:  # diagonal
                c = cost[i - 1][d] + (query[i - 1] != target[j - 1])
                if c < best:
                    best, how = c, 0
            if d + 1 < width and cost[i - 1][d + 1] < inf:  # query base inserted
                c = cost[i - 1][d + 1] + 1
                if c < best:
                    best, how = c, 1
            if d >= 1 and j >= 1 and cost[i][d - 1] < inf:  # target base deleted
                c = cost[i][d - 1] + 1
                if c < best:
                    best, how = c, 2
            cost[i][d], back[i][d] = best, how
    # end anywhere in the target (semi-global): best cell in the last row
    d = min(range(width), key=lambda x: cost[n][x])
    ok = [False] * n
    if cost[n][d] >= inf:
        return ok
    deletions_before = [0] * (n + 1)
    i = n
    while i > 0:
        how = back[i][d]
        j = i + d - band
        if how == 0:
            ok[i - 1] = query[i - 1] == target[j - 1]
            i -= 1
        elif how == 1:
            i -= 1
            d += 1
        else:
            deletions_before[i] += 1
            d -= 1
    # a deletion counts as a difference attributed to the next query base
    for idx in range(n):
        if deletions_before[idx + 1] and ok[idx]:
            ok[idx] = False
    return ok


def _windowed_correct(ok: list[bool], window: int, max_diff: int) -> int:
    n = len(ok)
    for w0 in range(0, n, window):
        w1 = min(n, w0 + window)
        if sum(1 for i in range(w0, w1) if not ok[i]) > max_diff:
            return next(i for i in range(w0, w1) if not ok[i])
    return n


def flank_agreement(
    query: str, target: str, window: int = 100, max_diff: int = 1, band: int = 16, max_gapped: int = 20_000
) -> FlankAgreement:
    """Agreement of a contig flank (`query`, read outwards from the ARG) with the true context (`target`).

    Scoring stops at the first scaffold gap (an N): the bases from there on are
    `unscored`, because their position relative to the ARG is not known (spec §3.3).
    """
    gap = next((i for i, b in enumerate(query) if b in "Nn"), len(query))
    if gap < len(query):
        scored = flank_agreement(query[:gap], target, window, max_diff, band, max_gapped)
        return FlankAgreement(scored.correct, scored.incorrect, scored.gapped, len(query) - gap)
    gapless = _gapless_correct(query, target, window, max_diff)
    if gapless == len(query) or gapless >= max_gapped:
        return FlankAgreement(gapless, len(query) - gapless, False)
    # bases beyond the end of the reference (end of a linear replicon) cannot agree
    q = query[: min(max_gapped, len(target) + band)]
    t = target[: len(q) + band]
    gapped = _windowed_correct(_banded_columns(q, t, band), window, max_diff)
    if gapped > gapless:
        return FlankAgreement(gapped, len(query) - gapped, True)
    return FlankAgreement(gapless, len(query) - gapless, False)
