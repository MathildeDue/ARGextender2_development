"""`arg_hits.tsv`: one row per (final contig, seed reference) hit (plan §9, D11, D16).

Selection stays the legacy rule (every scaffold with a KMA hit is kept); this
file adds the annotation of what each kept contig carries. Hits are local and
gapless: k-mer seeded, the best diagonal per contig, reference and strand,
trimmed to the stretch between its first and last matching k-mer (so a gene
fragment inside a contig is found; synthetic-data adequate, like the
evaluation aligner, spec §7, §10).

A hit is reported if it meets the established candidate-hit criterion,
>= 90% identity over >= 100 bp (spec §3.1; the constants of
`argextender.eval.metrics`). Classes (plan §9 defaults):

- `complete`: seed coverage >= 0.90;
- `partial-truncated`: coverage < 0.90 and the hit runs into a contig end
  (the contig stops inside the gene);
- `partial-internal`: coverage < 0.90 and the hit lies inside the contig.

The plan's `low-identity` class (identity < 0.90) cannot occur at this
reporting criterion and is not produced. All classes are kept (D11). Flanks
are the contig bases outside the hit, in gene orientation (upstream = before
the gene's 5' end).

**Limitations (synthetic testing only; approved 2026-10-25).** The aligner
is gapless: an indel inside a gene ends the hit or lowers its identity, so
hits on real contigs with indels can be missed, truncated or misclassified.
It reports one hit per (contig, reference) on the best diagonal, so a second
copy of the same gene on one contig is not reported. Identity is over the
seeded stretch only. For real data a pinned, indel-aware aligner (minimap2
the primary candidate) is to be validated and adopted before CAMI evaluation
(`docs/planning/05_minimap2_validation.md`).
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from argextender.eval.align import revcomp
from argextender.eval.metrics import CANDIDATE_IDENTITY, MIN_HIT_BP

ARG_HIT_MIN_IDENTITY = CANDIDATE_IDENTITY  # 0.90: the candidate-hit criterion (spec §3.1)
ARG_HIT_MIN_BP = MIN_HIT_BP  # 100 bp
SEED_K = 15
COMPLETE_IDENTITY = 0.90  # plan §9 defaults
COMPLETE_COVERAGE = 0.90
COLUMNS = (
    "contig",
    "contig_length",
    "seed",
    "seed_length",
    "identity",
    "seed_coverage",
    "seed_start",
    "seed_end",
    "contig_start",
    "contig_end",
    "strand",
    "truncated_5p",
    "truncated_3p",
    "upstream_flank_bp",
    "downstream_flank_bp",
    "class",
    "best_for_contig",
)


@dataclass(frozen=True)
class ArgHit:
    contig: str
    contig_length: int
    seed: str
    seed_length: int
    identity: float
    seed_coverage: float
    seed_start: int  # 1-based inclusive, gene coordinates
    seed_end: int
    contig_start: int  # 1-based inclusive, contig coordinates
    contig_end: int
    strand: str
    truncated_5p: bool  # the gene's 5' part is missing because the contig ends there
    truncated_3p: bool
    upstream_flank_bp: int
    downstream_flank_bp: int
    hit_class: str
    best_for_contig: bool = False


@dataclass(frozen=True)
class LocalHit:
    contig_start: int  # 0-based, half-open
    contig_end: int
    strand: str
    gene_start: int  # 0-based, half-open, gene orientation
    gene_end: int
    identity: float
    gene_length: int

    @property
    def coverage(self) -> float:
        return (self.gene_end - self.gene_start) / self.gene_length


def local_hit(contig: str, gene: str, min_identity: float, min_length: int, k: int = SEED_K) -> LocalHit | None:
    """Best local gapless placement of `gene` (or part of it) in `contig`, on either strand."""
    index: dict[str, list[int]] = {}
    for i in range(len(contig) - k + 1):
        index.setdefault(contig[i : i + k], []).append(i)
    best: LocalHit | None = None
    for strand, g in (("+", gene), ("-", revcomp(gene))):
        diagonals: Counter[int] = Counter()
        seeds: dict[int, list[int]] = {}
        for j in range(len(g) - k + 1):
            for i in index.get(g[j : j + k], ()):
                diagonals[i - j] += 1
                seeds.setdefault(i - j, []).append(j)
        if not diagonals:
            continue
        diag = diagonals.most_common(1)[0][0]
        j0, j1 = min(seeds[diag]), max(seeds[diag]) + k  # the seeded stretch, in g coordinates
        c0, c1 = max(diag + j0, 0), min(diag + j1, len(contig))
        if c1 - c0 < min(min_length, len(g)):
            continue
        same = sum(a == b for a, b in zip(contig[c0:c1], g[c0 - diag : c1 - diag], strict=True))
        identity = same / (c1 - c0)
        if identity < min_identity:
            continue
        g0, g1 = c0 - diag, c1 - diag
        if strand == "-":
            g0, g1 = len(g) - g1, len(g) - g0
        hit = LocalHit(c0, c1, strand, g0, g1, identity, len(gene))
        if best is None or (hit.coverage, hit.identity) > (best.coverage, best.identity):
            best = hit
    return best


def classify(identity: float, coverage: float, truncated: bool) -> str:
    if identity < COMPLETE_IDENTITY:  # not reached at the candidate criterion; kept for the plan's class set
        return "low-identity"
    if coverage >= COMPLETE_COVERAGE:
        return "complete"
    return "partial-truncated" if truncated else "partial-internal"


def find_arg_hits(contigs: list[tuple[str, str]], seeds: list[tuple[str, str]]) -> list[ArgHit]:
    hits: list[ArgHit] = []
    for name, seq in contigs:
        found = []
        for seed_name, gene in seeds:
            hit = local_hit(seq, gene, ARG_HIT_MIN_IDENTITY, ARG_HIT_MIN_BP)
            if hit is None:
                continue
            n = len(seq)
            # gene-orientation flanks: on the + strand upstream is before the hit, on the - strand after it
            before, after = hit.contig_start, n - hit.contig_end
            up, down = (before, after) if hit.strand == "+" else (after, before)
            trunc_5p = hit.gene_start > 0 and up == 0
            trunc_3p = hit.gene_end < hit.gene_length and down == 0
            coverage = hit.coverage
            found.append(
                ArgHit(
                    name.split()[0],
                    n,
                    seed_name.split()[0],
                    len(gene),
                    round(hit.identity, 4),
                    round(coverage, 4),
                    hit.gene_start + 1,
                    hit.gene_end,
                    hit.contig_start + 1,
                    hit.contig_end,
                    hit.strand,
                    trunc_5p,
                    trunc_3p,
                    up,
                    down,
                    classify(hit.identity, coverage, trunc_5p or trunc_3p),
                )
            )
        if found:
            best = max(found, key=lambda h: (h.identity * h.seed_coverage, h.seed_coverage, h.seed))
            hits.extend(ArgHit(**{**vars(h), "best_for_contig": h is best}) for h in found)
    return hits


def write_arg_hits(hits: list[ArgHit], path: Path) -> None:
    def cell(v: object) -> str:
        return str(int(v)) if isinstance(v, bool) else str(v)

    with path.open("w") as handle:
        handle.write("\t".join(COLUMNS) + "\n")
        for h in hits:
            handle.write("\t".join(cell(getattr(h, "hit_class" if c == "class" else c)) for c in COLUMNS) + "\n")
