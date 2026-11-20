"""Scoring assembled contigs against reference genomes (evaluation spec §3.2-3.6, §7; CAMI).

Contigs are placed on the source genomes with minimap2 (`MINIMAP2_CONTIGS`: base-level `=`/`X`/`I`/`D`
operations). For every contig alignment that overlaps a target ARG locus (from the frozen truth,
`annotation/loci.tsv`) by >= 100 bp, each side of the gene is read outwards from the gene end and turned
into one agreement flag per contig base - the intermediate representation shared with the fixture
scorer - and scored with the same windows (spec §3.3: 100 bp windows, <= 1 difference):

  '=' agrees; 'X' (substitution) and 'I' (inserted contig base) differ; a deleted reference stretch ('D')
  makes the next contig base differ. Where the alignment ends but the contig continues (a split alignment,
  a chimera), the remaining contig bases differ: an **incorrect join**. Bases from the first `N` onwards
  are unscored (scaffold gap), and so are contig bases beyond the end of the genome sequence, because the
  CAMI genomes are drafts whose sequence ends are not biological ends.

Assignment (spec §3.2): per contig and gene family (PanRes cluster), and per contig region holding a
gene of that family, the occurrence with the largest correct flank is credited; ties are broken by the longer
alignment on the contig (evidence of origin), then fewer incorrect bases (a flank running past a draft
sequence end is unscored there, not a join), then alignment identity, then locus order, and exact ties
are recorded as ambiguous assignments. Alternative placements
of one region (identical copies) compete; two genes of one family at different contig positions (tandem
copies) are both assessed (a change from the fixture scorer, which credits one per contig and family).
Each locus is credited with its best contig (no double counting). Loci with identical copies or shared
contexts are scored like any other: a flank is correct if it is colinear with the credited occurrence,
and the part of it inside the uniquely attributable distance (`unique_*_bp`) is reported separately.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field

from argextender.eval.align import _windowed_correct

WINDOW = 100
MAX_DIFF = 1  # the original spec rule (§3.3); the default of score_side / assess
CAMI_MAX_DIFF = 2  # D60: the window threshold of the CAMI evaluation scripts from 2026-11-13
FLANK_CAP = 5_000
CONTEXT_BP = 500  # a context is recovered with >= 500 correct bp on one side (spec)
MIN_LOCUS_OVERLAP = 100  # a contig alignment covering >= 100 bp of a locus carries it (candidate hit)
INSTANCE_COVERAGE = 0.90
INSTANCE_IDENTITY = 0.99
# contigs (queries) against genomes: asm5 suits contigs at >= 99% identity to their source; --eqx gives
# '='/'X' in the CIGAR; -p 0.5 / -N 100 keep equally good placements in identical copies
MINIMAP2_CONTIGS = ("-c", "--eqx", "-x", "asm5", "-N", "100", "-p", "0.5", "--secondary=yes")
CIGAR_RE = re.compile(r"(\d+)([=XIDM])")


@dataclass(frozen=True)
class Aln:
    contig: str
    contig_length: int
    q0: int  # 0-based half-open on the forward contig
    q1: int
    strand: str
    target: str
    target_length: int
    t0: int  # 0-based half-open on the target
    t1: int
    matches: int
    block: int
    cigar: str

    @property
    def identity(self) -> float:
        return self.matches / self.block if self.block else 0.0


@dataclass(frozen=True)
class Locus:
    id: str
    accession: str
    start: int  # 1-based inclusive
    end: int
    strand: str
    cluster: str
    status: str
    target: bool
    recoverable: bool
    gsa_up: int = 0
    gsa_down: int = 0
    unique_up: int = FLANK_CAP
    unique_down: int = FLANK_CAP
    seed_identity: float | None = None  # identity to the closest detected seed (variant band)
    shared_context: bool = False  # identical gene copy elsewhere or a shared segment within 5 kb (truth labels)


@dataclass
class Side:
    flank: int = 0  # contig bases on this side (to the contig end)
    correct: int = 0
    incorrect: int = 0
    unscored: int = 0
    join: bool = False  # incorrect > 0
    reason: str = ""  # why scoring ended: contig end / join / N / reference end


@dataclass
class Assessment:
    contig: str
    locus: Locus
    aln: Aln
    up: Side
    down: Side
    gene_coverage: float
    gene_identity: float
    gene_q0: int = 0  # contig interval holding the gene (0-based, half-open)
    gene_q1: int = 0
    tied: list[str] = field(default_factory=list)

    @property
    def correct(self) -> int:
        return self.up.correct + self.down.correct

    @property
    def incorrect(self) -> int:
        return self.up.incorrect + self.down.incorrect

    @property
    def instance_recovered(self) -> bool:
        return self.gene_coverage >= INSTANCE_COVERAGE and self.gene_identity >= INSTANCE_IDENTITY


def parse_paf(lines: Iterable[str]) -> list[Aln]:
    out = []
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        cg = next((x[5:] for x in f[12:] if x.startswith("cg:Z:")), "")
        out.append(
            Aln(
                f[0],
                int(f[1]),
                int(f[2]),
                int(f[3]),
                f[4],
                f[5],
                int(f[6]),
                int(f[7]),
                int(f[8]),
                int(f[9]),
                int(f[10]),
                cg,
            )
        )
    return out


def columns(a: Aln) -> list[tuple[str, int, int]]:
    """(op, target index, contig index) per alignment column, in target order; -1 where not applicable."""
    out, t = [], a.t0
    q = a.q0 if a.strand == "+" else a.q1 - 1
    step = 1 if a.strand == "+" else -1
    for n, op in ((int(n), op) for n, op in CIGAR_RE.findall(a.cigar)):
        if op == "M":
            raise ValueError("minimap2 must run with --eqx ('M' operations cannot be scored)")
        for _ in range(n):
            if op in "=X":
                out.append((op, t, q))
                t, q = t + 1, q + step
            elif op == "I":
                out.append((op, -1, q))
                q += step
            else:  # D
                out.append((op, t, -1))
                t += 1
    return out


def score_side(
    a: Aln, cols: list[tuple[str, int, int]], contig: str, locus: Locus, side: str, max_diff: int = MAX_DIFF
) -> Side:
    """Agreement flags outwards from one gene end, then the spec windows (at most `max_diff` differences per
    window; the spec value is MAX_DIFF, other values are the D60 sensitivity test)."""
    rightwards = (side == "down") == (locus.strand == "+")  # increasing genome coordinates
    gene_end_t = locus.end - 1 if rightwards else locus.start - 1  # 0-based genome index of the gene end
    order = cols if rightwards else cols[::-1]
    idx = next((i for i, c in enumerate(order) if c[1] == gene_end_t), None)
    flags: list[bool | None] = []  # per contig base outwards: True agrees, False differs, None unscored
    bases: list[int] = []
    if idx is not None:
        pending = False
        for op, _t, q in order[idx + 1 :]:
            if op == "D":
                pending = True  # a deleted reference stretch counts against the next contig base
                continue
            flags.append(op == "=" and not pending)
            bases.append(q)
            pending = False
        aligned_q = [c[2] for c in order if c[2] >= 0]
    else:  # the alignment ends inside the gene: no colinear flank on this side
        aligned_q = [c[2] for c in order if c[2] >= 0 and locus.start - 1 <= c[1] < locus.end]
    if not aligned_q:
        return Side(reason="gene not aligned")
    last_q = aligned_q[-1]
    q_outwards = (a.strand == "+") == rightwards  # contig coordinates increase outwards
    tail = list(range(last_q + 1, len(contig)) if q_outwards else range(last_q - 1, -1, -1))
    ref_end = idx is not None and ((a.t1 == a.target_length) if rightwards else (a.t0 == 0))
    flags += [None if ref_end else False] * len(tail)  # beyond a draft sequence end: unscored; else a join
    bases += tail
    first_n = next((i for i, q in enumerate(bases) if contig[q] in "Nn"), len(bases))
    first_unscored = next((i for i, f in enumerate(flags) if f is None), len(flags))
    stop = min(first_n, first_unscored)
    usable = [bool(f) for f in flags[:stop]]
    s = Side(flank=len(bases), unscored=len(bases) - stop)
    s.correct = _windowed_correct(usable, WINDOW, max_diff)
    s.incorrect = len(usable) - s.correct
    s.join = s.incorrect > 0
    if first_n < first_unscored and first_n < len(bases):
        s.reason = "scaffold gap (N)"
    elif first_unscored < len(flags):
        s.reason = "genome sequence end"
    elif tail and not ref_end and s.join:
        s.reason = "join (alignment ends)"
    else:
        s.reason = "join (differences)" if s.join else "contig end"
    return s


def gene_agreement(cols: list[tuple[str, int, int]], locus: Locus) -> tuple[float, float]:
    """Coverage of the gene by the alignment and identity over its columns."""
    lo, hi = locus.start - 1, locus.end - 1
    inside = [c for c in cols if (c[1] >= 0 and lo <= c[1] <= hi)]
    if not inside:
        return 0.0, 0.0
    first, last = cols.index(inside[0]), cols.index(inside[-1])
    span = cols[first : last + 1]
    covered = sum(1 for c in inside if c[0] in "=X")
    eq = sum(1 for c in span if c[0] == "=")
    return covered / (hi - lo + 1), eq / len(span)


def assess(
    alns: list[Aln], contigs: Mapping[str, str], loci: list[Locus], max_diff: int = MAX_DIFF
) -> tuple[list[Assessment], list[str]]:
    """Assessments credited per contig gene region, and the contigs that carry no target locus.

    `max_diff`: differences allowed per 100 bp window (spec: MAX_DIFF = 1); the assignment uses the correct
    flank at this threshold, so each threshold is scored and assigned consistently (D60).
    """
    by_acc: dict[str, list[Locus]] = {}
    for lc in loci:
        by_acc.setdefault(lc.accession, []).append(lc)
    candidates: dict[tuple[str, str], list[Assessment]] = {}
    carriers = set()
    for a in alns:
        cols: list[tuple[str, int, int]] | None = None
        for lc in by_acc.get(a.target, []):
            overlap = min(a.t1, lc.end) - max(a.t0, lc.start - 1)
            if overlap < MIN_LOCUS_OVERLAP:
                continue
            if lc.target:
                carriers.add(a.contig)
            else:
                continue
            cols = cols if cols is not None else columns(a)
            cov, ident = gene_agreement(cols, lc)
            seq = contigs[a.contig]
            qs = [q for _op, t, q in cols if q >= 0 and lc.start - 1 <= t < lc.end]
            asm = Assessment(
                a.contig,
                lc,
                a,
                score_side(a, cols, seq, lc, "up", max_diff),
                score_side(a, cols, seq, lc, "down", max_diff),
                cov,
                ident,
                min(qs, default=0),
                max(qs, default=-1) + 1,
            )
            candidates.setdefault((a.contig, lc.cluster), []).append(asm)
    chosen = []
    for group in candidates.values():
        for region in gene_regions(group):  # each gene position on the contig separately
            # equal correct flank: the placement whose alignment covers more of the contig (the better
            # evidence of origin), then fewer incorrect bases (a flank running past a draft sequence end is
            # unscored there, not a join), then alignment identity, then locus order
            region.sort(key=lambda x: (-x.correct, -(x.aln.q1 - x.aln.q0), x.incorrect, -x.aln.identity, x.locus.id))
            best = region[0]
            best.tied = [
                x.locus.id
                for x in region[1:]
                if (x.correct, x.incorrect, x.aln.identity) == (best.correct, best.incorrect, best.aln.identity)
            ]
            chosen.append(best)
    off = sorted(set(contigs) - carriers)
    return chosen, off


def gene_regions(group: list[Assessment]) -> list[list[Assessment]]:
    """Candidates of one contig and family grouped by the contig region holding the gene.

    Placements of the same contig region on different loci (identical copies, other strains) are
    alternatives: only the best is credited. Different regions (two copies of a family on one contig,
    e.g. tandem genes) are separate genes, each assessed.
    """
    regions: list[list[Assessment]] = []
    for x in sorted(group, key=lambda x: (x.gene_q0, x.gene_q1)):
        for r in regions:
            y = r[0]
            overlap = min(x.gene_q1, y.gene_q1) - max(x.gene_q0, y.gene_q0)
            if overlap >= 0.5 * min(x.gene_q1 - x.gene_q0, y.gene_q1 - y.gene_q0):
                r.append(x)
                break
        else:
            regions.append([x])
    return regions


def per_locus(chosen: list[Assessment]) -> dict[str, Assessment]:
    """Each locus credited once, with its best contig."""
    best: dict[str, Assessment] = {}
    for x in sorted(chosen, key=lambda x: (-x.correct, x.contig)):
        best.setdefault(x.locus.id, x)
    return best


def variant_band(identity: float | None) -> str:
    if identity is None:
        return "no seed hit"
    return ">=0.97" if identity >= 0.97 else "0.92-0.97" if identity >= 0.92 else "<0.92"


def summary(
    chosen: list[Assessment], off_target: list[str], contigs: Mapping[str, str], loci: list[Locus]
) -> dict[str, object]:
    """Sample-level metrics over recoverable target loci (assigned; ambiguous loci reported separately)."""
    credited = per_locus(chosen)
    rec = [lc for lc in loci if lc.target and lc.recoverable]
    primary = [lc for lc in rec if lc.status == "assigned"]
    ambiguous = [lc for lc in rec if lc.status == "ambiguous"]

    def capped(lc: Locus) -> int:
        x = credited.get(lc.id)
        return min(x.up.correct, FLANK_CAP) + min(x.down.correct, FLANK_CAP) if x else 0

    def bound(lc: Locus) -> int:
        return min(lc.gsa_up, FLANK_CAP) + min(lc.gsa_down, FLANK_CAP)

    sides = [s for x in chosen for s in (x.up, x.down)]
    correct = sum(s.correct for s in sides)
    incorrect = sum(s.incorrect for s in sides)
    out: dict[str, object] = {
        "contigs": len(contigs),
        "contigs_with_target": len({x.contig for x in chosen}),
        "contigs_without_target": len(off_target),
        "contig_bp_without_target": sum(len(contigs[c]) for c in off_target),
        "assessed_pairs": len(chosen),
        "ambiguous_assignments": sum(1 for x in chosen if x.tied),
        "flank_precision": round(correct / (correct + incorrect), 4) if correct + incorrect else "",
        "correct_flank_bp_all": correct,
        "incorrect_flank_bp_all": incorrect,
        "unscored_bp_all": sum(s.unscored for s in sides),
        "incorrect_joins": sum(1 for s in sides if s.join),
        "recoverable_targets": len(primary),
        "primary_metric_bp": sum(capped(lc) for lc in primary),
        "primary_metric_bound_bp": sum(bound(lc) for lc in primary),
        "unique_correct_bp": sum(
            min(credited[lc.id].up.correct, lc.unique_up) + min(credited[lc.id].down.correct, lc.unique_down)
            for lc in primary
            if lc.id in credited
        ),
        "instances_recovered": sum(1 for lc in primary if lc.id in credited and credited[lc.id].instance_recovered),
        "targets_with_context": sum(
            1
            for lc in primary
            if lc.id in credited and max(credited[lc.id].up.correct, credited[lc.id].down.correct) >= CONTEXT_BP
        ),
        "ambiguous_targets": len(ambiguous),
        "ambiguous_primary_metric_bp": sum(capped(lc) for lc in ambiguous),
    }
    # targets whose context occurs only once vs targets with identical copies / shared contexts, separately
    for label, sel in (
        ("unique_context", [lc for lc in primary if not lc.shared_context]),
        ("shared_context", [lc for lc in primary if lc.shared_context]),
    ):
        out[f"{label}_targets"] = len(sel)
        out[f"{label}_primary_metric_bp"] = sum(capped(lc) for lc in sel)
        out[f"{label}_bound_bp"] = sum(bound(lc) for lc in sel)
        out[f"{label}_with_context"] = sum(
            1
            for lc in sel
            if lc.id in credited and max(credited[lc.id].up.correct, credited[lc.id].down.correct) >= CONTEXT_BP
        )
    for band in (">=0.97", "0.92-0.97", "<0.92", "no seed hit"):
        sel = [lc for lc in primary if variant_band(lc.seed_identity) == band]
        out[f"variants_{band}_targets"] = len(sel)
        out[f"variants_{band}_with_context"] = sum(
            1
            for lc in sel
            if lc.id in credited and max(credited[lc.id].up.correct, credited[lc.id].down.correct) >= CONTEXT_BP
        )
        out[f"variants_{band}_primary_metric_bp"] = sum(capped(lc) for lc in sel)
    return out
