"""ARG-overlapping graph segments found with the pinned KMA (M-sg; no new alignment dependency).

The graph's segments are aligned to the seed database with the legacy
selection flags plus `-mrs 0 -sam` (`kma -i SEGMENTS -o OUT -tmp -t_db SEEDS
-ID 50 -na -nc -a -proxi -0.7 -mrs 0 -t T -sam`). KMA 1.6.18 writes SAM with
extended CIGAR operations (`=` match, `X` mismatch, `I`, `D`, `S` soft clip),
so identity and aligned length are exact and indel-aware: identity = matches
/ alignment columns (`=`+`X`+`I`+`D`, spec §3.3).

KMA does not clip inside the reference: a segment holding part of a gene and
then unrelated flank is aligned through to the reference end, the flank as
mismatches and gaps (and without `-mrs 0` KMA does not report it at all).
Each alignment is therefore reduced to its best-scoring local window, scored
from the CIGAR alone with +1 per `=` and -9 per `X`/`I`/`D` column: a window
scores >= 0 exactly when its identity is >= 90%, the candidate criterion.

A segment is an ARG segment if its window has >= 90% identity over >= 100
query bases **and** more than the graph's link overlap (88 bp for k = 87), so
neighbours that share only the 87 bp k-mer overlap with the ARG segment are
excluded.

Observed with KMA 1.6.18 on the fixtures:

- the SAM flag stays 0 even when KMA reverse-complemented the query: `SEQ` is
  written in the template's orientation. The strand is therefore taken by
  comparing `SEQ` with the segment's own sequence, never from the flag;
- KMA reports one template per segment (with near-identical alleles it may
  pick either), so the template is provenance only, not an allele call.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from argextender.errors import ToolError
from argextender.eval.align import revcomp
from argextender.eval.metrics import CANDIDATE_IDENTITY, MIN_HIT_BP

CIGAR_RE = re.compile(r"(\d+)([=XIDSHMNP])")
DETECTION_FLAGS = ("-ID", "50", "-na", "-nc", "-a", "-proxi", "-0.7", "-mrs", "0")
MISMATCH_WEIGHT = 9  # -9 per X/I/D column against +1 per match: window score >= 0 <=> identity >= 90%


@dataclass(frozen=True)
class SamAlignment:
    query: str
    template: str
    reverse: bool
    ref_start: int  # 0-based, half-open, template coordinates
    ref_end: int
    matches: int
    mismatches: int
    insertions: int
    deletions: int
    clipped: int
    query_length: int
    seq: str  # SAM SEQ (KMA: in the template's orientation)
    cigar: str = ""  # the raw extended CIGAR of the whole alignment (before any window)

    @property
    def columns(self) -> int:
        return self.matches + self.mismatches + self.insertions + self.deletions

    @property
    def identity(self) -> float:
        return self.matches / self.columns if self.columns else 0.0

    @property
    def aligned_query_bp(self) -> int:
        return self.matches + self.mismatches + self.insertions

    def strand(self, segment_sequence: str) -> str:
        """'+' if the segment aligns as given, '-' if reverse-complemented (from SEQ, not the flag)."""
        if self.seq == segment_sequence:
            return "+"
        if self.seq == revcomp(segment_sequence):
            return "-"
        raise ToolError(f"KMA SAM sequence of {self.query} matches neither strand of the segment")


def parse_cigar(cigar: str) -> dict[str, int]:
    counts = {op: 0 for op in "=XIDSHMNP"}
    pos = 0
    for m in CIGAR_RE.finditer(cigar):
        if m.start() != pos:
            raise ValueError(f"bad CIGAR '{cigar}'")
        counts[m.group(2)] += int(m.group(1))
        pos = m.end()
    if pos != len(cigar):
        raise ValueError(f"bad CIGAR '{cigar}'")
    if counts["M"]:
        raise ValueError(f"CIGAR '{cigar}' uses M: identity cannot be computed without the sequences")
    return counts


def cigar_ops(cigar: str) -> list[tuple[str, int]]:
    parse_cigar(cigar)  # validation
    return [(m.group(2), int(m.group(1))) for m in CIGAR_RE.finditer(cigar)]


def weight_for(identity: float) -> int:
    """Mismatch weight for a window rule: a window scores >= 0 exactly when its identity is >= `identity`."""
    return round(identity / (1 - identity))


def best_window(ops: list[tuple[str, int]], weight: int = MISMATCH_WEIGHT) -> tuple[int, int] | None:
    """Column range [i, j) of the maximal-scoring local window (+1 per '=', -weight per X/I/D column)."""
    columns = [op for op, n in ops if op in "=XID" for _ in range(n)]
    best, best_range, run, start = 0, None, 0, 0
    for i, op in enumerate(columns):
        run += 1 if op == "=" else -weight
        if run <= 0:
            run, start = 0, i + 1
        elif run > best:
            best, best_range = run, (start, i + 1)
    return best_range


def parse_sam(path: Path, local: bool = True) -> list[SamAlignment]:
    """Mapped records of a KMA SAM file (unmapped records and header lines skipped)."""
    out = []
    for line in path.read_text().splitlines():
        if not line or line.startswith("@"):
            continue
        f = line.split("\t")
        flag, cigar = int(f[1]), f[5]
        if flag & 4 or cigar == "*" or f[2] == "*":
            continue
        c = parse_cigar(cigar)
        start = int(f[3]) - 1
        query_len = c["="] + c["X"] + c["I"] + c["S"]
        if local:
            columns = [op for op, n in cigar_ops(cigar) if op in "=XID" for _ in range(n)]
            window = best_window(cigar_ops(cigar))
            if window is None:
                continue
            i, j = window
            start += sum(1 for op in columns[:i] if op in "=XD")
            c = {op: columns[i:j].count(op) for op in "=XID"} | {
                "S": query_len - sum(1 for op in columns[i:j] if op in "=XI")
            }
        ref_len = c["="] + c["X"] + c["D"]
        out.append(
            SamAlignment(
                f[0],
                f[2],
                bool(flag & 16),
                start,
                start + ref_len,
                c["="],
                c["X"],
                c["I"],
                c["D"],
                c["S"],
                query_len,
                f[9],
                cigar,
            )
        )
    return out


def arg_alignments(
    alignments: list[SamAlignment],
    link_overlap: int,
    min_identity: float = CANDIDATE_IDENTITY,
    min_bp: int = MIN_HIT_BP,
) -> list[SamAlignment]:
    """Alignments that make their segment an ARG segment (candidate criterion, longer than the link overlap)."""
    floor = max(min_bp, link_overlap + 1)
    return [a for a in alignments if a.identity >= min_identity and a.aligned_query_bp >= floor]


# --- recruitment anchors (seed-consistent ARG segments) -------------------------------------

RELATED_IDENTITY = 0.80  # trims only parts unrelated to the seed (forced-in flank is ~25-50% identical)
ANCHOR_IDENTITY = 0.97  # substitution identity of an anchor to its best seed (06_Msg_plan §11)


@dataclass(frozen=True)
class AnchorCall:
    """How one KMA alignment of a graph segment to a seed is classified."""

    candidate: bool  # candidate ARG hit: best local window >= 90% over >= 100 bp and > the link overlap
    anchor: bool  # recruitment anchor: seed-consistent over the whole related part (see `anchor_call`)
    related_bp: int  # query bases in the related window
    related_start: int  # template interval of the related window (0-based, half-open)
    related_end: int
    substitution_identity: float  # matches / (matches + mismatches) in the related window (indels not counted)
    indel_columns: int
    reason: str


def anchor_call(
    a: SamAlignment,
    link_overlap: int,
    anchor_identity: float = ANCHOR_IDENTITY,
    related_identity: float = RELATED_IDENTITY,
    min_bp: int = MIN_HIT_BP,
) -> AnchorCall:
    """Candidate hit vs recruitment anchor for one raw (untrimmed) KMA alignment.

    1. The alignment is trimmed to its best window at the *relatedness* level (80%): this removes only flank
       that KMA forced into the alignment past a gene end inside the segment, and keeps a divergent homolog
       or an allele whole (a homolog cannot hide its divergence in an untrimmed part).
    2. In that window, substitution identity (matches / (matches + mismatches)) must be >= anchor_identity:
       the segment carries the seed itself or a close allele; indels do not count against it.
    3. The window must cover >= min_bp query bases and more than the graph's link overlap.
    The candidate criterion (>= 90% over >= 100 bp, spec §3.1) is reported alongside, unchanged.
    """
    ops = cigar_ops(a.cigar)
    columns = [op for op, n in ops if op in "=XID" for _ in range(n)]
    floor = max(min_bp, link_overlap + 1)
    cand = best_window(ops, weight_for(CANDIDATE_IDENTITY))
    cand_bp = sum(1 for op in columns[cand[0] : cand[1]] if op in "=XI") if cand else 0
    candidate = cand is not None and cand_bp >= floor
    rel = best_window(ops, weight_for(related_identity))
    if rel is None:
        return AnchorCall(candidate, False, 0, a.ref_start, a.ref_start, 0.0, 0, "no related window")
    i, j = rel
    window = columns[i:j]
    start = a.ref_start + sum(1 for op in columns[:i] if op in "=XD")
    end = start + sum(1 for op in window if op in "=XD")
    m, x = window.count("="), window.count("X")
    indels = window.count("I") + window.count("D")
    bp = sum(1 for op in window if op in "=XI")
    sub_id = m / (m + x) if m + x else 0.0
    if bp < floor:
        reason = f"related part {bp} bp < {floor} bp"
    elif sub_id < anchor_identity:
        reason = f"substitution identity {sub_id:.4f} < {anchor_identity} (divergent: homolog-like)"
    else:
        reason = "seed-consistent"
    return AnchorCall(candidate, reason == "seed-consistent", bp, start, end, round(sub_id, 4), indels, reason)
