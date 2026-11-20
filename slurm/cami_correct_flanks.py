"""Continuous correct flank length of every paired_primary.tsv row (cami_paired_flanks.py), per side.

The flanks are exactly those of paired_primary.tsv (all rows, no recoverable filter): the contig bases from
the assembled ARG's contig boundary (arg_start / arg_end) outward, upstream_bp / downstream_bp long. Each
side is scored on its own against the CAMI genome, on the placement(s) that made the match.

Placement: the final contigs are re-aligned with the matching's settings (refscore.MINIMAP2_CONTIGS, same
asm5 index of the sample's genomes); the tied placements of cami_paired_flanks.match_arg steps 1-2 are
recovered (covering >= 90% of the ARG, most aligned matches, exact ties kept) and must reproduce the row's
aln_matches and tied_loci (validation).

Walk, per side and placement: from the alignment column of the contig's ARG boundary base outward, one
record per flank base (contig base): '=' match, 'X' mismatch, 'I' inserted contig base; a deleted reference
stretch between two contig bases is attached to the next (outward) flank base as `dels` (one per deleted
reference base). differences(base) = (op != '=') + dels. A deletion after the last flank base is ignored.

Window rule (fixed windows, D61): windows of WINDOW = 100 flank bases from the ARG boundary ([0,100),
[100,200), ...; the last one may be shorter). The first window with more than MAX_DIFF = 5 differences
(95% identity) ends the extension at its first base with a difference. Only aligned bases enter the windows:
bases past the alignment end are not counted as differences.

Trailing trim: the correct flank must end on a '=' base. From the stop (or the end of the aligned bases)
the flank is shortened while its last base is 'X' or 'I'. A deletion attached to the last kept '=' base sits
between two matches and stays inside; a deletion after it (attached to a trimmed or excluded base) is
outside. So "=====XI" -> 5, "===<D>=" -> 4 (one deletion, inside), "===X<D>" -> 3.

Per side: raw_bp = correct_bp + diverged_bp + unaligned_bp + unscored_bp
  correct_bp    continuous correct bases from the ARG boundary (full length, no cap)
  correct_fraction = correct_bp / raw_bp (all four parts in the denominator; empty when raw_bp = 0)
  diverged_bp   aligned bases past the correct end (the failing window and anything after it, or trimmed
                trailing differences): aligned to the reference but not part of the continuous correct flank
  unaligned_bp  bases past the alignment end where the reference sequence continues: not confirmed either way
  unscored_bp   bases past a linear reference sequence end (draft contig end) or from a scaffold gap (N) on
stop_reason (the first event outward):
  divergence     a window failed inside the alignment: confirmed incorrect sequence
  alignment_end  the alignment stops before the flank end, the reference continues; NOT by itself a
                 misassembly. beyond_aln says what aligns at the next flank base: none / same_sequence /
                 other_sequence (any alignment of the contig there, most matches; beyond_aln_target)
  reference_end  the alignment reaches the end of a linear reference sequence (CAMI drafts)
  scaffold_gap   an N in the contig
  contig_end / next_arg   the whole raw flank was aligned without a failing window (flank_type contig_end /
                 between_args); diverged_bp holds trimmed trailing differences, if any
Circular sequences (CAMI plasmid copies, digit-prefixed accessions): an alignment reaching the sequence end
continues on an alignment of the same contig, target and strand starting within JUNCTION bp of the other
end; contig bases skipped at the junction count as insertions, skipped reference bases as deletions.

Identical copies: every tied placement is scored. copy_check = single (one placement) / agree (all give the
same correct_bp, diverged/unaligned/unscored_bp and stop_reason) / differ. For `differ` the side gets no
correct_bp / correct_fraction (empty, not 0; correct_bp_min and _max are given) and stop_reason =
copies_differ; every copy's result is in copy_ambiguous.tsv. No copy is preferred. A row with a `differ`
side has no total_correct_bp.

Outputs in OUT (refuses to overwrite):
  correct_flanks.tsv        one row per paired_primary row: upstream_* and downstream_* (raw, correct,
                            fraction, unaligned, stop reason, copy check) and total_* (up + down)
  correct_flank_sides.tsv   one row per row and side with every column above
  copy_ambiguous.tsv        sides with copy_check = differ: one row per tied placement
  validation.tsv            per sample and strategy: rows, placements reproduced, bp sums, and an independent
                            re-check of the window rule on every scored side and copy (rule_errors;
                            windows_at_limit = windows of exactly MAX_DIFF differences kept inside correct
                            flanks; failing_window_min_diffs must exceed MAX_DIFF)
Exit status 1 when a validation check fails.

Usage: python cami_correct_flanks.py --paired runs/cami/paired_flanks_sasm4 --cami-root runs/cami
       --truth-root runs/cami/truth --minimap2 PATH [--sample sample_0 ...] [--max-diff 5] [--threads N] --out DIR
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from cami_evaluate import build_index, run_minimap2
from cami_flank_lengths import sample_key, write_tsv
from cami_paired_flanks import ARG_COVER, is_circular, locus_on, project

from argextender.eval.cami import rows as read_rows
from argextender.eval.refscore import MINIMAP2_CONTIGS, Aln, columns, parse_paf
from argextender.targets import read_fasta_records

WINDOW = 100
MAX_DIFF = 5  # D61: 95% identity per 100 bp window
JUNCTION = 10  # circular sequences: the continuation must start within this many bp of the other end
MAX_WRAPS = 3
REASON_OF_TYPE = {"contig_end": "contig_end", "between_args": "next_arg"}

SIDE_COLUMNS = (
    "sample",
    "strategy",
    "match_id",
    "match_type",
    "group_size",
    "ref_locus",
    "ref_accession",
    "contig",
    "contig_bp",
    "arg_id",
    "arg_strand",
    "arg_start",
    "arg_end",
    "side",
    "contig_side",
    "flank_type",
    "raw_bp",
    "placements",
    "copy_check",
    "locus_used",
    "correct_bp",
    "correct_fraction",
    "correct_bp_min",
    "correct_bp_max",
    "diverged_bp",
    "unaligned_bp",
    "unscored_bp",
    "mismatches",
    "ins_bp",
    "del_bp",
    "identity",
    "stop_reason",
    "beyond_aln",
    "beyond_aln_target",
    "wraps",
    "max_diff",
)
WIDE_KEYS = (
    "sample",
    "strategy",
    "match_id",
    "match_type",
    "group_size",
    "tied_loci",
    "tied_placements",
    "ref_locus",
    "ref_accession",
    "ref_start",
    "ref_end",
    "ref_strand",
    "ref_best_gene",
    "ref_cluster",
    "ref_status",
    "ref_recoverable",
    "ref_target",
    "contig",
    "contig_bp",
    "arg_id",
    "arg_cluster",
    "arg_strand",
    "arg_start",
    "arg_end",
)
WIDE_SIDE = ("bp", "type", "correct_bp", "correct_fraction", "unaligned_bp", "stop", "copy_check")
WIDE_COLUMNS = (
    *WIDE_KEYS,
    *(f"{s}_{c}" for s in ("upstream", "downstream") for c in WIDE_SIDE),
    "total_bp",
    "total_correct_bp",
    "total_correct_fraction",
    "max_diff",
)
COPY_COLUMNS = (
    "sample",
    "strategy",
    "match_id",
    "contig",
    "side",
    "locus",
    "target",
    "target_start",
    "target_end",
    "aln_strand",
    "correct_bp",
    "diverged_bp",
    "unaligned_bp",
    "unscored_bp",
    "stop_reason",
    "beyond_aln",
    "beyond_aln_target",
)
VALIDATION_COLUMNS = (
    "sample",
    "strategy",
    "benchmark",
    "primary_rows",
    "scored_rows",
    "placement_not_reproduced",
    "contig_mismatch",
    "bp_sum_errors",
    "sides_differ",
    "rule_errors",
    "windows_at_limit",
    "failing_windows",
    "failing_window_min_diffs",
    "check",
)


# ---------------------------------------------------------------- walking one side


@dataclass
class Walk:
    ops: list[str] = field(default_factory=list)  # per flank base outward: '=', 'X', 'I'
    dels: list[int] = field(default_factory=list)  # deleted reference bases just before the base
    end: str = ""  # '' (reached the raw flank end), 'alignment_end', 'reference_end', 'boundary_not_aligned'
    wraps: int = 0
    last: Aln | None = None  # the alignment the walk ended on


def ordered(a: Aln, contig_side: str) -> tuple[list[tuple[str, int, int]], bool]:
    """Alignment columns in outward order and whether the reference runs to increasing positions outward."""
    reverse = (a.strand == "+") == (contig_side == "left")
    cols = columns(a)
    return (cols[::-1] if reverse else cols), not reverse


def at_reference_end(a: Aln, increasing: bool) -> bool:
    return a.t1 == a.target_length if increasing else a.t0 == 0


def continuation(a: Aln, alns: list[Aln], increasing: bool) -> Aln | None:
    """Circular wrap: an alignment of the same contig, target and strand starting at the other end."""
    best = None
    for b in alns:
        if b is a or b.target != a.target or b.strand != a.strand:
            continue
        starts = b.t0 <= JUNCTION if increasing else b.t1 >= b.target_length - JUNCTION
        if starts and (best is None or b.matches > best.matches):
            best = b
    return best


def walk(a: Aln, alns: list[Aln], contig_side: str, boundary_q: int, raw: int, circular: bool) -> Walk:
    """Flank records outward from the contig base `boundary_q` (0-based; the ARG's outermost base)."""
    w = Walk(last=a)
    step = -1 if contig_side == "left" else 1
    order, increasing = ordered(a, contig_side)
    idx = next((i for i, c in enumerate(order) if c[2] == boundary_q), None)
    if idx is None:
        w.end = "boundary_not_aligned"
        return w
    cols = order[idx + 1 :]
    pending = 0  # deleted reference bases waiting for the next flank base
    while True:
        for op, _t, q in cols:
            if len(w.ops) == raw:
                break
            if op == "D":
                pending += 1
                continue
            expected = boundary_q + step * (len(w.ops) + 1)
            if q != expected:
                raise AssertionError(f"{a.contig}: column at contig {q}, expected {expected}")
            w.ops.append(op)
            w.dels.append(pending)
            pending = 0
        if len(w.ops) == raw:
            return w
        if not at_reference_end(w.last, increasing):
            w.end = "alignment_end"
            return w
        nxt = continuation(w.last, alns, increasing) if circular and w.wraps < MAX_WRAPS else None
        if nxt is None:
            w.end = "reference_end"
            return w
        n_order, _ = ordered(nxt, contig_side)
        expected = boundary_q + step * (len(w.ops) + 1)
        # the continuation's first column at or beyond the next flank base (outward)
        j = next((i for i, c in enumerate(n_order) if c[2] >= 0 and (c[2] - expected) * step >= 0), None)
        if j is None or abs(n_order[j][2] - expected) > JUNCTION:
            w.end = "reference_end"
            return w
        gap = abs(n_order[j][2] - expected)
        while j > 0 and n_order[j - 1][0] == "D":  # deletions just before it stay pending
            j -= 1
        pending = nxt.t0 if increasing else nxt.target_length - nxt.t1  # reference skipped at the junction
        for _ in range(min(gap, raw - len(w.ops))):  # contig bases skipped at the junction: insertions
            w.ops.append("I")
            w.dels.append(pending)
            pending = 0
        cols = n_order[j:]
        w.wraps += 1
        w.last = nxt


def first_failure(diffs: list[int], window: int, max_diff: int) -> int | None:
    """Index of the first difference in the first window holding more than `max_diff` differences."""
    for w0 in range(0, len(diffs), window):
        chunk = diffs[w0 : w0 + window]
        if sum(chunk) > max_diff:
            return w0 + next(i for i, d in enumerate(chunk) if d)
    return None


@dataclass
class SideScore:
    correct: int = 0
    diverged: int = 0
    unaligned: int = 0
    unscored: int = 0
    mismatches: int = 0
    ins: int = 0
    dels: int = 0
    identity: float | str = ""
    reason: str = ""
    beyond: str = ""
    beyond_target: str = ""
    wraps: int = 0
    walk: Walk | None = field(default=None, repr=False, compare=False)

    def key(self) -> tuple[Any, ...]:
        return (self.correct, self.diverged, self.unaligned, self.unscored, self.reason)


def score(w: Walk, raw: int, flank_type: str, n_pos: int, max_diff: int = MAX_DIFF, window: int = WINDOW) -> SideScore:
    """The window rule, trailing trim and bp split of one walk. `n_pos`: first N of the flank (raw: none)."""
    s = SideScore(wraps=w.wraps)
    aligned = min(len(w.ops), n_pos)
    event = ""
    if aligned < raw:
        if aligned < n_pos and w.end in ("alignment_end", "boundary_not_aligned"):
            event = "alignment_end"
            s.unaligned = n_pos - aligned
            s.unscored = raw - n_pos
        elif aligned < n_pos and w.end == "reference_end":
            event = "reference_end"
            s.unscored = raw - aligned
        else:
            event = "scaffold_gap"
            s.unscored = raw - aligned
    ops, dels = w.ops[:aligned], w.dels[:aligned]
    diffs = [(op != "=") + d for op, d in zip(ops, dels, strict=True)]
    fail = first_failure(diffs, window, max_diff)
    c = aligned if fail is None else fail
    while c > 0 and ops[c - 1] != "=":
        c -= 1
    s.correct = c
    s.diverged = aligned - c
    s.mismatches = ops[:c].count("X")
    s.ins = ops[:c].count("I")
    s.dels = sum(dels[:c])
    if c:
        s.identity = round(ops[:c].count("=") / (c + s.dels), 4)
    s.reason = "divergence" if fail is not None else event or REASON_OF_TYPE[flank_type]
    return s


def beyond_alignment(alns: list[Aln], q: int, walked: Aln) -> tuple[str, str, Aln | None]:
    """What aligns at contig base q (0-based): the alignment with most matches covering it."""
    cover = [b for b in alns if b.q0 <= q < b.q1 and b is not walked]
    if not cover:
        return "none", "", None
    b = max(cover, key=lambda x: x.matches)
    return "", b.target, b


def score_side(
    a: Aln,
    alns: list[Aln],
    contig: str,
    contig_side: str,
    boundary_q: int,
    raw: int,
    flank_type: str,
    circular: bool,
    max_diff: int = MAX_DIFF,
) -> SideScore:
    step = -1 if contig_side == "left" else 1
    n_pos = next((i for i in range(raw) if contig[boundary_q + step * (i + 1)] in "Nn"), raw)
    w = walk(a, alns, contig_side, boundary_q, raw, circular)
    s = score(w, raw, flank_type, n_pos, max_diff)
    s.walk = w
    if s.reason == "alignment_end" or (s.reason == "divergence" and s.unaligned):
        q_next = boundary_q + step * (raw - s.unaligned - s.unscored + 1)
        kind, target, b = beyond_alignment(alns, q_next, w.last)
        s.beyond_target = target
        s.beyond = kind or ("same_sequence" if b is not None and b.target == a.target else "other_sequence")
    return s


def rule_check(s: SideScore, raw: int, max_diff: int = MAX_DIFF, window: int = WINDOW) -> tuple[int, int, int]:
    """Independent re-check of one scored side (validation): differences summed per window index, the first
    window over `max_diff` gives the stop, the trim must land on correct_bp and the reason must agree.
    Returns (errors, windows inside the correct flank at exactly max_diff, differences in the failing window)."""
    w = s.walk
    aligned = raw - s.unaligned - s.unscored
    if w is None or not 0 <= aligned <= len(w.ops) or s.correct + s.diverged != aligned:
        return 1, 0, 0
    per_window: dict[int, int] = defaultdict(int)
    for i in range(aligned):
        per_window[i // window] += (w.ops[i] != "=") + w.dels[i]
    over = sorted(k for k, n in per_window.items() if n > max_diff)
    if over:
        lo, hi = over[0] * window, min(aligned, (over[0] + 1) * window)
        end = next(i for i in range(lo, hi) if w.ops[i] != "=" or w.dels[i])
    else:
        end = aligned
    while end > 0 and w.ops[end - 1] != "=":
        end -= 1
    errors = int(end != s.correct) + int(bool(over) != (s.reason == "divergence"))
    errors += int(s.correct > 0 and w.ops[s.correct - 1] != "=")
    at_limit = sum(1 for k, n in per_window.items() if n == max_diff and (k + 1) * window <= s.correct)
    return errors, at_limit, per_window[over[0]] if over else 0


# ---------------------------------------------------------------- placements of one paired_primary row


def tied_placements(alns: list[Aln], arg_start: int, arg_end: int) -> list[Aln]:
    """cami_paired_flanks.match_arg steps 1-2: covering >= ARG_COVER of the ARG, most matches, ties kept."""
    length = arg_end - arg_start + 1
    covering = [a for a in alns if min(a.q1, arg_end) - max(a.q0, arg_start - 1) >= ARG_COVER * length]
    if not covering:
        return []
    top = max(a.matches for a in covering)
    return [a for a in covering if a.matches == top]


def fraction(part: int, whole: int) -> float | str:
    return round(part / whole, 4) if whole else ""


def combine(
    row: dict[str, str], side: str, contig_side: str, results: list[tuple[str, Aln, SideScore]], max_diff: int
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """The side row over all tied placements, and copy rows when they differ."""
    raw = int(row[f"{side}_bp"])
    out: dict[str, Any] = {k: row[k] for k in SIDE_COLUMNS if k in row}
    out.update(
        side=side,
        contig_side=contig_side,
        flank_type=row[f"{side}_type"],
        raw_bp=raw,
        placements=len(results),
        max_diff=max_diff,
    )
    keys = {s.key() for _, _, s in results}
    if len(keys) == 1:
        lid, _a, s = results[0]
        out.update(
            copy_check="single" if len(results) == 1 else "agree",
            locus_used=lid if len(results) == 1 else ",".join(sorted({r[0] for r in results})),
            correct_bp=s.correct,
            correct_fraction=fraction(s.correct, raw),
            correct_bp_min=s.correct,
            correct_bp_max=s.correct,
            diverged_bp=s.diverged,
            unaligned_bp=s.unaligned,
            unscored_bp=s.unscored,
            mismatches=s.mismatches,
            ins_bp=s.ins,
            del_bp=s.dels,
            identity=s.identity,
            stop_reason=s.reason,
            beyond_aln=s.beyond,
            beyond_aln_target=s.beyond_target if len(results) == 1 else "",
            wraps=s.wraps,
        )
        return out, []
    corrects = [s.correct for _, _, s in results]
    out.update(
        copy_check="differ",
        correct_bp_min=min(corrects),
        correct_bp_max=max(corrects),
        stop_reason="copies_differ",
    )
    copies = [
        {
            "sample": row["sample"],
            "strategy": row["strategy"],
            "match_id": row["match_id"],
            "contig": row["contig"],
            "side": side,
            "locus": lid,
            "target": a.target,
            "target_start": a.t0 + 1,
            "target_end": a.t1,
            "aln_strand": a.strand,
            "correct_bp": s.correct,
            "diverged_bp": s.diverged,
            "unaligned_bp": s.unaligned,
            "unscored_bp": s.unscored,
            "stop_reason": s.reason,
            "beyond_aln": s.beyond,
            "beyond_aln_target": s.beyond_target,
        }
        for lid, a, s in results
    ]
    return out, copies


def score_row(
    row: dict[str, str],
    alns: list[Aln],
    contig: str,
    loci_by_acc: dict[str, list[tuple[int, int, str]]],
    max_diff: int = MAX_DIFF,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], str, list[tuple[int, int, int]]]:
    """(side rows, copy rows, problem, rule checks of every scored copy and side) for one paired_primary row;
    problem '' when the placement reproduces."""
    s0, e0 = int(row["arg_start"]), int(row["arg_end"])
    if len(contig) != int(row["contig_bp"]):
        return [], [], "contig_mismatch", []
    tied = tied_placements(alns, s0, e0)
    placed: list[tuple[str, Aln]] = []
    for a in tied:
        iv = project(a, s0, e0)
        lid = locus_on(loci_by_acc, a.target, iv) if iv else None
        if lid is not None:
            placed.append((lid, a))
    want = set(row["tied_loci"].split(","))
    if (
        not tied
        or str(tied[0].matches) != row["aln_matches"]
        or len(placed) != len(tied)
        or {lid for lid, _ in placed} != want
        or len(tied) != int(row["tied_placements"])
    ):
        return [], [], "placement_not_reproduced", []
    sides, copies, checks = [], [], []
    for side in ("upstream", "downstream"):
        contig_side = "left" if (side == "upstream") == (row["arg_strand"] == "+") else "right"
        boundary_q = s0 - 1 if contig_side == "left" else e0 - 1
        raw = int(row[f"{side}_bp"])
        results = []
        for lid, a in placed:
            circular = is_circular(a.target)
            s = score_side(a, alns, contig, contig_side, boundary_q, raw, row[f"{side}_type"], circular, max_diff)
            results.append((lid, a, s))
            checks.append(rule_check(s, raw, max_diff))
        side_row, copy_rows = combine(row, side, contig_side, results, max_diff)
        sides.append(side_row)
        copies.extend(copy_rows)
    return sides, copies, "", checks


def wide_row(row: dict[str, str], sides: list[dict[str, Any]], max_diff: int) -> dict[str, Any]:
    out: dict[str, Any] = {k: row[k] for k in WIDE_KEYS}
    for s in sides:
        p = s["side"]
        out.update(
            {
                f"{p}_bp": s["raw_bp"],
                f"{p}_type": s["flank_type"],
                f"{p}_correct_bp": s.get("correct_bp", ""),
                f"{p}_correct_fraction": s.get("correct_fraction", ""),
                f"{p}_unaligned_bp": s.get("unaligned_bp", ""),
                f"{p}_stop": s.get("stop_reason", ""),
                f"{p}_copy_check": s["copy_check"],
            }
        )
    total = sum(s["raw_bp"] for s in sides)
    out["total_bp"] = total
    if all(s["copy_check"] != "differ" for s in sides):
        out["total_correct_bp"] = sum(s["correct_bp"] for s in sides)
        out["total_correct_fraction"] = fraction(out["total_correct_bp"], total)
    out["max_diff"] = max_diff
    return out


# ---------------------------------------------------------------- main


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("--paired", "--cami-root", "--truth-root", "--out"):
        p.add_argument(x, type=Path, required=True)
    p.add_argument("--minimap2", required=True)
    p.add_argument("--sample", action="append", help="default: every sample of paired_primary.tsv")
    p.add_argument("--max-diff", type=int, default=MAX_DIFF, help="differences allowed per 100 bp window")
    p.add_argument("--threads", type=int, default=1)
    a = p.parse_args()
    outputs = ("correct_flanks", "correct_flank_sides", "copy_ambiguous", "validation")
    if any((a.out / f"{n}.tsv").exists() for n in outputs):
        sys.exit(f"error: {a.out} already holds a result")
    a.out.mkdir(parents=True, exist_ok=True)

    primary = read_rows(a.paired / "paired_primary.tsv")
    bench_of = {
        (r["sample"], r["strategy"]): r["benchmark"]
        for r in read_rows(a.paired / "validation.tsv")
        if r["check"] == "ok"
    }
    by_pair: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for r in primary:
        by_pair[(r["sample"], r["strategy"])].append(r)
    samples = a.sample or sorted({s for s, _ in by_pair}, key=sample_key)
    strategies = sorted({st for _, st in by_pair})

    wide: list[dict[str, Any]] = []
    side_rows: list[dict[str, Any]] = []
    copy_rows: list[dict[str, Any]] = []
    checks: list[dict[str, Any]] = []
    for sample in samples:
        truth_dir = a.truth_root / sample
        loci_by_acc: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
        for r in read_rows(truth_dir / "annotation" / "loci.tsv"):
            loci_by_acc[r["accession"]].append((int(r["start"]), int(r["end"]), r["locus"]))
        genome_files = sorted((truth_dir / "genomes").iterdir())
        index = build_index(a.minimap2, genome_files, a.out / f"{sample}.asm5.mmi", a.threads, "asm5")
        for strategy in strategies:
            rows = by_pair.get((sample, strategy), [])
            v: dict[str, Any] = {"sample": sample, "strategy": strategy, "primary_rows": len(rows)}
            checks.append(v)
            bench = bench_of.get((sample, strategy))
            v["benchmark"] = bench or ""
            if bench is None:
                v["check"] = "no_validated_paired_run"
                continue
            fasta = a.cami_root / bench / strategy / sample / f"{sample}.fasta"
            contigs = {h.split()[0]: s for h, s in read_fasta_records(fasta)}
            alns_by_contig: dict[str, list[Aln]] = defaultdict(list)
            wanted = {r["contig"] for r in rows}
            if rows:
                for aln in parse_paf(run_minimap2(a.minimap2, MINIMAP2_CONTIGS, index, fasta, a.threads)):
                    if aln.contig in wanted:
                        alns_by_contig[aln.contig].append(aln)
            problems: dict[str, int] = defaultdict(int)
            scored = bp_errors = differ = rule_errors = at_limit = failing = 0
            failing_min = None
            for r in rows:
                sides, copies, problem, rule = score_row(
                    r, alns_by_contig.get(r["contig"], []), contigs.get(r["contig"], ""), loci_by_acc, a.max_diff
                )
                if problem:
                    problems[problem] += 1
                    continue
                scored += 1
                for err, lim, over in rule:
                    rule_errors += err
                    at_limit += lim
                    if over:
                        failing += 1
                        failing_min = over if failing_min is None else min(failing_min, over)
                for s in sides:
                    parts = (s.get("correct_bp", 0) or 0, s.get("diverged_bp", 0) or 0)
                    parts += (s.get("unaligned_bp", 0) or 0, s.get("unscored_bp", 0) or 0)
                    if s["copy_check"] != "differ" and sum(parts) != s["raw_bp"]:
                        bp_errors += 1
                    differ += s["copy_check"] == "differ"
                side_rows.extend(sides)
                copy_rows.extend(copies)
                wide.append(wide_row(r, sides, a.max_diff))
            v.update(
                scored_rows=scored,
                placement_not_reproduced=problems["placement_not_reproduced"],
                contig_mismatch=problems["contig_mismatch"],
                bp_sum_errors=bp_errors,
                sides_differ=differ,
                rule_errors=rule_errors,
                windows_at_limit=at_limit,
                failing_windows=failing,
                failing_window_min_diffs=failing_min if failing_min is not None else "",
            )
            bad = [k for k, n in problems.items() if n] + (["bp_sum"] if bp_errors else [])
            bad += ["window_rule"] if rule_errors or (failing_min is not None and failing_min <= a.max_diff) else []
            v["check"] = "; ".join(bad) or "ok"
            print(
                f"{sample} {strategy}: {len(rows)} rows, scored {scored}, sides differing between copies "
                f"{differ}; {v['check']}",
                flush=True,
            )
        (a.out / f"{sample}.asm5.mmi").unlink(missing_ok=True)

    write_tsv(a.out / "correct_flanks.tsv", WIDE_COLUMNS, wide)
    write_tsv(a.out / "correct_flank_sides.tsv", SIDE_COLUMNS, side_rows)
    write_tsv(a.out / "copy_ambiguous.tsv", COPY_COLUMNS, copy_rows)
    write_tsv(a.out / "validation.tsv", VALIDATION_COLUMNS, checks)
    bad = [v for v in checks if v["check"] != "ok"]
    print(f"{len(wide)} rows scored; {len(bad)} of {len(checks)} sample/strategy pairs failed validation")
    if bad:
        sys.exit(1)


if __name__ == "__main__":
    main()
