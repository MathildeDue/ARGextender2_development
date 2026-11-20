"""Individual ARG flank lengths per sample and strategy, for a flank-length distribution plot.

Same flank definition as total_flank_bp of cami_simple_eval.py: the flank is every base of a final contig
(<sample>.fasta) that carries an ARG and lies outside the ARG positions. The ARG positions are the hits of
argextender.arg_hits.find_arg_hits against the sample's seeds (>= 90% identity over >= 100 bp), taken from
the run's own <sample>.arg_hits.tsv, which that function wrote. Perl-fixed15 has no such file, so its hits
are computed here with the same function and the same seeds (the seeds of the sample's A-scaffold run).

A seed gives one hit per contig, and homologous seeds hit the same place, so one gene usually has several
hits. An ARG locus here is therefore a maximal run of overlapping hits on a contig (their union, which is
also what total_flank_bp masks); hits that only touch or lie apart are separate loci.

Each locus gets one left and one right flank, always: left runs from the locus to the previous locus or
the contig start, right to the next locus or the contig end. Left and right are in contig coordinates
(left = lower coordinates), not gene orientation; see arg_strand. So:

  flank_type contig_end    the flank reaches the contig end; these bases belong to this locus only
  flank_type between_args  the flank ends at the next locus: the same bases are also that locus's flank
                           (two rows, same flank_start/flank_end, count_once 1 and 0)

The sum of flank_bp over rows with count_once = 1 is total_flank_bp. This differs on purpose from the
per-side counts of the truth scorer, which run from a gene to the contig end, across other genes.

flank_bp = 0 is a measured zero: the locus reaches the contig end, or (between_args) touches the next
locus. arg_cut_by_contig_end = 1 says the contig stops inside the gene (a hit truncated at that end), so
the zero is not a gene with no flank beyond a complete copy. Absent data gives no flank rows at all: the
validation table has one row per sample and strategy, with status ok, ok_no_arg (finished, no ARG on any
contig), no_run, unfinished, seed_mismatch or no_seeds.

Coordinates: 1-based inclusive, as in arg_hits.tsv: flank_bp = flank_end - flank_start + 1, and both are
empty when flank_bp = 0. arg_start/arg_end delimit the locus, which no flank includes.

Inherited from arg_hits (same in total_flank_bp): hits are gapless, so a gene with an indel can end early
and its remainder counts as flank; a second copy of the same seed's gene on a contig is not reported.

Validation (OUT/flank_lengths.validation.tsv), per sample and strategy: the count_once sum against a base
mask built directly from the hits, and against total_flank_bp of the reference table; contigs and contigs
with an ARG likewise. correct_flank_bp and unscored_bp come from the truth scorer per contig, not per ARG
side, so they are carried along and only checked to fit inside the total. Exit status 1 on a mismatch.

Writes OUT/flank_lengths.tsv and OUT/flank_lengths.validation.tsv. Refuses to overwrite.

Usage: python cami_flank_lengths.py --cami-root runs/cami --out DIR
       [--benches bench_182133,...] [--reference runs/cami/simple_toy_human_gut/simple.tsv]
       [--seeds-from A-scaffold] [--strategies A-scaffold,T-contigs,...] [--recompute-hits] [--threads N]

--strategies limits the extraction to those arms (default: every arm in the benchmarks); the --seeds-from
arm is still read for the seeds when it is not among them. A listed arm found in no benchmark is an error.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from dataclasses import dataclass, field
from multiprocessing import Pool
from pathlib import Path
from typing import Any

from argextender.arg_hits import ArgHit, find_arg_hits
from argextender.targets import read_fasta_records

BENCHES = ("bench_182133", "bench_toy_extra", "bench_sasm", "bench_sasm_rest", "bench_sasm_k16")
DISPLAY = {"C": "C-graph-bandage", "C-sasm-k25": "C-graph-bandage-sasm-k25"}
FLANK_COLUMNS = (
    "sample",
    "strategy",
    "strategy_display",
    "scaffold_id",
    "scaffold_bp",
    "locus_index",
    "arg_id",
    "all_arg_ids",
    "arg_class",
    "arg_strand",
    "arg_start",
    "arg_end",
    "flank_side",
    "flank_type",
    "flank_bp",
    "flank_start",
    "flank_end",
    "arg_cut_by_contig_end",
    "count_once",
)
VALIDATION_COLUMNS = (
    "sample",
    "strategy",
    "strategy_display",
    "benchmark",
    "status",
    "hit_source",
    "contigs",
    "contigs_with_arg",
    "hits",
    "loci",
    "flank_rows",
    "zero_flanks",
    "zero_flanks_arg_cut",
    "all_rows_bp",
    "total_flank_bp",
    "mask_flank_bp",
    "ref_contigs",
    "ref_contigs_with_arg",
    "ref_total_flank_bp",
    "ref_correct_flank_bp",
    "ref_unscored_bp",
    "total_minus_ref",
    "check",
)


@dataclass
class Locus:
    start: int  # 1-based inclusive contig coordinates
    end: int
    hits: list[ArgHit] = field(default_factory=list)

    @property
    def best(self) -> ArgHit:
        """The representative hit: the rule of best_for_contig in arg_hits, within the locus."""
        return max(self.hits, key=lambda h: (h.identity * h.seed_coverage, h.seed_coverage, h.seed))

    def cut_by_contig_end(self, side: str) -> bool:
        left_end_cut = lambda h: h.truncated_5p if h.strand == "+" else h.truncated_3p  # noqa: E731
        right_end_cut = lambda h: h.truncated_3p if h.strand == "+" else h.truncated_5p  # noqa: E731
        return any((left_end_cut if side == "left" else right_end_cut)(h) for h in self.hits)


def merge_loci(hits: list[ArgHit]) -> list[Locus]:
    """Maximal runs of overlapping hits of one contig, by position. Touching hits stay separate."""
    loci: list[Locus] = []
    for h in sorted(hits, key=lambda x: (x.contig_start, x.contig_end)):
        if loci and h.contig_start <= loci[-1].end:
            loci[-1].end = max(loci[-1].end, h.contig_end)
            loci[-1].hits.append(h)
        else:
            loci.append(Locus(h.contig_start, h.contig_end, [h]))
    return loci


def flank_rows(contig: str, length: int, hits: list[ArgHit]) -> list[dict[str, Any]]:
    """The left and right flank of every locus of one contig (module docstring)."""
    rows: list[dict[str, Any]] = []
    loci = merge_loci(hits)
    for i, locus in enumerate(loci):
        best = locus.best
        first, last = i == 0, i == len(loci) - 1
        sides = (
            ("left", 1 if first else loci[i - 1].end + 1, locus.start - 1, first),
            ("right", locus.end + 1, length if last else loci[i + 1].start - 1, last),
        )
        for side, start, end, at_end in sides:
            bp = end - start + 1
            rows.append(
                {
                    "scaffold_id": contig,
                    "scaffold_bp": length,
                    "locus_index": i + 1,
                    "arg_id": best.seed,
                    "all_arg_ids": ",".join(sorted({h.seed for h in locus.hits})),
                    "arg_class": best.hit_class,
                    "arg_strand": best.strand,
                    "arg_start": locus.start,
                    "arg_end": locus.end,
                    "flank_side": side,
                    "flank_type": "contig_end" if at_end else "between_args",
                    "flank_bp": bp,
                    "flank_start": start if bp else "",
                    "flank_end": end if bp else "",
                    "arg_cut_by_contig_end": int(at_end and bp == 0 and locus.cut_by_contig_end(side)),
                    "count_once": int(at_end or side == "right"),
                }
            )
    return rows


def mask_flank_bp(length: int, hits: list[ArgHit]) -> int:
    """Non-ARG bases of a contig from a base mask, as cami_simple_eval.flank_bases counts them."""
    gene = bytearray(length)
    for h in hits:
        gene[h.contig_start - 1 : h.contig_end] = b"\x01" * (h.contig_end - h.contig_start + 1)
    return length - sum(gene)


def read_arg_hits(path: Path) -> list[ArgHit]:
    with path.open() as handle:
        return [
            ArgHit(
                r["contig"],
                int(r["contig_length"]),
                r["seed"],
                int(r["seed_length"]),
                float(r["identity"]),
                float(r["seed_coverage"]),
                int(r["seed_start"]),
                int(r["seed_end"]),
                int(r["contig_start"]),
                int(r["contig_end"]),
                r["strand"],
                r["truncated_5p"] == "1",
                r["truncated_3p"] == "1",
                int(r["upstream_flank_bp"]),
                int(r["downstream_flank_bp"]),
                r["class"],
                r["best_for_contig"] == "1",
            )
            for r in csv.DictReader(handle, delimiter="\t")
        ]


_SEEDS: list[tuple[str, str]] = []


def _set_seeds(seeds: list[tuple[str, str]]) -> None:
    global _SEEDS
    _SEEDS = seeds


def _contig_hits(contig: tuple[str, str]) -> list[ArgHit]:
    return find_arg_hits([contig], _SEEDS)


def compute_hits(contigs: dict[str, str], seeds: list[tuple[str, str]], threads: int) -> list[ArgHit]:
    with Pool(threads, _set_seeds, (seeds,)) as pool:
        return [h for part in pool.imap_unordered(_contig_hits, list(contigs.items())) for h in part]


def sample_key(sample: str) -> tuple[int, str]:
    m = re.search(r"(\d+)$", sample)
    return (int(m.group(1)) if m else -1, sample)


def discover(root: Path, benches: list[str]) -> dict[tuple[str, str], tuple[str, Path]]:
    """(sample, strategy) -> (benchmark, run directory). A run claimed by two benchmarks is an error."""
    runs: dict[tuple[str, str], tuple[str, Path]] = {}
    for bench in benches:
        for run in sorted((root / bench).glob("*/sample_*")):
            key = (run.name, run.parent.name)
            if key in runs:
                sys.exit(f"error: {key} is in both {runs[key][0]} and {bench}")
            runs[key] = (bench, run)
    return runs


def seed_names(records: list[tuple[str, str]]) -> set[str]:
    return {h.split()[0] for h, _ in records}


def extract_run(
    sample: str, strategy: str, run: Path, seeds: list[tuple[str, str]], recompute: bool, threads: int
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """One finished run: its validation fields and flank rows."""
    fasta = run / f"{sample}.fasta"
    manifest = run / f"{sample}.run_manifest.json"
    if not manifest.is_file() or not fasta.is_file():
        return {"status": "unfinished"}, []
    run_seeds = json.loads(manifest.read_text()).get("inputs", {}).get("seeds")
    if run_seeds is not None and {s.split()[0] for s in run_seeds} != seed_names(seeds):
        return {"status": "seed_mismatch"}, []  # an arm's own hits would not be comparable
    contigs = {h.split()[0]: s for h, s in read_fasta_records(fasta)}  # as the evaluation names them
    table = run / f"{sample}.arg_hits.tsv"
    if table.is_file() and not recompute:
        hits, source = read_arg_hits(table), "arg_hits.tsv"
    else:
        hits, source = compute_hits(contigs, seeds, threads), "find_arg_hits"
    by_contig: dict[str, list[ArgHit]] = {}
    for h in hits:
        if h.contig not in contigs or h.contig_length != len(contigs[h.contig]):
            sys.exit(f"error: {run}: hit on {h.contig} does not fit the contigs of {fasta}")
        if not 1 <= h.contig_start <= h.contig_end <= h.contig_length:
            sys.exit(f"error: {run}: hit on {h.contig} has coordinates outside the contig")
        by_contig.setdefault(h.contig, []).append(h)
    label = {"sample": sample, "strategy": strategy, "strategy_display": DISPLAY.get(strategy, strategy)}
    rows = [
        {**label, **r}
        for c in contigs  # FASTA order
        if c in by_contig
        for r in flank_rows(c, len(contigs[c]), by_contig[c])
    ]
    zero = [r for r in rows if r["flank_bp"] == 0]
    return (
        {
            "status": "ok" if rows else "ok_no_arg",
            "hit_source": source,
            "contigs": len(contigs),
            "contigs_with_arg": len(by_contig),
            "hits": len(hits),
            "loci": len(rows) // 2,
            "flank_rows": len(rows),
            "zero_flanks": len(zero),
            "zero_flanks_arg_cut": sum(r["arg_cut_by_contig_end"] for r in zero),
            "all_rows_bp": sum(r["flank_bp"] for r in rows),
            "total_flank_bp": sum(r["flank_bp"] for r in rows if r["count_once"]),
            "mask_flank_bp": sum(mask_flank_bp(len(contigs[c]), h) for c, h in by_contig.items()),
        },
        rows,
    )


def check_row(v: dict[str, Any], ref: dict[str, str] | None) -> None:
    """Fill the reference columns and `check` of one validation row."""
    if v["status"] not in ("ok", "ok_no_arg"):
        v["check"] = "no_data"
        return
    problems = []
    if v["total_flank_bp"] != v["mask_flank_bp"]:
        problems.append("rows_vs_mask")
    if ref is None:
        v["check"] = "; ".join(problems) or "no_reference"
        return
    total, correct, unscored = (int(ref[k]) for k in ("total_flank_bp", "correct_flank_bp", "unscored_bp"))
    v.update(
        ref_contigs=ref["contigs"],
        ref_contigs_with_arg=ref["contigs_with_arg"],
        ref_total_flank_bp=total,
        ref_correct_flank_bp=correct,
        ref_unscored_bp=unscored,
        total_minus_ref=v["total_flank_bp"] - total,
    )
    if v["total_flank_bp"] != total:
        problems.append("total_flank_bp")
    if v["contigs"] != int(ref["contigs"]):
        problems.append("contigs")
    if v["contigs_with_arg"] != int(ref["contigs_with_arg"]):
        problems.append("contigs_with_arg")
    if correct + unscored > v["total_flank_bp"]:
        problems.append("correct_plus_unscored_exceeds_total")
    v["check"] = "; ".join(problems) or "match"


def write_tsv(path: Path, columns: tuple[str, ...], rows: list[dict[str, Any]]) -> None:
    with path.open("w") as handle:
        handle.write("\t".join(columns) + "\n")
        for r in rows:
            handle.write("\t".join(str(r.get(c, "")) for c in columns) + "\n")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cami-root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--benches", default=",".join(BENCHES))
    p.add_argument("--reference", type=Path, help="simple.tsv of cami_simple_eval.py to validate against")
    p.add_argument("--seeds-from", default="A-scaffold", help="arm whose seeds.fasta holds the sample's seeds")
    p.add_argument("--strategies", default="", help="comma-separated arms to extract (default: all)")
    p.add_argument("--recompute-hits", action="store_true", help="ignore arg_hits.tsv; much slower")
    p.add_argument("--threads", type=int, default=1)
    a = p.parse_args()
    table, validation = a.out / "flank_lengths.tsv", a.out / "flank_lengths.validation.tsv"
    if table.exists() or validation.exists():
        sys.exit(f"error: {a.out} already holds an extraction")
    a.out.mkdir(parents=True, exist_ok=True)
    reference: dict[tuple[str, str], dict[str, str]] = {}
    if a.reference:
        with a.reference.open() as handle:
            reference = {(r["sample"], r["strategy"]): r for r in csv.DictReader(handle, delimiter="\t")}
    runs = discover(a.cami_root, [b for b in a.benches.split(",") if b])
    samples = sorted({s for s, _ in runs}, key=sample_key)
    strategies = sorted({x for _, x in runs})
    if a.strategies:
        wanted = [x for x in a.strategies.split(",") if x]
        missing = sorted(set(wanted) - set(strategies))
        if missing:
            sys.exit(f"error: no run of {', '.join(missing)} in {a.benches}")
        strategies = sorted(set(wanted))
    rows: list[dict[str, Any]] = []
    checks: list[dict[str, Any]] = []
    for sample in samples:
        source = runs.get((sample, a.seeds_from))
        seeds_fasta = None
        if source is not None and (source[1] / f"{sample}.run_manifest.json").is_file():
            m = json.loads((source[1] / f"{sample}.run_manifest.json").read_text())
            seeds_fasta = Path(m["work_dir"]) / "seeds.fasta"
        seeds = read_fasta_records(seeds_fasta) if seeds_fasta is not None and seeds_fasta.is_file() else None
        for strategy in strategies:
            bench, run = runs.get((sample, strategy), ("", None))
            v: dict[str, Any] = {
                "sample": sample,
                "strategy": strategy,
                "strategy_display": DISPLAY.get(strategy, strategy),
                "benchmark": bench,
            }
            if run is None:
                v["status"] = "no_run"
            elif seeds is None:
                v["status"] = "no_seeds"
            else:
                fields, flanks = extract_run(sample, strategy, run, seeds, a.recompute_hits, a.threads)
                v.update(fields)
                rows.extend(flanks)
            check_row(v, reference.get((sample, strategy)))
            checks.append(v)
            print(f"{sample} {strategy}: {v['status']} {v.get('flank_rows', '')} {v['check']}", flush=True)
    write_tsv(table, FLANK_COLUMNS, rows)
    write_tsv(validation, VALIDATION_COLUMNS, checks)
    bad = [v for v in checks if v["check"] not in ("match", "no_reference", "no_data")]
    print(f"{len(rows)} flanks in {table}; {len(bad)} of {len(checks)} sample/strategy pairs failed validation")
    if bad:
        sys.exit(1)


if __name__ == "__main__":
    main()
