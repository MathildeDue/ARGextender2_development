#!/usr/bin/env python3
"""Reannotate EXISTING ARGextender contigs with the FINAL argextender.flanks parser.

Input manifest TSV: sample, strategy, contigs, seeds (absolute/relative paths).
No original run files are changed. This does not run ARGextender or SPAdes.

Requires the final ARGextender2 package on PYTHONPATH and KMA on PATH.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

FIELDS = ["sample", "strategy", "contigs", "seeds"]


def read_fasta_lengths(path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    key = None
    with path.open() as f:
        for line in f:
            if line.startswith(">"):
                key = line[1:].split()[0]
                if not key or key in lengths:
                    raise ValueError(f"Empty/duplicate FASTA ID in {path}: {key}")
                lengths[key] = 0
            elif line.strip():
                if key is None:
                    raise ValueError(f"Sequence before FASTA header in {path}")
                lengths[key] += len(line.strip())
    return lengths


def load_manifest(path: Path) -> list[dict]:
    with path.open(newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        if not rd.fieldnames or any(k not in rd.fieldnames for k in FIELDS):
            raise ValueError(f"Manifest must have columns: {', '.join(FIELDS)}")
        data = list(rd)
    if not data:
        raise ValueError("Manifest is empty")
    ids = set()
    for r in data:
        if not r["sample"] or not r["strategy"]:
            raise ValueError("Missing sample or strategy")
        key = (r["sample"], r["strategy"])
        if key in ids:
            raise ValueError(f"Duplicate sample/strategy: {key}")
        ids.add(key)
        for col in ("contigs", "seeds"):
            p = Path(os.path.expandvars(os.path.expanduser(r[col])))
            if not p.is_absolute():
                p = (path.resolve().parent / p).resolve()
            if not p.is_file():
                raise FileNotFoundError(f"{key}: missing {col}: {p}")
            r[col] = p
    return data


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def run(cmd: list[str], log: Path) -> None:
    with log.open("a") as f:
        f.write("$ " + " ".join(map(str, cmd)) + "\n")
        f.flush()
        subprocess.run([str(x) for x in cmd], stdout=f, stderr=subprocess.STDOUT, check=True)


def summarize(rows: list[dict], sample: str, strategy: str, n_contigs: int) -> dict:
    classes = Counter(r["class"] for r in rows)
    totals = lambda subset, side: sum(int(r[side]) for r in subset)
    result = {
        "sample": sample, "strategy": strategy,
        "contigs": n_contigs,
        "contigs_with_arg": len({r["contig"] for r in rows}),
        "contigs_with_multiple_args": sum(n > 1 for n in Counter(r["contig"] for r in rows).values()),
        "hits_all": len(rows),
        "hits_complete": classes["complete"],
        "hits_partial_truncated": classes["partial-truncated"],
        "hits_partial_internal": classes["partial-internal"],
        "hits_partial_total": classes["partial-truncated"] + classes["partial-internal"],
    }
    for label, subset in (
        ("all", rows),
        ("complete", [r for r in rows if r["class"] == "complete"]),
        ("partial", [r for r in rows if r["class"].startswith("partial-")]),
        ("best_only", [r for r in rows if str(r["best_for_contig"]) in ("1", "True", "true")]),
    ):
        up = totals(subset, "upstream_flank_bp")
        down = totals(subset, "downstream_flank_bp")
        result.update({f"{label}_upstream_bp": up,
                       f"{label}_downstream_bp": down,
                       f"{label}_total_bp": up + down})
    return result


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        wr.writeheader()
        wr.writerows(rows)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True, help="New non-existing output directory")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--kma", default="kma")
    ap.add_argument("--expected-package-root", type=Path, help="Assert final argextender package originates here")
    ap.add_argument("--compare", type=Path, help="Optional original ARGextender2 .arg_hits.tsv for a ONE-run manifest")
    args = ap.parse_args(argv)
    if args.threads < 1:
        ap.error("threads must be >= 1")
    manifest = load_manifest(args.manifest)
    # Fail fast if the older development package shadows the final implementation.
    import argextender.flanks as flanks
    module_file = Path(flanks.__file__).resolve()
    if args.expected_package_root and not module_file.is_relative_to(args.expected_package_root.resolve()):
        ap.error(f"Wrong flanks module imported: {module_file}")
    if args.compare and len(manifest) != 1:
        ap.error("--compare needs exactly one manifest row")
    if args.out.exists():
        ap.error(f"Output exists (refusing to overwrite): {args.out}")
    if shutil.which(args.kma) is None:
        ap.error(f"KMA not available: {args.kma}")
    args.out.mkdir(parents=True)
    log = args.out / "commands.log"
    hitrows: list[dict] = []
    summaries: list[dict] = []
    metadata = {"flanks_module": str(module_file), "threads": args.threads,
                "manifest": str(args.manifest.resolve()), "runs": []}
    # Cache seed indexes by checksum; strategies for a sample typically share seeds.
    cache: dict[str, Path] = {}
    for i, row in enumerate(manifest):
        sample, strategy = row["sample"], row["strategy"]
        contigs, seeds = row["contigs"], row["seeds"]
        digest = sha256(seeds)
        if digest not in cache:
            db = args.out / "work" / "db" / digest[:16] / "selection"
            db.parent.mkdir(parents=True, exist_ok=True)
            run([args.kma, "index", "-i", str(seeds), "-o", str(db), "-m", "14"], log)
            cache[digest] = db
        lengths = read_fasta_lengths(contigs)
        seed_lengths = read_fasta_lengths(seeds)
        sam_prefix = args.out / "work" / "placement" / f"run_{i:04d}"
        sam_prefix.parent.mkdir(parents=True, exist_ok=True)
        # Matches the placement command identified in final ARGextender2 Kma.place.
        sam = Path(str(sam_prefix) + ".sam")

        cmd = [
            args.kma, "-i", str(contigs), "-o", str(sam_prefix),
            "-tmp", "-t_db", str(cache[digest]),
            "-ID", "50", "-na", "-nc", "-a", "-proxi", "-0.7",
            "-t", str(args.threads), "-sam"
        ]

        with sam.open("w") as sam_file, log.open("a") as log_file:
            subprocess.run(
                cmd,
                stdout=sam_file,
                stderr=log_file,
                check=True
            )
        if not sam.is_file():
            raise FileNotFoundError(f"Expected SAM not found: {sam}. Inspect {log} and Kma.place API")
        hits = flanks.parse_sam(sam, lengths, seed_lengths)
        run_rows = []
        for h in hits:
            entry = {"sample": sample, "strategy": strategy,
                     "contig": h.contig, "contig_length": h.contig_length,
                     "seed": h.seed, "seed_length": h.seed_length,
                     "identity": h.identity, "seed_coverage": h.seed_coverage,
                     "seed_start": h.seed_start, "seed_end": h.seed_end,
                     "contig_start": h.contig_start, "contig_end": h.contig_end,
                     "strand": h.strand, "upstream_flank_bp": h.upstream_flank_bp,
                     "downstream_flank_bp": h.downstream_flank_bp,
                     "class": h.hit_class, "best_for_contig": int(h.best_for_contig),
                     "flank_bp": h.flank_bp,
                     "contigs_path": str(contigs), "seeds_path": str(seeds)}
            run_rows.append(entry)
        if any(int(r["upstream_flank_bp"]) + int(r["downstream_flank_bp"]) != int(r["flank_bp"]) for r in run_rows):
            raise AssertionError("Inconsistent flank sum")
        hitrows += run_rows
        summaries.append(summarize(run_rows, sample, strategy, len(lengths)))
        metadata["runs"].append({"sample": sample, "strategy": strategy,
                                 "contigs": str(contigs), "contigs_sha256": sha256(contigs),
                                 "seeds": str(seeds), "seeds_sha256": digest})
        print(f"{sample} / {strategy}: {len(run_rows)} hits; "
              f"{summaries[-1]['all_total_bp']:,} ARG-associated flank bp", flush=True)
    hitrows.sort(key=lambda r: (r["sample"], r["strategy"], r["contig"], r["seed"], int(r["contig_start"]), int(r["contig_end"])))
    summaries.sort(key=lambda r: (r["sample"], r["strategy"]))
    hit_fields = ["sample", "strategy", *flanks.COLUMNS, "flank_bp", "contigs_path", "seeds_path"]
    write_tsv(args.out / "hits.tsv", hitrows, hit_fields)
    write_tsv(args.out / "summary.tsv", summaries, list(summaries[0]))
    aggregate = defaultdict(list)
    for x in summaries:
        aggregate[x["strategy"]].append(x)
    by_strategy = []
    for strategy, runs_ in sorted(aggregate.items()):
        r = {"strategy": strategy, "samples": len(runs_)}
        for col in summaries[0]:
            if col not in ("sample", "strategy"):
                r[col] = sum(int(z[col]) for z in runs_)
        by_strategy.append(r)
    write_tsv(args.out / "summary_by_strategy.tsv", by_strategy, list(by_strategy[0]))
    if args.compare:
        with args.compare.open(newline="") as f:
            original = list(csv.DictReader(f, delimiter="\t"))
        # Compare the actual 15 output columns; do not compare order of rows.
        fields = list(flanks.COLUMNS)
        canonical = lambda rows: sorted(tuple(str(r[c]) for c in fields) for r in rows)
        assert canonical(hitrows) == canonical(original), (
            "Pilot annotations differ from the original .arg_hits.tsv; DO NOT proceed to all runs")
        (args.out / "pilot_check.txt").write_text("PASS: all 15 arg_hits columns match original, ignoring row order\n")
    (args.out / "provenance.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print("Done:", args.out)


if __name__ == "__main__":
    main()
