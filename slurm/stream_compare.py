"""Compare streamed runs (read_store=stream) with in-memory runs of the same inputs, byte for byte.

For every arm: each round's targets, recruited read names, pool FASTQs / pool lists, selections, next
targets and history (decompressed); the internal read copies and seeds; the final outputs (gzip files
compared by content). Rounds are compared up to the shorter run (C is validated on its first rounds).
Also tabulates runtime, peak memory (job) and disk use of both. Writes OUT/compare.tsv and
OUT/resources.tsv; exits 1 if any file differs.

Usage: python stream_compare.py --stream runs/cami/stream_J --memory runs/cami/182030 --sample sample_4 --out DIR
       [--arms A-scaffold,A-graph,B3-graph,C] [--final-arms A-scaffold,A-graph,B3-graph]
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

ROUND_FILES = (
    "target.fasta",
    "recruited_reads.txt",
    "pool_1.fq",
    "pool_2.fq",
    "pool_s.fq",
    "pool.json",
    "selected.fasta",
    "next_targets.fasta",
    "history_new.tsv.gz",
)
OUTPUT_SUFFIXES = (".fasta", ".gfa", ".frag.gz", ".frag_raw.gz", ".arg_hits.tsv", ".targets.tsv", ".schedule.tsv")


def digest(p: Path) -> tuple[str, int] | None:
    """SHA-256 and length of a file's content (gzip files: of the decompressed content), read in chunks."""
    if not p.is_file():
        return None
    with p.open("rb") as probe:
        gz = p.suffix == ".gz" and probe.read(2) == b"\x1f\x8b"
    h, n = hashlib.sha256(), 0
    with gzip.open(p, "rb") if gz else p.open("rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
            n += len(block)
    return h.hexdigest(), n


def compare(stream: Path, memory: Path, final: bool) -> tuple[list[dict[str, Any]], int]:
    """Rows (file, equal) for one arm; the number of differing files."""
    ms = json.loads(Path(f"{stream}.run_manifest.json").read_text())
    mm = json.loads(Path(f"{memory}.run_manifest.json").read_text())
    ws, wm = Path(ms["work_dir"]), Path(mm["work_dir"])
    n = min(len(list(ws.glob("round_*"))), len(list(wm.glob("round_*"))))
    pairs: list[tuple[str, Path, Path]] = [("seeds.fasta", ws / "seeds.fasta", wm / "seeds.fasta")]
    pairs += [(f"reads/{p.name}", p, wm / "reads" / p.name) for p in sorted((ws / "reads").glob("*.fastq"))]
    for r in range(n):
        rd = f"round_{r:03d}"
        pairs += [(f"{rd}/{f}", ws / rd / f, wm / rd / f) for f in ROUND_FILES]
    if final:
        pairs += [(f"output{s}", Path(f"{stream}{s}"), Path(f"{memory}{s}")) for s in OUTPUT_SUFFIXES]
        pairs += [
            ("output.reads_history", Path(f"{stream}.reads_history.tsv.gz"), Path(f"{memory}.reads_history.tsv.gz"))
        ]
    rows, bad = [], 0
    for label, a, b in pairs:
        ca, cb = digest(a), digest(b)
        if ca is None and cb is None:
            continue
        equal = ca == cb
        bad += not equal
        rows.append(
            {"file": label, "equal": int(equal), "bytes_stream": ca[1] if ca else 0, "bytes_memory": cb[1] if cb else 0}
        )
    return rows, bad


def resources(prefix: Path) -> dict[str, Any]:
    m = json.loads(Path(f"{prefix}.run_manifest.json").read_text())
    t = prefix.parent / "time.txt"
    rss = (
        next((int(x.split()[-1]) for x in t.read_text().splitlines() if "Maximum resident" in x), None)
        if t.is_file()
        else None
    )
    rounds = [line.split("\t") for line in Path(f"{prefix}.rounds.tsv").read_text().splitlines()]
    sec = [float(r[rounds[0].index("seconds")]) for r in rounds[1:]]
    return {
        "rounds": len(sec),
        "wall_min": round(m["resources"]["wall_seconds"] / 60, 1),
        "job_peak_gb": round(rss / 1e6, 2) if rss else "",
        "mean_round_s": round(sum(sec) / len(sec), 1) if sec else "",
        "disk_gb": round(sum(f.stat().st_size for f in prefix.parent.rglob("*") if f.is_file()) / 1e9, 2),
        "read_store": m["config"].get("read_store", "memory"),
    }


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--stream", type=Path, required=True)
    p.add_argument("--memory", type=Path, required=True)
    p.add_argument("--sample", default="sample_4")
    p.add_argument("--arms", default="A-scaffold,A-graph,B3-graph,C")
    p.add_argument("--final-arms", default="A-scaffold,A-graph,B3-graph", help="arms whose final outputs are compared")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    all_rows, res_rows, total_bad = [], [], 0
    finals = set(a.final_arms.split(","))
    for arm in a.arms.split(","):
        ps, pm = a.stream / arm / a.sample / a.sample, a.memory / arm / a.sample / a.sample
        if not Path(f"{ps}.run_manifest.json").is_file() or not Path(f"{pm}.run_manifest.json").is_file():
            print(f"PROBLEM: {arm}: a run is missing")
            total_bad += 1
            continue
        rows, bad = compare(ps, pm, arm in finals)
        total_bad += bad
        all_rows += [{"arm": arm, **r} for r in rows]
        for label, prefix in (("stream", ps), ("memory", pm)):
            res_rows.append({"arm": arm, "store": label, **resources(prefix)})
        print(f"{arm}: {len(rows)} files compared, {bad} differ")
    for name, rows in (("compare.tsv", all_rows), ("resources.tsv", res_rows)):
        cols = list(dict.fromkeys(k for r in rows for k in r))
        (a.out / name).write_text(
            "\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in rows)
        )
    print((a.out / "resources.tsv").read_text())
    sys.exit(1 if total_bad else 0)


if __name__ == "__main__":
    main()
