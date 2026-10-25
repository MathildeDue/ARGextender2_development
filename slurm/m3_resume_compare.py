"""Compare an uninterrupted Python run with a killed-and-resumed one (M3 checkpoint/resume acceptance).

The four outputs, arg_hits.tsv, the read history and rounds.tsv (without
timings) must be identical, the first session must really have been killed
(GNU timeout reports 124 when it killed the command, 137 if the kill came from
elsewhere), and the resumed run's manifest must record the resume.

Usage: python m3_resume_compare.py --whole PREFIX --resumed PREFIX --first-exit CODE
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from pathlib import Path

FILES = (".fasta", ".gfa", ".frag.gz", ".frag_raw.gz", ".arg_hits.tsv", ".reads_history.tsv.gz")


def content(path: Path) -> bytes:
    data = path.read_bytes()
    return gzip.decompress(data) if path.suffix == ".gz" and data else data


def rounds(prefix: Path) -> list[dict[str, str]]:
    rows = csv.DictReader(Path(f"{prefix}.rounds.tsv").open(), delimiter="\t")
    return [{k: v for k, v in r.items() if k != "seconds"} for r in rows]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--whole", type=Path, required=True)
    parser.add_argument("--resumed", type=Path, required=True)
    parser.add_argument("--first-exit", type=int, required=True)
    args = parser.parse_args()

    problems = [s for s in FILES if content(Path(f"{args.whole}{s}")) != content(Path(f"{args.resumed}{s}"))]
    if rounds(args.whole) != rounds(args.resumed):
        problems.append("rounds.tsv")
    manifest = json.loads(Path(f"{args.resumed}.run_manifest.json").read_text())
    if args.first_exit not in (124, 137):
        problems.append(f"the first session was not killed (exit {args.first_exit}); adjust ARGX_KILL_AFTER")
    if not manifest.get("resumed"):
        problems.append("the manifest does not record the resume")
    events = [json.loads(line)["event"] for line in Path(manifest["work_dir"], "events.jsonl").read_text().splitlines()]
    print(
        f"sessions: {len(manifest.get('sessions', []))}; discarded incomplete rounds: "
        f"{events.count('discarded_incomplete_round')}; rounds: {manifest['rounds']}"
    )
    print("RESUME CHECK:", "identical outputs" if not problems else "DIFFERENT: " + ", ".join(problems))
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
