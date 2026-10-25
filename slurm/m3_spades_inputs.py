"""Diagnostic: are the FASTQ files given to SPAdes identical in the Perl and the Python run, round by round?

For each round, the Perl run's SPAdes inputs are rebuilt with the script's own
extractFastqById (argextender.legacy.perl_extract) from its recorded read list
and the original reads, and compared byte for byte with the Python round's
pool_1.fq / pool_2.fq / pool_s.fq. Writes a TSV and exits 1 on any difference.
Reads files only; changes nothing in either run.

Usage:
  python m3_spades_inputs.py --perl PERL_PREFIX --python PYTHON_PREFIX \
      --reads-1 R1 --reads-2 R2 --singletons S --out DIR
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from argextender.legacy.compare import snapshot_dirs
from argextender.legacy.harness import COMPARATORS, default_legacy_dir
from argextender.legacy.perl_extract import perl_extract


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--perl", type=Path, required=True)
    parser.add_argument("--python", type=Path, required=True)
    parser.add_argument("--reads-1", type=Path, required=True)
    parser.add_argument("--reads-2", type=Path, required=True)
    parser.add_argument("--singletons", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--perl-exe", default="perl")
    args = parser.parse_args()

    script = default_legacy_dir() / COMPARATORS["human_microbiome_stopfix"]
    snaps = snapshot_dirs(Path(f"{args.perl}.legacy_work") / "out.iters")
    rounds = sorted(p for p in Path(f"{args.python}.argx_work").glob("round_*") if p.is_dir())
    args.out.mkdir(parents=True, exist_ok=True)
    rows, failed = [], 0
    for i, (snap, rnd) in enumerate(zip(snaps, rounds, strict=False)):
        ids = snap / "recruit.tmp.target.reads"
        d = args.out / f"round_{i:03d}"
        d.mkdir(exist_ok=True)
        perl_files = {"1": d / "perl_1.fq", "2": d / "perl_2.fq", "s": d / "perl_s.fq"}
        inputs = {"1": args.reads_1, "2": args.reads_2, "s": args.singletons}
        perl_extract(script, ids, [(inputs[m], perl_files[m]) for m in ("1", "2", "s")], args.perl_exe)
        cells = []
        for m in ("1", "2", "s"):
            ours = rnd / f"pool_{m}.fq"
            a = perl_files[m].read_bytes()
            b = ours.read_bytes() if ours.is_file() else b""
            same = a == b
            failed += not same
            n_perl, n_py = a.count(b"\n") // 4, b.count(b"\n") // 4
            cells.append(f"{n_perl}/{n_py}/{'same' if same else 'DIFFERENT'}")
        rows.append(f"{i}\t" + "\t".join(cells))
        print(f"round {i:3d}: R1 {cells[0]}  R2 {cells[1]}  singletons {cells[2]}  (records Perl/Python)")
    (args.out / "spades_inputs.tsv").write_text("round\tR1\tR2\tsingletons\n" + "\n".join(rows) + "\n")
    if len(snaps) != len(rounds):
        print(f"round counts differ: Perl {len(snaps)}, Python {len(rounds)}")
        failed += 1
    print(f"SPAdes inputs: {'identical in all rounds' if not failed else f'{failed} differences'}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
