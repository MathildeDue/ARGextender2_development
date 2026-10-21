"""Deterministic synthetic fixtures for ARGextender development.

Fixture #1: a ~30 kb random replicon with one ARG (pan_27, blaCTX-M-15) from
the committed 20-gene PanRes subset, error-free paired-end 2 x 150 bp reads
(insert 270 +/- 20 bp) at ~30x, a singletons file and an empty singletons
file, and a truth table. For correctness checks only, never scientific claims.

Usage: python make_fixture.py OUT_DIR [--seed N]
"""

from __future__ import annotations

import argparse
import hashlib
import random
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
DB_SUBSET = HERE / "data" / "panres2_filtered_subset20.fasta"

COMPLEMENT = str.maketrans("ACGT", "TGCA")


@dataclass(frozen=True)
class FixtureSpec:
    name: str = "fixture1"
    seed: int = 20261021
    replicon_id: str = "synthetic_replicon_1"
    replicon_len: int = 30_000
    arg_id: str = "pan_27"
    arg_start: int = 14_001  # 1-based position of the first ARG base
    arg_strand: str = "+"
    read_len: int = 150
    insert_mean: int = 270
    insert_sd: int = 20
    coverage: float = 30.0
    n_singletons: int = 200


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = ""
    with path.open() as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif line:
                seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def build_replicon(spec: FixtureSpec, arg: str, rng: random.Random) -> str:
    arg_seq = arg if spec.arg_strand == "+" else revcomp(arg)
    before = spec.arg_start - 1
    after = spec.replicon_len - before - len(arg_seq)
    left = "".join(rng.choice("ACGT") for _ in range(before))
    right = "".join(rng.choice("ACGT") for _ in range(after))
    return left + arg_seq + right


def simulate_pairs(spec: FixtureSpec, replicon: str, rng: random.Random) -> list[tuple[str, str, str]]:
    """Return (name, R1, R2): R1 forward from the fragment start, R2 reverse complement of its end."""
    n_pairs = round(spec.coverage * len(replicon) / (2 * spec.read_len))
    pairs = []
    for i in range(n_pairs):
        insert = max(spec.read_len, round(rng.gauss(spec.insert_mean, spec.insert_sd)))
        start = rng.randrange(0, len(replicon) - insert + 1)
        fragment = replicon[start : start + insert]
        if rng.random() < 0.5:
            fragment = revcomp(fragment)
        r1 = fragment[: spec.read_len]
        r2 = revcomp(fragment)[: spec.read_len]
        pairs.append((f"{spec.name}_pair{i:06d}", r1, r2))
    return pairs


def simulate_singletons(spec: FixtureSpec, replicon: str, rng: random.Random) -> list[tuple[str, str]]:
    reads = []
    for i in range(spec.n_singletons):
        start = rng.randrange(0, len(replicon) - spec.read_len + 1)
        read = replicon[start : start + spec.read_len]
        if rng.random() < 0.5:
            read = revcomp(read)
        reads.append((f"{spec.name}_single{i:06d}", read))
    return reads


def write_fastq(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for name, seq in records:
            handle.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def write_fasta(path: Path, name: str, seq: str) -> None:
    with path.open("w") as handle:
        handle.write(f">{name}\n")
        for i in range(0, len(seq), 60):
            handle.write(seq[i : i + 60] + "\n")


DEFAULT_SPEC = FixtureSpec()


def make_fixture(out_dir: Path, spec: FixtureSpec = DEFAULT_SPEC) -> dict[str, Path]:
    """Write fixture files to out_dir and return their paths by role."""
    rng = random.Random(spec.seed)
    arg = read_fasta(DB_SUBSET)[spec.arg_id]
    replicon = build_replicon(spec, arg, rng)
    pairs = simulate_pairs(spec, replicon, rng)
    singletons = simulate_singletons(spec, replicon, rng)

    out_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "reference": out_dir / "reference.fasta",
        "read_1": out_dir / "reads_1.fastq",
        "read_2": out_dir / "reads_2.fastq",
        "singletons": out_dir / "reads_singleton.fastq",
        "singletons_empty": out_dir / "reads_singleton_empty.fastq",
        "truth": out_dir / "truth.tsv",
    }
    write_fasta(paths["reference"], spec.replicon_id, replicon)
    write_fastq(paths["read_1"], [(f"{n}/1", r1) for n, r1, _ in pairs])
    write_fastq(paths["read_2"], [(f"{n}/2", r2) for n, _, r2 in pairs])
    write_fastq(paths["singletons"], singletons)
    paths["singletons_empty"].write_text("")
    end = spec.arg_start + len(arg) - 1
    paths["truth"].write_text(
        "replicon_id\treplicon_len\targ_id\tstart\tend\tstrand\n"
        f"{spec.replicon_id}\t{len(replicon)}\t{spec.arg_id}\t{spec.arg_start}\t{end}\t{spec.arg_strand}\n"
    )
    return paths


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("out_dir", type=Path)
    parser.add_argument("--seed", type=int, default=FixtureSpec.seed)
    args = parser.parse_args()
    paths = make_fixture(args.out_dir, FixtureSpec(seed=args.seed))
    for role, path in paths.items():
        print(f"{role}\t{path}\t{sha256(path)}")


if __name__ == "__main__":
    main()
