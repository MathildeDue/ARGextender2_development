"""Ground truth of a fixture or truth-tier dataset (format: 03_evaluation_spec.md §2)."""

from __future__ import annotations

import csv
import gzip
from dataclasses import dataclass
from pathlib import Path

from argextender.eval.align import revcomp


@dataclass(frozen=True)
class Replicon:
    id: str
    sequence: str
    circular: bool
    coverage: float | None = None


@dataclass(frozen=True)
class Instance:
    """One copy of an ARG in a reference replicon (1-based inclusive coordinates)."""

    id: str
    gene_id: str
    replicon: str
    start: int
    end: int
    strand: str
    in_database: bool = True  # False: a homolog that is not itself a PanRes gene
    gene_cluster: str | None = None  # PanRes gene cluster (the allele rule uses it, spec §3.5)


@dataclass(frozen=True)
class Feature:
    feature: str  # e.g. "repeat", "paralog"
    name: str
    replicon: str
    start: int
    end: int


@dataclass(frozen=True)
class ReadOrigin:
    read: str
    mate: int  # 1, 2, or 0 for singletons
    replicon: str
    start: int  # 1-based; end > replicon length means the read wraps a circular origin
    end: int


@dataclass
class Truth:
    replicons: dict[str, Replicon]
    instances: list[Instance]
    features: list[Feature]

    def gene_sequence(self, inst: Instance) -> str:
        """The instance's sequence in gene orientation."""
        seq = self.replicons[inst.replicon].sequence[inst.start - 1 : inst.end]
        return seq if inst.strand == "+" else revcomp(seq)

    def context(self, inst: Instance, side: str, length: int) -> str:
        """Reference sequence read outwards from the instance, in gene orientation.

        side "down" = after the gene's 3' end, "up" = before its 5' end, read away
        from the gene. Circular replicons wrap; linear ones stop at their ends.
        """
        rep = self.replicons[inst.replicon]
        g = rep.sequence
        n = len(g)
        after = (side == "down") == (inst.strand == "+")  # genomic direction: after the instance end?
        gene_len = inst.end - inst.start + 1
        if after:
            start = inst.end  # 0-based index of the first base after the instance
            if rep.circular:
                seq = "".join(g[(start + i) % n] for i in range(min(length, n - gene_len)))
            else:
                seq = g[start : start + length]
            # read outwards from the gene = genome order: the "down" side of a + gene or the "up" side of a - gene
            return seq
        start = inst.start - 1  # bases before this index
        if rep.circular:
            k = min(length, n - gene_len)
            seq = "".join(g[(start - k + i) % n] for i in range(k))
        else:
            seq = g[max(0, start - length) : start]
        # read outwards = against genome order: reverse complement
        return revcomp(seq)


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = ""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif line:
                seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def _rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_truth(directory: Path) -> Truth:
    seqs = read_fasta(directory / "reference.fasta")
    reps = {}
    for row in _rows(directory / "replicons.tsv"):
        cov = row.get("coverage")
        reps[row["replicon"]] = Replicon(
            row["replicon"], seqs[row["replicon"]], row["topology"] == "circular", float(cov) if cov else None
        )
    instances = [
        Instance(
            r["instance_id"],
            r["gene_id"],
            r["replicon"],
            int(r["start"]),
            int(r["end"]),
            r["strand"],
            r.get("in_database", "True") == "True",
            r.get("gene_cluster") or None,
        )
        for r in _rows(directory / "instances.tsv")
    ]
    features = [
        Feature(r["feature"], r["name"], r["replicon"], int(r["start"]), int(r["end"]))
        for r in _rows(directory / "features.tsv")
    ]
    return Truth(reps, instances, features)


def load_read_origins(directory: Path) -> dict[str, list[ReadOrigin]]:
    """Read name -> origins (two entries when both mates share a name, e.g. SRA style)."""
    out: dict[str, list[ReadOrigin]] = {}
    for r in _rows(directory / "reads_truth.tsv.gz"):
        out.setdefault(r["read"], []).append(
            ReadOrigin(r["read"], int(r["mate"]), r["replicon"], int(r["start"]), int(r["end"]))
        )
    return out
