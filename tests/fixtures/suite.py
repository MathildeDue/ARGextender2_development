"""M2 synthetic fixture suite: deterministic scenarios with full ground truth.

Each scenario is built from replicons (linear chromosomes or circular plasmids)
made of parts: random sequence, PanRes genes (optionally as a homolog at a set
identity), and named repeats shared between places (e.g. a synthetic IS
element). Reads are simulated per replicon at its own coverage; fragments on
circular replicons may wrap around the origin.

Output per scenario (format in docs/planning/03_evaluation_spec.md, §2):
  reference.fasta      all replicons
  replicons.tsv        id, length, topology, coverage
  instances.tsv        every gene placement (ARG instances) with coordinates and strand
  features.tsv         repeats and homolog/paralog regions
  reads_truth.tsv.gz   origin of every read
  reads_1.fastq, reads_2.fastq, reads_singleton.fastq
  scenario.json        parameters, seed and output checksums

Sequences are synthetic except the PanRes genes. For development only, never
for scientific claims (plan D15).

Usage: python suite.py OUT_DIR [--scenario NAME ...] [--list]
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import random
from dataclasses import asdict, dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
DB_M2 = HERE / "data" / "panres2_filtered_subset_m2.fasta"
CLUSTERS_M2 = HERE / "data" / "panres2_filtered_subset_m2_clusters.tsv"


def read_clusters(path: Path = CLUSTERS_M2) -> dict[str, str]:
    """PanRes gene id -> PanRes gene cluster (from the PanRes metadata)."""
    rows = path.read_text().splitlines()[1:]
    return {r.split("\t")[0]: r.split("\t")[1] for r in rows if r}


COMP = str.maketrans("ACGT", "TGCA")


# --- scenario description -----------------------------------------------------


@dataclass(frozen=True)
class Rand:
    length: int


@dataclass(frozen=True)
class Gene:
    db_id: str
    strand: str = "+"
    identity: float = 1.0  # < 1: a homolog of the PanRes gene with exactly this identity, not itself in PanRes


@dataclass(frozen=True)
class Repeat:
    name: str  # the same name always gives the same sequence within a scenario
    length: int
    strand: str = "+"


@dataclass(frozen=True)
class Paralog:
    """A copy of a region of another replicon at a set identity (V1 finding: KMA recruits such reads)."""

    replicon: str
    start: int
    end: int
    identity: float


Part = Rand | Gene | Repeat | Paralog


@dataclass(frozen=True)
class Replicon:
    id: str
    parts: tuple[Part, ...]
    topology: str = "linear"  # or "circular"
    coverage: float = 30.0


@dataclass(frozen=True)
class Scenario:
    name: str
    description: str
    replicons: tuple[Replicon, ...]
    seed: int
    error_rate: float = 0.0
    naming: str = "slash"  # slash | illumina | sra
    n_singletons: int = 200
    read_len: int = 150
    insert_mean: int = 270
    insert_sd: int = 20
    db: str = field(default=DB_M2.name)


def chrom(rid: str, *parts: Part, coverage: float = 30.0) -> Replicon:
    return Replicon(rid, tuple(parts), "linear", coverage)


def plasmid(rid: str, *parts: Part, coverage: float = 30.0) -> Replicon:
    return Replicon(rid, tuple(parts), "circular", coverage)


SCENARIOS: dict[str, Scenario] = {
    s.name: s
    for s in [
        Scenario(
            "F1_single_context",
            "One ARG (pan_27) in one chromosomal context.",
            (chrom("chr1", Rand(20_000), Gene("pan_27"), Rand(20_000)),),
            seed=101,
        ),
        Scenario(
            "F2_is_flanked_plasmid",
            "pan_27 on a circular plasmid between two copies of a synthetic IS element (1.3 kb); a third IS copy on"
            " the chromosome; the ARG is 500 bp from the plasmid origin, so its upstream context wraps; plasmid 3x"
            " chromosome coverage.",
            (
                chrom("chr1", Rand(25_000), Repeat("IS1", 1_300), Rand(25_000)),
                plasmid(
                    "pls1",
                    Rand(500),
                    Gene("pan_27"),
                    Rand(300),
                    Repeat("IS1", 1_300),
                    Rand(20_000),
                    Repeat("IS1", 1_300, "-"),
                    Rand(400),
                    coverage=90.0,
                ),
            ),
            seed=102,
        ),
        Scenario(
            "F3_two_contexts",
            "The same ARG (pan_27) in two different contexts: chromosome of host 1 and a plasmid of host 2.",
            (
                chrom("chr1", Rand(15_000), Gene("pan_27"), Rand(25_000)),
                plasmid("pls2", Rand(10_000), Gene("pan_27", "-"), Rand(20_000)),
            ),
            seed=103,
        ),
        Scenario(
            "F4_near_identical_alleles",
            "pan_27 (blaCTX-M-15) in one chromosome and pan_81 (blaCTX-M-101, 1 substitution) in another; the"
            " database holds both and further alleles.",
            (
                chrom("chr1", Rand(20_000), Gene("pan_27"), Rand(20_000)),
                chrom("chr2", Rand(18_000), Gene("pan_81", "-"), Rand(22_000)),
            ),
            seed=104,
        ),
        Scenario(
            "F5_ambiguous_overlapping_hits",
            "pan_27 immediately followed by a second ARG (pan_2, blaCMY-66) with no spacer, so reads span two ARG"
            " references; the database holds pan_27's alleles (97-99.9%), so pan_27 reads match several references.",
            (chrom("chr1", Rand(20_000), Gene("pan_27"), Gene("pan_2"), Rand(20_000)),),
            seed=105,
        ),
        Scenario(
            "F6_homologs_and_paralogs",
            "pan_27 in chr1; a 90%-identity homolog of pan_27 (not in PanRes) in chr2; and a 90%-identity copy of"
            " pan_27's 3 kb downstream flank in chr3 (V1: KMA recruits such reads).",
            (
                chrom("chr1", Rand(20_000), Gene("pan_27"), Rand(20_000)),
                chrom("chr2", Rand(20_000), Gene("pan_27", "+", 0.90), Rand(20_000)),
                chrom("chr3", Rand(10_000), Paralog("chr1", 20_876, 23_876, 0.90), Rand(10_000)),
            ),
            seed=106,
        ),
        Scenario(
            "F7_decoy",
            "pan_27 in chr1, and a decoy chromosome carrying four other PanRes genes (decoys for pan_27 recruitment).",
            (
                chrom("chr1", Rand(20_000), Gene("pan_27"), Rand(20_000)),
                chrom(
                    "decoy",
                    Rand(8_000),
                    Gene("pan_1"),
                    Rand(8_000),
                    Gene("pan_5", "-"),
                    Rand(8_000),
                    Gene("pan_9"),
                    Rand(8_000),
                    Gene("pan_16"),
                    Rand(8_000),
                ),
            ),
            seed=107,
        ),
        *[
            Scenario(
                f"F8_coverage_{cov}x",
                f"F1 at {cov}x coverage.",
                (chrom("chr1", Rand(20_000), Gene("pan_27"), Rand(20_000), coverage=float(cov)),),
                seed=108,
            )
            for cov in (5, 15, 50)
        ],
        Scenario(
            "F1e_errors",
            "F1 with 0.5% substitution errors.",
            (chrom("chr1", Rand(20_000), Gene("pan_27"), Rand(20_000)),),
            seed=101,
            error_rate=0.005,
        ),
        *[
            Scenario(
                f"F1n_{style}_names",
                f"F1 with {style}-style read names (mate-identifier tests, D26/D45).",
                (chrom("chr1", Rand(20_000), Gene("pan_27"), Rand(20_000)),),
                seed=101,
                naming=style,
            )
            for style in ("illumina", "sra")
        ],
    ]
}


# --- building -----------------------------------------------------------------


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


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


def substitute(rng: random.Random, seq: str, n: int) -> str:
    chars = list(seq)
    for pos in rng.sample(range(len(seq)), n):
        chars[pos] = rng.choice([b for b in "ACGT" if b != chars[pos]])
    return "".join(chars)


@dataclass
class Built:
    sequences: dict[str, str]
    instances: list[dict[str, object]]
    features: list[dict[str, object]]


def build(sc: Scenario, db: dict[str, str], clusters: dict[str, str]) -> Built:
    rng = random.Random(sc.seed)
    repeats: dict[str, str] = {}
    sequences: dict[str, str] = {}
    instances: list[dict[str, object]] = []
    features: list[dict[str, object]] = []
    for rep in sc.replicons:
        chunks: list[str] = []
        pos = 0
        for part in rep.parts:
            if isinstance(part, Rand):
                seq = "".join(rng.choices("ACGT", k=part.length))
            elif isinstance(part, Gene):
                gene = db[part.db_id]
                if part.identity < 1.0:
                    gene = substitute(rng, gene, round((1 - part.identity) * len(gene)))
                seq = gene if part.strand == "+" else revcomp(gene)
                instances.append(
                    {
                        "instance_id": f"{rep.id}:{part.db_id}:{pos + 1}",
                        "gene_id": part.db_id,
                        "in_database": part.identity == 1.0,
                        # a homolog that is not a PanRes gene belongs to no PanRes cluster
                        "gene_cluster": clusters[part.db_id] if part.identity == 1.0 else "",
                        "identity_to_gene": part.identity,
                        "replicon": rep.id,
                        "start": pos + 1,
                        "end": pos + len(seq),
                        "strand": part.strand,
                    }
                )
            elif isinstance(part, Repeat):
                base = repeats.setdefault(part.name, "".join(rng.choices("ACGT", k=part.length)))
                seq = base if part.strand == "+" else revcomp(base)
                features.append(
                    {
                        "feature": "repeat",
                        "name": part.name,
                        "replicon": rep.id,
                        "start": pos + 1,
                        "end": pos + len(seq),
                        "strand": part.strand,
                        "detail": "",
                    }
                )
            elif isinstance(part, Paralog):
                source = sequences[part.replicon][part.start : part.end]
                seq = substitute(rng, source, round((1 - part.identity) * len(source)))
                features.append(
                    {
                        "feature": "paralog",
                        "name": f"paralog_of_{part.replicon}",
                        "replicon": rep.id,
                        "start": pos + 1,
                        "end": pos + len(seq),
                        "strand": "+",
                        "detail": f"copy of {part.replicon}:{part.start + 1}-{part.end} at {part.identity}",
                    }
                )
            else:
                raise TypeError(part)
            chunks.append(seq)
            pos += len(seq)
        sequences[rep.id] = "".join(chunks)
    return Built(sequences, instances, features)


READ_NAME_STYLES = {
    "slash": lambda frag, mate: f"frag{frag:06d}/{mate}",
    "illumina": lambda frag, mate: f"SIM01:1:FC0001:1:1101:{frag}:1000 {mate}:N:0:ACGTACGT",
    "sra": lambda frag, mate: f"SRR0000002.{frag} {frag} length=150",
}


def add_errors(rng: random.Random, seq: str, rate: float) -> str:
    if rate <= 0:
        return seq
    n = rng.binomialvariate(len(seq), rate)
    return substitute(rng, seq, n) if n else seq


def window(genome: str, start: int, length: int, circular: bool) -> str:
    if circular and start + length > len(genome):
        return genome[start:] + genome[: start + length - len(genome)]
    return genome[start : start + length]


def simulate(sc: Scenario, built: Built, out: Path) -> None:
    rng = random.Random(sc.seed * 1000 + 7)
    name_of = READ_NAME_STYLES[sc.naming]
    rl = sc.read_len
    r1 = (out / "reads_1.fastq").open("w")
    r2 = (out / "reads_2.fastq").open("w")
    # fixed gzip timestamp and no file name in the header, so the bytes are reproducible
    raw_truth = (out / "reads_truth.tsv.gz").open("wb")
    truth = io.TextIOWrapper(gzip.GzipFile(filename="", mode="wb", fileobj=raw_truth, mtime=0))
    truth.write("read\tmate\tfile\treplicon\tstart\tend\tstrand\n")  # 1-based inclusive; end > length wraps
    frag = 0
    for rep in sc.replicons:
        genome = built.sequences[rep.id]
        circular = rep.topology == "circular"
        n_pairs = round(rep.coverage * len(genome) / (2 * rl))
        for _ in range(n_pairs):
            ins = max(rl, round(rng.gauss(sc.insert_mean, sc.insert_sd)))
            s = rng.randrange(0, len(genome) if circular else len(genome) - ins + 1)
            fragment = window(genome, s, ins, circular)
            forward = rng.random() < 0.5
            seq_r1 = fragment[:rl] if forward else revcomp(fragment)[:rl]
            seq_r2 = revcomp(fragment)[:rl] if forward else fragment[:rl]
            pos_r1 = s if forward else s + ins - rl
            pos_r2 = s + ins - rl if forward else s
            for mate, seq, p0, handle, fname, strand in (
                (1, seq_r1, pos_r1, r1, "reads_1.fastq", "+" if forward else "-"),
                (2, seq_r2, pos_r2, r2, "reads_2.fastq", "-" if forward else "+"),
            ):
                start = p0 % len(genome) if circular else p0
                name = name_of(frag, mate)
                handle.write(f"@{name}\n{add_errors(rng, seq, sc.error_rate)}\n+\n{'I' * rl}\n")
                truth.write(f"{name}\t{mate}\t{fname}\t{rep.id}\t{start + 1}\t{start + rl}\t{strand}\n")
            frag += 1
    r1.close()
    r2.close()
    with (out / "reads_singleton.fastq").open("w") as single:
        all_reps = list(sc.replicons)
        for i in range(sc.n_singletons):
            rep = all_reps[i % len(all_reps)]
            genome = built.sequences[rep.id]
            circular = rep.topology == "circular"
            s = rng.randrange(0, len(genome) if circular else len(genome) - rl + 1)
            seq = window(genome, s, rl, circular)
            strand = "+"
            if rng.random() < 0.5:
                seq, strand = revcomp(seq), "-"
            name = f"single{i:06d}"
            single.write(f"@{name}\n{add_errors(rng, seq, sc.error_rate)}\n+\n{'I' * rl}\n")
            truth.write(f"{name}\t0\treads_singleton.fastq\t{rep.id}\t{s + 1}\t{s + rl}\t{strand}\n")
    truth.close()
    raw_truth.close()


def write_tsv(path: Path, rows: list[dict[str, object]], columns: list[str]) -> None:
    with path.open("w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[c]) for c in columns) + "\n")


def sha256(path: Path) -> str:
    """SHA-256 of the file content; for .gz files, of the decompressed content (independent of zlib version)."""
    data = gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()
    return hashlib.sha256(data).hexdigest()


def make_scenario(name: str, out_root: Path) -> Path:
    sc = SCENARIOS[name]
    db = read_fasta(HERE / "data" / sc.db)
    built = build(sc, db, read_clusters())
    out = out_root / name
    out.mkdir(parents=True, exist_ok=True)
    with (out / "reference.fasta").open("w") as handle:
        for rid, seq in built.sequences.items():
            handle.write(f">{rid}\n")
            for i in range(0, len(seq), 60):
                handle.write(seq[i : i + 60] + "\n")
    write_tsv(
        out / "replicons.tsv",
        [
            {"replicon": r.id, "length": len(built.sequences[r.id]), "topology": r.topology, "coverage": r.coverage}
            for r in sc.replicons
        ],
        ["replicon", "length", "topology", "coverage"],
    )
    write_tsv(
        out / "instances.tsv",
        built.instances,
        [
            "instance_id",
            "gene_id",
            "gene_cluster",
            "in_database",
            "identity_to_gene",
            "replicon",
            "start",
            "end",
            "strand",
        ],
    )
    write_tsv(out / "features.tsv", built.features, ["feature", "name", "replicon", "start", "end", "strand", "detail"])
    simulate(sc, built, out)
    files = sorted(p.name for p in out.iterdir() if p.name != "scenario.json")
    meta = {
        "scenario": asdict(sc),
        "database": {"file": sc.db, "sha256": sha256(HERE / "data" / sc.db)},
        "sha256": {f: sha256(out / f) for f in files},
    }
    (out / "scenario.json").write_text(json.dumps(meta, indent=2, default=str) + "\n")
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("out_dir", type=Path, nargs="?")
    parser.add_argument("--scenario", nargs="*", default=None)
    parser.add_argument("--list", action="store_true")
    args = parser.parse_args()
    if args.list or args.out_dir is None:
        for name, sc in SCENARIOS.items():
            print(f"{name}\t{sc.description}")
        return
    for name in args.scenario or SCENARIOS:
        print(make_scenario(name, args.out_dir))


if __name__ == "__main__":
    main()
