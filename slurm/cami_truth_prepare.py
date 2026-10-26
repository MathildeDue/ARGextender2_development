"""Prepare the CAMI ground-truth working directory for one sample (docs/planning/10_CAMI_GSA_assessment.md §6).

Reads the CAMI archives (strictly read-only, streamed; nothing is extracted in place) and writes only
to OUT (must not exist):

  genomes/<original file name>   the sample's microbial source genomes, records unchanged
  gsa/<original member name>     the sample's GSA FASTAs, uncompressed, records unchanged
  genome_map.tsv                 ASV ID, genome file, coverage (coverage_<n>.tsv), sequences, bp, GSA contigs/bp
  sequences.tsv                  accession, genome file, ASV ID, length, GSA bp
  gsa_intervals.tsv              GSA contig ID, ASV ID, accession, start, end (1-based inclusive), length,
                                 and whether its sequence equals the genome at those coordinates
  reads_mapping.tsv.gz           the member of <sample>_reads.tar.gz, byte-identical
  reads_per_genome.tsv           simulated reads per CAMI genome ID (from reads_mapping)
  excluded.tsv                   GSA members not prepared (human genome, empty files) and why
  sources.tsv                    the archives used: size, SHA-256
  MANIFEST.sha256                SHA-256 of every file written

GSA headers: `<accession>_from_<start>_to_<end>_total_<length>`; plasmid copies carry a leading digit
(`0NZ_…`), resolved by dropping it when the accession itself is not a genome sequence. The human genome
(GSA `hASV*`) is excluded by decision (2026-10-26).

Usage: python cami_truth_prepare.py --cami DIR --sample 4 --out DIR
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import re
import sys
import tarfile
from collections import Counter
from pathlib import Path

HEADER = re.compile(r"^(?P<acc>.+)_from_(?P<start>\d+)_to_(?P<end>\d+)_total_(?P<length>\d+)$")
EXCLUDE_PREFIXES = ("hASV",)  # human genome: not part of the microbial evaluation


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def fasta(text: str) -> list[tuple[str, str]]:
    out, head, seq = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if head is not None:
                out.append((head, "".join(seq)))
            head, seq = line[1:], []
        else:
            seq.append(line.strip())
    if head is not None:
        out.append((head, "".join(seq)))
    return out


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cami", type=Path, required=True)
    p.add_argument("--sample", required=True, help="sample number, e.g. 4")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    raw, n, out = a.cami, a.sample, a.out
    if out.exists():
        sys.exit(f"error: {out} exists; refusing to overwrite")
    (out / "genomes").mkdir(parents=True)
    (out / "gsa").mkdir()
    archives = [
        "coverages.tar.gz",
        f"sample_{n}_gsa.tar.gz",
        "source_genomes.tar.gz",
        f"sample_{n}_reads.tar.gz",
    ]

    # coverage
    cov: dict[str, float] = {}
    with tarfile.open(raw / "coverages.tar.gz") as t:
        member = t.extractfile(f"coverages/coverage_{n}.tsv")
        assert member is not None
        for line in member.read().decode().splitlines():
            g, c = line.split("\t")
            cov[g] = float(c)

    # GSA: write members unchanged (uncompressed), collect intervals
    gsa: dict[str, list[tuple[str, str, int, int, int, str]]] = {}  # asv -> [(id, acc, start, end, length, seq)]
    excluded = []
    with tarfile.open(raw / f"sample_{n}_gsa.tar.gz", "r|gz") as tar:
        for m in tar:
            if not m.isfile():
                continue
            name = m.name.split("/")[-1]
            asv = name.removeprefix(f"sample{n}_").removesuffix("_gsa.fasta.gz")
            f = tar.extractfile(m)
            assert f is not None
            text = gzip.decompress(f.read()).decode()
            if asv.startswith(EXCLUDE_PREFIXES):
                excluded.append((name, asv, "human genome excluded (decision 2026-10-26)"))
                continue
            recs = fasta(text)
            if not recs:
                excluded.append((name, asv, "empty GSA file (no covered interval)"))
                continue
            (out / "gsa" / name.removesuffix(".gz")).write_text(text)
            rows = []
            for head, seq in recs:
                cid = head.split()[0]
                mm = HEADER.match(cid)
                if mm is None:
                    sys.exit(f"error: unexpected GSA header {cid!r} in {name}")
                rows.append((cid, mm["acc"], int(mm["start"]), int(mm["end"]), int(mm["length"]), seq))
            gsa[asv] = rows
    wanted = {r[1] for rows in gsa.values() for r in rows}
    wanted |= {acc[1:] for acc in wanted if acc[:1].isdigit()}

    # source genomes: keep the files holding any wanted accession, records unchanged
    genome_seqs: dict[str, str] = {}
    acc_file: dict[str, str] = {}
    with tarfile.open(raw / "source_genomes.tar.gz", "r|gz") as tar:
        for m in tar:
            if not m.isfile():
                continue
            name = m.name.split("/")[-1]
            f = tar.extractfile(m)
            assert f is not None
            data = f.read()
            text = (gzip.decompress(data) if name.endswith(".gz") else data).decode()
            recs = fasta(text)
            if not any(h.split()[0] in wanted for h, _ in recs):
                continue
            (out / "genomes" / name.removesuffix(".gz")).write_text(text)
            for h, s in recs:
                acc_file[h.split()[0]] = name.removesuffix(".gz")
                genome_seqs[h.split()[0]] = s

    # validate GSA coordinates against the genome sequences; write tables
    def resolve(acc: str) -> str | None:
        if acc in genome_seqs:
            return acc
        return acc[1:] if acc[:1].isdigit() and acc[1:] in genome_seqs else None

    gsa_bp_acc: Counter[str] = Counter()
    asv_file: dict[str, str] = {}
    problems = []
    with (out / "gsa_intervals.tsv").open("w") as h:
        h.write("gsa_contig\tasv\taccession\tstart\tend\tlength\tmatches_genome\n")
        for asv, rows in sorted(gsa.items()):
            for cid, acc, s, e, length, seq in rows:
                racc = resolve(acc)
                ok = racc is not None and e - s + 1 == length == len(seq) and genome_seqs[racc][s - 1 : e] == seq
                if racc is None:
                    problems.append(f"{asv}: accession {acc} not in the source genomes")
                else:
                    gsa_bp_acc[racc] += length
                    files = asv_file.setdefault(asv, acc_file[racc])
                    if files != acc_file[racc]:
                        problems.append(f"{asv}: contigs from two genome files")
                h.write(f"{cid}\t{asv}\t{racc or acc}\t{s}\t{e}\t{length}\t{int(ok)}\n")
    file_asv = {f: a for a, f in asv_file.items()}
    with (out / "sequences.tsv").open("w") as h:
        h.write("accession\tgenome_file\tasv\tlength\tgsa_bp\n")
        for acc, s in sorted(genome_seqs.items()):
            f = acc_file[acc]
            h.write(f"{acc}\t{f}\t{file_asv.get(f, '')}\t{len(s)}\t{gsa_bp_acc[acc]}\n")
    with (out / "genome_map.tsv").open("w") as h:
        h.write("asv\tgenome_file\tcoverage\tsequences\tgenome_bp\tgsa_contigs\tgsa_bp\tgsa_fraction\n")
        for asv, f in sorted(asv_file.items()):
            accs = [x for x, g in acc_file.items() if g == f]
            bp = sum(len(genome_seqs[x]) for x in accs)
            gbp = sum(gsa_bp_acc[x] for x in accs)
            c = cov.get(f.removesuffix(".gz"), cov.get(f, float("nan")))
            h.write(f"{asv}\t{f}\t{c}\t{len(accs)}\t{bp}\t{len(gsa[asv])}\t{gbp}\t{gbp / bp:.4f}\n")
    with (out / "excluded.tsv").open("w") as h:
        h.write("gsa_member\tasv\treason\n")
        h.writelines(f"{x}\t{y}\t{z}\n" for x, y, z in excluded)

    # read origins: the reads_mapping member, byte-identical, and reads per genome
    with tarfile.open(raw / f"sample_{n}_reads.tar.gz", "r|gz") as tar:
        for m in tar:
            if m.name.endswith("/reads_mapping.tsv.gz"):
                f = tar.extractfile(m)
                assert f is not None
                (out / "reads_mapping.tsv.gz").write_bytes(f.read())
                break
        else:
            sys.exit("error: reads_mapping.tsv.gz not in the reads archive")
    per_genome: Counter[str] = Counter()
    with gzip.open(out / "reads_mapping.tsv.gz", "rt") as f:
        for line in f:
            if not line.startswith("#"):
                per_genome[line.split("\t", 2)[1]] += 1
    with (out / "reads_per_genome.tsv").open("w") as h:
        h.write("asv\treads\n")
        h.writelines(f"{k}\t{v}\n" for k, v in sorted(per_genome.items()))

    with (out / "sources.tsv").open("w") as h:
        h.write("archive\tbytes\tsha256\n")
        for name in archives:
            h.write(f"{name}\t{(raw / name).stat().st_size}\t{sha256(raw / name)}\n")
    files = sorted(x for x in out.rglob("*") if x.is_file() and x.name != "MANIFEST.sha256")
    (out / "MANIFEST.sha256").write_text("".join(f"{sha256(x)}  {x.relative_to(out)}\n" for x in files))

    n_gsa = sum(len(r) for r in gsa.values())
    bad = sum(1 for line in (out / "gsa_intervals.tsv").read_text().splitlines()[1:] if line.endswith("\t0"))
    print(f"GSA files prepared: {len(gsa)}; excluded: {len(excluded)}; GSA contigs: {n_gsa}")
    total_bp = sum(map(len, genome_seqs.values()))
    print(f"genome files: {len(set(acc_file.values()))}; sequences: {len(genome_seqs)}; bp: {total_bp}")
    print(f"GSA contigs not equal to the genome at their coordinates: {bad}")
    print(f"reads in reads_mapping: {sum(per_genome.values())} over {len(per_genome)} genome IDs")
    for x in problems[:20]:
        print("PROBLEM:", x)
    sys.exit(1 if problems or bad else 0)


if __name__ == "__main__":
    main()
