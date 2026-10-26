"""ARG loci in a CAMI sample's source genomes (evaluation spec §3.6) from the prepared truth directory.

Input: the directory written by cami_truth_prepare.py (genomes/, gsa_intervals.tsv, sequences.tsv,
genome_map.tsv), the complete PanRes FASTA and its metadata (clusters), the sample's mapstat.filtered
(seeds), and the pinned minimap2. Writes OUT/annotation/ only:

  panres_vs_genomes.paf.gz  minimap2 alignments of every PanRes gene to the genomes (MINIMAP2_ANNOTATE)
  loci.tsv                  one row per locus: genome, ASV, coverage, coordinates (1-based), strand,
                            status (assigned / ambiguous / unassigned) and reason, best gene, cluster,
                            identity, gene coverage, runner-up cluster; and labels:
                              target          best cluster = a detected seed's cluster
                              recoverable     genome coverage >= 5x (spec §3.5)
                              in_gsa          the locus lies inside one GSA interval (represented by reads)
                              gsa_up/down_bp  GSA-represented flank beyond the gene, gene orientation
                              identical_copies  other loci with the identical gene sequence (genomes / ASVs)
                              unique_up/down_bp  flank (up to 5 kb, gene orientation) before the first
                                            segment of >= 200 bp that occurs elsewhere at >= 99% identity
                                            (repeat, shared mobile element, other strain); 5000 = none
                              shared_up/down  where those segments occur again: never resolved to one
                                            genome here, only labelled
  seeds.tsv                 per detected seed: cluster, loci, target loci (assigned, recoverable, in GSA,
                            ambiguous, shared contexts), or why none was found
  flank_hits.paf.gz         the context-sharing alignments of the 5 kb flank windows (minimap2 -x asm5)
  MANIFEST.sha256, README.md

Usage: python cami_truth_annotate.py --truth DIR --panres FA --panres-meta TSV --mapstat FILE
       --minimap2 PATH --threads N
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

from argextender.eval.annotate import MINIMAP2_ANNOTATE, Locus, build_loci, parse_paf
from argextender.targets import detected_references

FLANK_BP = 5_000  # = the per-side flank cap of the primary metric (spec)
SHARED_IDENTITY = 0.99
SHARED_MIN_BP = 200
# a shared repeat scores far below the window's own (self) alignment: keep all secondaries (-p 0)
MINIMAP2_FLANKS = ("-c", "-x", "asm5", "-N", "200", "-p", "0", "--secondary=yes")
RECOVERABLE_X = 5.0
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_fasta_dir(d: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    for f in sorted(d.iterdir()):
        name, chunks = None, []
        for line in f.read_text().splitlines():
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
        if name is not None:
            seqs[name] = "".join(chunks)
    return seqs


def rows(path: Path) -> list[dict[str, str]]:
    lines = path.read_text().splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, x.split("\t"), strict=True)) for x in lines[1:]]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def minimap2(cmd: list[str], target_files: list[Path], query: Path, out: Path, threads: int) -> list[str]:
    """Run minimap2 with the genome files streamed as one target; keep the PAF gzipped; return its lines."""
    target = "<(cat " + " ".join(f"'{f}'" for f in target_files) + ")"
    shell = f"'{cmd[0]}' {' '.join(cmd[1:])} -t {threads} -I 64G {target} '{query}'"
    res = subprocess.run(["bash", "-o", "pipefail", "-c", shell], capture_output=True, text=True, check=True)
    with gzip.open(out, "wt") as h:
        h.write(res.stdout)
    return res.stdout.splitlines()


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--truth", type=Path, required=True)
    p.add_argument("--panres", type=Path, required=True)
    p.add_argument("--panres-meta", type=Path, required=True)
    p.add_argument("--mapstat", type=Path, required=True)
    p.add_argument("--minimap2", required=True)
    p.add_argument("--threads", type=int, default=1)
    a = p.parse_args()
    out = a.truth / "annotation"
    if out.exists():
        sys.exit(f"error: {out} exists; refusing to overwrite")
    out.mkdir()
    genome_files = sorted((a.truth / "genomes").iterdir())
    seqs = read_fasta_dir(a.truth / "genomes")
    seq_info = {r["accession"]: r for r in rows(a.truth / "sequences.tsv")}
    gmap = {r["genome_file"]: r for r in rows(a.truth / "genome_map.tsv")}
    gsa: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for r in rows(a.truth / "gsa_intervals.tsv"):
        gsa[r["accession"]].append((int(r["start"]), int(r["end"])))
    clusters = {r["PanGene"]: r["member_of_PanGeneCluster"] for r in rows(a.panres_meta)}
    seeds = detected_references(a.mapstat)
    seed_clusters = {clusters.get(s, "") for s in seeds}

    # 1. PanRes vs genomes -> loci
    paf = minimap2(
        [a.minimap2, *MINIMAP2_ANNOTATE], genome_files, a.panres, out / "panres_vs_genomes.paf.gz", a.threads
    )
    loci = [lc for lc in build_loci(parse_paf(paf), clusters) if lc.best is not None]

    # 2. identical gene copies across genomes
    def gene_seq(lc: Locus) -> str:
        s = seqs[lc.sequence][lc.start - 1 : lc.end]
        return s if lc.best is not None and lc.best.strand == "+" else rc(s)

    by_seq: dict[str, list[Locus]] = defaultdict(list)
    for lc in loci:
        by_seq[hashlib.sha1(gene_seq(lc).encode()).hexdigest()].append(lc)

    # 3. flank windows (gene orientation, offset 0 next to the gene): segments that occur elsewhere
    windows = out / "flank_windows.fasta"
    window_len: dict[tuple[str, str], int] = {}
    with windows.open("w") as h:
        for lc in loci:
            if lc.status == "unassigned":
                continue
            s = seqs[lc.sequence]
            left = rc(s[max(0, lc.start - 1 - FLANK_BP) : lc.start - 1])  # read away from the gene
            right = s[lc.end : lc.end + FLANK_BP]
            plus = lc.best is not None and lc.best.strand == "+"
            for side, w in (("up", left if plus else right), ("down", right if plus else left)):
                window_len[(lc.id, side)] = len(w)
                if len(w) >= SHARED_MIN_BP:
                    h.write(f">{lc.id}|{side}|{len(w)}\n{w}\n")
    flank_paf = minimap2(
        [a.minimap2, *MINIMAP2_FLANKS],
        genome_files,
        windows,
        out / "flank_hits.paf.gz",
        a.threads,
    )
    windows.unlink()
    shared: dict[tuple[str, str], set[str]] = defaultdict(set)
    unique: dict[tuple[str, str], int] = dict(window_len)
    locus_by_id = {lc.id: lc for lc in loci}
    for line in flank_paf:
        f = line.split("\t")
        lid, side, _ = f[0].split("|")
        lc = locus_by_id[lid]
        q0, q1 = int(f[2]), int(f[3])
        t, t0, t1, matches, block = f[5], int(f[7]) + 1, int(f[8]), int(f[9]), int(f[10])
        own = t == lc.sequence and t0 <= lc.end + FLANK_BP and t1 >= lc.start - FLANK_BP
        if own or block == 0 or matches / block < SHARED_IDENTITY or q1 - q0 < SHARED_MIN_BP:
            continue
        asv = gmap.get(seq_info.get(t, {}).get("genome_file", ""), {}).get("asv", "?")
        shared[(lid, side)].add(f"{asv}:{t}:{t0}-{t1}@{q0}")
        unique[(lid, side)] = min(unique[(lid, side)], q0)

    # 4. loci table
    def gsa_room(lc: Locus) -> tuple[bool, int, int]:
        for s, e in gsa.get(lc.sequence, []):
            if s <= lc.start and e >= lc.end:
                left, right = lc.start - s, e - lc.end
                plus = lc.best is not None and lc.best.strand == "+"
                return True, (left if plus else right), (right if plus else left)
        return False, 0, 0

    cols = (
        "locus asv genome_file coverage accession start end strand status reason best_gene cluster identity "
        "gene_coverage runner_up_cluster runner_up_score target recoverable in_gsa gsa_up_bp gsa_down_bp "
        "identical_copies identical_copy_asvs unique_up_bp unique_down_bp shared_up shared_down"
    ).split()
    table = []
    for lc in loci:
        b = lc.best
        assert b is not None
        info = seq_info.get(lc.sequence, {})
        g = gmap.get(info.get("genome_file", ""), {})
        cov = float(g.get("coverage", "nan"))
        in_gsa, up, down = gsa_room(lc)
        copies = [x for x in by_seq[hashlib.sha1(gene_seq(lc).encode()).hexdigest()] if x is not lc]
        copy_asvs = sorted(
            {gmap.get(seq_info.get(x.sequence, {}).get("genome_file", ""), {}).get("asv", "?") for x in copies}
        )
        table.append(
            {
                "locus": lc.id,
                "asv": g.get("asv", "?"),
                "genome_file": info.get("genome_file", "?"),
                "coverage": cov,
                "accession": lc.sequence,
                "start": lc.start,
                "end": lc.end,
                "strand": b.strand,
                "status": lc.status,
                "reason": lc.reason,
                "best_gene": b.gene,
                "cluster": lc.cluster or "",
                "identity": round(b.identity, 4),
                "gene_coverage": round(b.gene_coverage, 4),
                "runner_up_cluster": lc.runner_up_cluster or "",
                "runner_up_score": "" if lc.runner_up_score is None else round(lc.runner_up_score, 4),
                "target": int(lc.status != "unassigned" and lc.cluster in seed_clusters),
                "recoverable": int(cov >= RECOVERABLE_X),
                "in_gsa": int(in_gsa),
                "gsa_up_bp": up,
                "gsa_down_bp": down,
                "identical_copies": len(copies),
                "identical_copy_asvs": ",".join(copy_asvs),
                "unique_up_bp": unique.get((lc.id, "up"), ""),
                "unique_down_bp": unique.get((lc.id, "down"), ""),
                "shared_up": ";".join(sorted(shared.get((lc.id, "up"), set()))[:20]),
                "shared_down": ";".join(sorted(shared.get((lc.id, "down"), set()))[:20]),
            }
        )
    with (out / "loci.tsv").open("w") as h:
        h.write("\t".join(cols) + "\n")
        h.writelines("\t".join(str(r[c]) for c in cols) + "\n" for r in table)

    # 5. seeds table
    scols = (
        "seed cluster loci_in_cluster targets_assigned targets_ambiguous targets_recoverable "
        "targets_recoverable_in_gsa targets_with_shared_context targets_with_identical_copies note"
    ).split()
    with (out / "seeds.tsv").open("w") as h:
        h.write("\t".join(scols) + "\n")
        for s in seeds:
            c = clusters.get(s, "")
            inc = [r for r in table if r["cluster"] == c and c]
            t = [r for r in inc if r["target"]]
            rec = [r for r in t if r["recoverable"]]
            note = "" if t else ("no locus in its cluster (divergent < 90%, absent or fragmented)" if not inc else "")
            h.write(
                "\t".join(
                    str(x)
                    for x in (
                        s,
                        c,
                        len(inc),
                        sum(r["status"] == "assigned" for r in t),
                        sum(r["status"] == "ambiguous" for r in t),
                        len(rec),
                        sum(r["in_gsa"] for r in rec),
                        sum(bool(r["shared_up"] or r["shared_down"]) for r in t),
                        sum(r["identical_copies"] > 0 for r in t),
                        note,
                    )
                )
                + "\n"
            )

    st = Counter(r["status"] for r in table)
    tg = [r for r in table if r["target"]]
    rec = [r for r in tg if r["recoverable"]]
    (out / "README.md").write_text(
        "# ARG loci in the source genomes (evaluation spec §3.6)\n\n"
        f"Written by `slurm/cami_truth_annotate.py`. PanRes: `{a.panres}` (SHA-256 {sha256(a.panres)}); "
        f"metadata `{a.panres_meta}`; seeds `{a.mapstat}` ({len(seeds)} detected references); minimap2 "
        f"`{a.minimap2}` with `{' '.join(MINIMAP2_ANNOTATE)}` (genes) "
        f"and `{' '.join(MINIMAP2_FLANKS)}` (5 kb flank windows; shared = >= 200 bp at >= 99% elsewhere).\n\n"
        f"Loci: {len(table)} ({dict(st)}). Target loci (seed clusters): {len(tg)}; recoverable (>= 5x): {len(rec)}; "
        f"recoverable and inside one GSA interval: {sum(r['in_gsa'] for r in rec)}.\n\n"
        "Ambiguous loci, identical copies and shared contexts are labelled, never resolved to one genome.\n"
    )
    files = sorted(x for x in out.iterdir() if x.is_file() and x.name != "MANIFEST.sha256")
    (out / "MANIFEST.sha256").write_text("".join(f"{sha256(x)}  {x.name}\n" for x in files))
    print(
        f"loci {len(table)} {dict(st)}; targets {len(tg)}; recoverable {len(rec)}; "
        f"recoverable in GSA {sum(r['in_gsa'] for r in rec)}; with shared context "
        f"{sum(bool(r['shared_up'] or r['shared_down']) for r in rec)}"
    )


if __name__ == "__main__":
    main()
