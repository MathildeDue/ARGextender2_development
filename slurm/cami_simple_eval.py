"""Simple comparison of strategies on CAMI samples: one row per sample and strategy, final outputs only.

For each strategy (arm) of a benchmark, on its final output contigs (<sample>.fasta):

  contigs, output_bp, n50   the output contigs and their N50
  total_flank_bp            output bases outside the ARG genes, on contigs carrying an ARG; the ARG
                            positions come from the pipeline's own annotation (argextender.arg_hits,
                            the seeds of the benchmark), found the same way for every arm (also Perl)
  correct_flank_bp          flank bases that align contiguously to the true genome around the ARG
                            (the validated CAMI scorer: minimap2 -x asm5 on the sample's genomes),
                            counted once per base: the scorer scores each gene side from the gene to
                            the contig end, so on a contig with several ARGs the bases between them
                            belong to several sides; a base is correct if any side scores it correct
                            (a side's correct bases are the run next to the gene end)
  unscored_bp               flank bases the truth cannot judge (N gaps, ends of draft genomes) and
                            no side scores correct
  pct_correct               correct / (total flank - unscored)
  wall_h, peak_gb           run time and peak memory of the run (manifest, time.txt)

Every arm is scored against the same target loci: the seeds of a reference arm (default A-scaffold; all
Python arms share them) and their PanRes clusters (D52). No per-round and no read measures.

Writes OUT/simple.tsv. Refuses to overwrite.

Usage: python cami_simple_eval.py --bench runs/cami/bench_182133 --sample sample_0 [--sample ...]
       [--arms A-scaffold,A-graph-bandage,...] --truth-root runs/cami/truth --panres-meta TSV
       --minimap2 BIN --threads N --out DIR
"""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from pathlib import Path
from typing import Any

from cami_evaluate import build_index, score_contigs

from argextender.arg_hits import find_arg_hits
from argextender.eval.cami import load_truth
from argextender.eval.refscore import Assessment
from argextender.targets import read_fasta_records


def n50(lengths: list[int]) -> int:
    total, run = sum(lengths), 0
    for x in sorted(lengths, reverse=True):
        run += x
        if 2 * run >= total:
            return x
    return 0


def mark(mask: bytearray, x: Assessment, side: str, skip: int, n: int) -> None:
    """Set the contig bases `skip` .. `skip + n` (counted outwards from the gene end) of one gene side."""
    rightwards = (side == "down") == (x.locus.strand == "+")  # increasing genome coordinates outwards
    if (x.aln.strand == "+") == rightwards:  # contig coordinates increase outwards
        lo, hi = x.gene_q1 + skip, x.gene_q1 + skip + n
    else:
        lo, hi = x.gene_q0 - skip - n, x.gene_q0 - skip
    lo, hi = max(lo, 0), min(hi, len(mask))
    if hi > lo:
        mask[lo:hi] = b"\x01" * (hi - lo)


def flank_bases(
    contigs: dict[str, str], spans: dict[str, list[tuple[int, int]]], chosen: list[Assessment]
) -> tuple[int, int, int]:
    """Total, correct and unscored flank bases, each base counted once."""
    correct: dict[str, bytearray] = {}
    unscored: dict[str, bytearray] = {}
    for x in chosen:
        n = len(contigs[x.contig])
        for side in ("up", "down"):
            s = getattr(x, side)
            mark(correct.setdefault(x.contig, bytearray(n)), x, side, 0, s.correct)
            mark(unscored.setdefault(x.contig, bytearray(n)), x, side, s.correct + s.incorrect, s.unscored)
    total = good = unknown = 0
    for c, hits in spans.items():
        n = len(contigs[c])
        gene = bytearray(n)
        for a, b in hits:
            gene[min(a, b) - 1 : max(a, b)] = b"\x01" * (abs(b - a) + 1)
        ok, un = correct.get(c, bytearray(n)), unscored.get(c, bytearray(n))
        for i in range(n):
            if not gene[i]:
                total += 1
                if ok[i]:
                    good += 1
                elif un[i]:
                    unknown += 1
    return total, good, unknown


def peak_gb(run: Path) -> float | str:
    t = run / "time.txt"
    if not t.is_file():
        return ""
    rss = next((int(x.split()[-1]) for x in t.read_text().splitlines() if "Maximum resident" in x), None)
    return round(rss / 1e6, 2) if rss else ""


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bench", type=Path, required=True)
    p.add_argument("--sample", action="append", required=True)
    p.add_argument("--arms", default="", help="comma-separated; default: every arm with a run of the sample")
    p.add_argument("--seeds-from", default="A-scaffold", help="arm whose seeds define the targets")
    for x in ("--truth-root", "--panres-meta", "--out"):
        p.add_argument(x, type=Path, required=True)
    p.add_argument("--minimap2", required=True)
    p.add_argument("--threads", type=int, default=1)
    a = p.parse_args()
    if (a.out / "simple.tsv").exists():
        sys.exit(f"error: {a.out} already holds an evaluation")
    a.out.mkdir(parents=True, exist_ok=True)
    clusters = {
        r["PanGene"]: r["member_of_PanGeneCluster"] for r in csv.DictReader(a.panres_meta.open(), delimiter="\t")
    }
    rows: list[dict[str, Any]] = []
    for sample in a.sample:
        ref = a.bench / a.seeds_from / sample
        m_ref = json.loads((ref / f"{sample}.run_manifest.json").read_text())
        seeds = read_fasta_records(Path(m_ref["work_dir"]) / "seeds.fasta")
        truth = load_truth(a.truth_root / sample, [h for h, _ in seeds], clusters)
        arms = a.arms.split(",") if a.arms else sorted(d.name for d in a.bench.iterdir() if (d / sample).is_dir())
        index = build_index(a.minimap2, truth.genome_files, a.out / f"{sample}.asm5.mmi", a.threads, "asm5")
        for arm in arms:
            run = a.bench / arm / sample
            fasta = run / f"{sample}.fasta"
            if not (run / f"{sample}.run_manifest.json").is_file() or not fasta.is_file():
                rows.append({"sample": sample, "strategy": arm, "status": "no finished run"})
                continue
            m = json.loads((run / f"{sample}.run_manifest.json").read_text())
            contigs = {h.split()[0]: s for h, s in read_fasta_records(fasta)}  # as the scorer names them
            spans: dict[str, list[tuple[int, int]]] = {}
            for h in find_arg_hits(list(contigs.items()), seeds):
                spans.setdefault(h.contig, []).append((h.contig_start, h.contig_end))
            chosen, _, _ = score_contigs(fasta, truth, a.minimap2, index, a.threads)
            flank, correct, unscored = flank_bases(contigs, spans, chosen)
            lengths = [len(s) for s in contigs.values()]
            rows.append(
                {
                    "sample": sample,
                    "strategy": arm,
                    "status": "ok",
                    "contigs": len(contigs),
                    "output_bp": sum(lengths),
                    "n50": n50(lengths),
                    "contigs_with_arg": len(spans),
                    "total_flank_bp": flank,
                    "correct_flank_bp": correct,
                    "unscored_bp": unscored,
                    "pct_correct": round(100 * correct / (flank - unscored), 1) if flank > unscored else "",
                    "wall_h": round(m["resources"]["wall_seconds"] / 3600, 2),
                    "peak_gb": peak_gb(run),
                }
            )
            print(f"{sample} {arm}: {len(contigs)} contigs, flank {flank} bp, correct {correct} bp", flush=True)
        (a.out / f"{sample}.asm5.mmi").unlink(missing_ok=True)
    shutil.rmtree(a.out / "tmp", ignore_errors=True)
    cols = list(dict.fromkeys(k for r in rows for k in r))
    (a.out / "simple.tsv").write_text(
        "\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in rows)
    )
    print(f"{len(rows)} rows; table in {a.out / 'simple.tsv'}")


if __name__ == "__main__":
    main()
