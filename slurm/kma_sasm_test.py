"""KMA recruitment without read alignment (-sasm) and with longer k-mers, on saved rounds.

For each case (a saved round of an existing run: its target.fasta and the run's internal read copies,
read only) the round's recruitment is repeated with each variant

  sasm-kK    round targets indexed with -k K, recruitment flags as targetAsm.pl's plus -sasm (k-mer
             mapping only, no read alignment)

and compared with the run's own recruitment of that round (row `run`: the production KMA with read
alignment, index -m 14, k = 16; reads from its recruit.frag.gz; index and mapping wall times from the
round's file times, measured on the run's node, so only indicative).

Per variant: index and mapping wall time, CPU time and peak memory (the KMA process's own rusage);
whether .frag.gz was written (the recruited read list is read from it); recruited reads (direct) and
the assembler pool (both mates of every recruited pair, as a round does); overlap with the run; and,
for the union of all recruited reads, placement on the sample's CAMI genomes (minimap2 -x sr) and the
read categories of the CAMI evaluation (target_5kb, ... ; refreads).

Writes OUT/variants.tsv (one row per case and variant) and OUT/commands.tsv.

Usage: python kma_sasm_test.py --case WORK_DIR:ROUND [--case ...] --k 25,31 --kma BIN --minimap2 BIN
       --truth-root runs/cami/truth --panres-meta TSV --threads N --out DIR
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import shutil
import subprocess
import time
from collections import Counter
from pathlib import Path
from typing import Any

from argextender.eval.cami import load_truth
from argextender.eval.refreads import CATEGORIES, MINIMAP2_READS, ReadClassifier, read_origins, read_placements
from argextender.fastq import parse_internal_id, read_fastq
from argextender.readstore import StreamStore
from argextender.recruit.kma import RECRUIT_FLAGS, frag_query_names


def run(cmd: list[str], cwd: Path, log: Path) -> dict[str, Any]:
    """Run one command; its wall time, CPU time and peak memory from its own rusage (os.wait4)."""
    with log.open("a") as h:
        h.write("Running cmd:\t" + " ".join(cmd) + "\n")
        h.flush()
        t0 = time.perf_counter()
        p = subprocess.Popen(cmd, cwd=cwd, stdout=h, stderr=subprocess.STDOUT)
        _, status, ru = os.wait4(p.pid, 0)
    code = os.waitstatus_to_exitcode(status)
    return {
        "exit": code,
        "wall_s": round(time.perf_counter() - t0, 2),
        "cpu_s": round(ru.ru_utime + ru.ru_stime, 2),
        "peak_rss_kb": ru.ru_maxrss,
    }


def variants(ks: list[int]) -> list[tuple[str, tuple[str, ...], tuple[str, ...]]]:
    return [(f"sasm-k{k}", ("-k", str(k)), (*RECRUIT_FLAGS, "-sasm")) for k in ks]


def upstream(path: str) -> Path:
    """An input recorded by a run; ARGprofiler's CAMI Toy Gut results moved from results/ to
    results_cami_toy_human_gut/ (results/ now holds Strain Madness), so fall back to the new location."""
    p = Path(path)
    moved = Path(path.replace("/results/", "/results_cami_toy_human_gut/", 1))
    return p if p.is_file() or not moved.is_file() else moved


def pool_of(direct: set[tuple[int, str]]) -> int:
    pairs = {i for i, m in direct if m != "s"}
    return 2 * len(pairs) + sum(1 for _, m in direct if m == "s")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--case", action="append", required=True, help="WORK_DIR:ROUND, e.g. .../x.argx_work:7")
    p.add_argument("--k", default="25,31")
    p.add_argument("--kma", required=True)
    p.add_argument("--minimap2", required=True)
    for x in ("--truth-root", "--panres-meta", "--out"):
        p.add_argument(x, type=Path, required=True)
    p.add_argument("--threads", type=int, default=1)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    log = a.out / "kma.log"
    clusters = {
        r["PanGene"]: r["member_of_PanGeneCluster"] for r in csv.DictReader(a.panres_meta.open(), delimiter="\t")
    }
    rows: list[dict[str, Any]] = []
    commands: list[dict[str, Any]] = []
    for case in a.case:
        wd, rnd = case.rsplit(":", 1)
        work, rd = Path(wd), Path(wd) / f"round_{int(rnd):03d}"
        label = f"{work.parent.parent.name}/{work.parent.name}/{rd.name}"  # arm/sample/round
        cfg = json.loads((work / "checkpoint.json").read_text())["config"]
        sample = Path(cfg["reads_1"]).parent.name
        reads = [work / "reads" / f"reads_internal_{m}.fastq" for m in ("1", "2", "s")]
        reads = [r for r in reads if r.is_file()]
        scratch = a.out / "work" / label.replace("/", "_")
        scratch.mkdir(parents=True)
        shutil.copyfile(rd / "target.fasta", scratch / "target.fasta")
        own = frag_query_names(rd / "recruit.frag.gz")  # what the run itself recruited (with alignment)
        recruited: dict[str, set[tuple[int, str]]] = {"run": {parse_internal_id(n) for n in own}}
        mt = {f: (rd / f).stat().st_mtime for f in ("target.fasta", "target_db.comp.b", "recruit.frag.gz")}
        rows.append(
            {
                "case": label,
                "variant": "run",
                "template_bp": (rd / "target.fasta").stat().st_size,
                "index_wall_s": round(mt["target_db.comp.b"] - mt["target.fasta"], 1),
                "kma_wall_s": round(mt["recruit.frag.gz"] - mt["target_db.comp.b"], 1),
                "frag_written": 1,
                "recruited": len(own),
                "pool": pool_of(recruited["run"]),
            }
        )
        for name, iflags, rflags in variants([int(k) for k in a.k.split(",")]):
            d = scratch / name
            d.mkdir()
            ic = [a.kma, "index", "-i", str(scratch / "target.fasta"), "-o", str(d / "db"), *iflags]
            rc = [a.kma, "-i", *map(str, reads), "-o", str(d / "recruit"), "-tmp", "-t_db", str(d / "db")]
            rc += [*rflags, "-t", str(a.threads)]
            ri, rr = run(ic, d, log), run(rc, d, log)
            frag = d / "recruit.frag.gz"
            names = frag_query_names(frag) if frag.is_file() else set()
            recruited[name] = {parse_internal_id(n) for n in names}
            commands.append({"case": label, "variant": name, "index": " ".join(ic), "recruit": " ".join(rc)})
            rows.append(
                {
                    "case": label,
                    "variant": name,
                    "template_bp": (scratch / "target.fasta").stat().st_size,
                    "index_exit": ri["exit"],
                    "index_wall_s": ri["wall_s"],
                    "index_cpu_s": ri["cpu_s"],
                    "index_peak_rss_kb": ri["peak_rss_kb"],
                    "kma_exit": rr["exit"],
                    "kma_wall_s": rr["wall_s"],
                    "kma_cpu_s": rr["cpu_s"],
                    "kma_peak_rss_kb": rr["peak_rss_kb"],
                    "frag_written": int(frag.is_file()),
                    "recruited": len(names),
                    "pool": pool_of(recruited[name]),
                }
            )
            shutil.rmtree(d)
        # place the union of recruited reads once and label every read with the CAMI categories
        union = set().union(*recruited.values())
        rs = StreamStore(upstream(cfg["reads_1"]), upstream(cfg["reads_2"]), upstream(cfg["singletons"]), 0, 0)
        original = rs.names(union)
        fq = scratch / "union.fq"
        with fq.open("w") as h:
            for m, path in zip(("1", "2", "s"), reads, strict=False):
                for i, rec in enumerate(read_fastq(path)):
                    if (i, m) in original:
                        h.write(f"@{original[(i, m)]}\n{rec.seq}\n+\n{rec.qual}\n")
        seeds = [ln[1:].split()[0] for ln in (work / "seeds.fasta").read_text().splitlines() if ln.startswith(">")]
        truth = load_truth(a.truth_root / sample, seeds, clusters)
        files = " ".join(f"'{f}'" for f in truth.genome_files)
        cmd = f"'{a.minimap2}' {' '.join(MINIMAP2_READS)} -t {a.threads} <(cat {files}) '{fq}'"
        paf = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True, check=True)
        placements = read_placements(paf.stdout.splitlines())
        origins = read_origins(a.truth_root / sample / "reads_mapping.tsv.gz", set(original.values()))
        cls = ReadClassifier(truth.loci, truth.seq_genome)
        cat = {k: cls.category(n, placements.get(n), origins.get(n)) for k, n in original.items()}
        base = recruited["run"]
        base_on = {k for k in base if cat[k] == "target_5kb"}
        for r in rows:
            if r["case"] != label:
                continue
            got = recruited[r["variant"]]
            c = Counter(cat[k] for k in got)
            r.update({f"cat_{x}": c.get(x, 0) for x in CATEGORIES})
            r["precision_5kb"] = round(c.get("target_5kb", 0) / len(got), 4) if got else ""
            r["shared_with_run"] = len(got & base)
            r["only_this"] = len(got - base)
            r["only_run"] = len(base - got)
            r["run_target_5kb_kept"] = round(len(got & base_on) / len(base_on), 4) if base_on else ""
        shutil.rmtree(scratch)
        with gzip.open(a.out / f"placements_{label.replace('/', '_')}.paf.gz", "wt") as h:
            h.write(paf.stdout)
    (a.out / "work").rmdir()
    for name, tab in (("variants.tsv", rows), ("commands.tsv", commands)):
        cols = list(dict.fromkeys(k for r in tab for k in r))
        (a.out / name).write_text(
            "\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in tab)
        )
    print(f"{len(a.case)} cases, {len(rows) - len(a.case)} KMA runs without alignment; tables in {a.out}")


if __name__ == "__main__":
    main()
