"""Evaluate CAMI A/B/C runs against the frozen truth (plan 08 §3; docs/planning/11_CAMI_evaluation.md).

For each arm's run (runs/cami/<job>/<arm>/<sample>/<sample>):
  reads        recruited reads of all arms (reads_history) are pooled, extracted once from the input
               FASTQs, placed with minimap2 (`refreads.MINIMAP2_READS`) on the sample's genomes and
               labelled with their CAMI genome (reads_mapping.tsv.gz). Per recruitment round: the active
               pool and all reads recruited so far, by category (on-target within 5 / 20 kb, target genome
               far, near a non-target ARG locus, other, ambiguous, unplaced, human), precision, recall
               relative to the union of on-target reads recruited by any arm, and the frontier.
  assemblies   every scheduled assembly's selected scaffolds (A: all rounds; B: every N-th and the last;
               C: the last) and the final output, placed with minimap2 (`refscore.MINIMAP2_CONTIGS`) and
               scored (correct / incorrect flank, joins, credited loci, instance and context recovery,
               variant bands, contigs without a target).
Per arm also: status (INCOMPLETE with the stop reason if fewer than --rounds rounds), wall time, peak
memory (workflow and job), KMA / SPAdes calls, disk use, read-pool growth; the primary metric split
into targets with a unique context and targets with identical copies or shared contexts.
Writes OUT/{summary,rounds,assemblies,final_loci,final_contigs}.tsv. Exits 1 if an arm is missing or
incomplete.

Usage: python cami_evaluate.py --runs runs/cami/JOB --sample sample_4 --truth runs/cami/truth/sample_4
       --mapstat FILE --minimap2 PATH --threads N --out DIR [--arms A-graph,A-scaffold,B3-graph,C]
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

from argextender.config import graph_anchor_rule
from argextender.eval.cami import CamiTruth, load_truth
from argextender.eval.refreads import (
    MINIMAP2_READS,
    ReadClassifier,
    read_origins,
    read_placements,
    read_set_metrics,
)
from argextender.eval.refscore import MINIMAP2_CONTIGS, assess, parse_paf, per_locus, summary, variant_band
from argextender.eval.truth import read_fasta
from argextender.fastq import read_fastq

ARMS = ("A-graph", "A-scaffold", "B3-graph", "C")


def run_minimap2(
    minimap2: str, opts: tuple[str, ...], target: Path | list[Path], query: Path, threads: int
) -> list[str]:
    if isinstance(target, list):
        tgt = "<(cat " + " ".join(f"'{f}'" for f in target) + ")"
    else:
        tgt = f"'{target}'"
    cmd = f"'{minimap2}' {' '.join(opts)} -t {threads} {tgt} '{query}'"
    res = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True, check=True)
    return res.stdout.splitlines()


def build_index(minimap2: str, genomes: list[Path], out: Path, threads: int, preset: str) -> Path:
    if not out.is_file():
        tgt = " ".join(f"'{f}'" for f in genomes)
        cmd = f"'{minimap2}' -x {preset} -I 64G -t {threads} -d '{out}' <(cat {tgt})"
        subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True, capture_output=True)
    return out


def history(prefix: Path) -> list[dict[str, str]]:
    with gzip.open(f"{prefix}.reads_history.tsv.gz", "rt") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def pool_names(rd: Path, by_record: dict[tuple[int, str], str]) -> set[str]:
    """The round's active pool: pool.json (B/C, record indices) or the pool FASTQs (A)."""
    if (rd / "pool.json").is_file():
        p = json.loads((rd / "pool.json").read_text())
        names = {by_record[(i, m)] for i in p["pairs"] for m in ("1", "2") if (i, m) in by_record}
        return names | {by_record[(i, "s")] for i in p["singles"] if (i, "s") in by_record}
    out = set()
    for f in ("pool_1.fq", "pool_2.fq", "pool_s.fq"):
        if (rd / f).is_file():
            out |= {r.name for r in read_fastq(rd / f)}
    return out


def score_contigs(fasta: Path, truth: CamiTruth, minimap2: str, index: Path, threads: int) -> tuple[Any, Any, Any]:
    contigs = read_fasta(fasta) if fasta.is_file() and fasta.stat().st_size else {}
    if not contigs:
        return [], [], {}
    alns = parse_paf(run_minimap2(minimap2, MINIMAP2_CONTIGS, index, fasta, threads))
    chosen, off = assess(alns, contigs, truth.loci)
    return chosen, off, contigs


def score_contigs_thresholds(
    fasta: Path, truth: CamiTruth, minimap2: str, index: Path, threads: int, max_diffs: list[int]
) -> tuple[dict[int, Any], dict[int, Any], Any]:
    """As score_contigs, once per window threshold (differences allowed per 100 bp; D60), from one minimap2 run."""
    contigs = read_fasta(fasta) if fasta.is_file() and fasta.stat().st_size else {}
    if not contigs:
        return {d: [] for d in max_diffs}, {d: [] for d in max_diffs}, {}
    alns = parse_paf(run_minimap2(minimap2, MINIMAP2_CONTIGS, index, fasta, threads))
    chosen, off = {}, {}
    for d in max_diffs:
        chosen[d], off[d] = assess(alns, contigs, truth.loci, d)
    return chosen, off, contigs


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--runs", type=Path, required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--truth", type=Path, required=True)
    p.add_argument("--mapstat", type=Path, help="accepted for older job scripts; the seeds come from the runs")
    p.add_argument(
        "--panres-meta",
        type=Path,
        help="PanRes metadata (PanGenes.tsv): recompute the targets from the runs' seeds' clusters (D52); "
        "without it the truth's frozen target labels are used",
    )
    p.add_argument("--minimap2", required=True)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--arms", default=",".join(ARMS))
    p.add_argument("--rounds", type=int, default=15, help="recruitment rounds every run must complete")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    out = a.out
    out.mkdir(parents=True, exist_ok=True)
    arms = [x for x in a.arms.split(",") if x]
    problems: list[str] = []
    runs: dict[str, tuple[Path, dict[str, Any]]] = {}
    for arm in arms:
        prefix = a.runs / arm / a.sample / a.sample
        mf = Path(f"{prefix}.run_manifest.json")
        if not mf.is_file():
            problems.append(f"{arm}: no run manifest at {mf}")
            continue
        runs[arm] = (prefix, json.loads(mf.read_text()))
    # the seeds come from the runs themselves (every arm must share them)
    seed_sets = {arm: tuple(m["inputs"]["seeds"]) for arm, (_, m) in runs.items()}
    if len(set(seed_sets.values())) > 1:
        problems.append(
            "the arms were run with different seeds: " + ", ".join(f"{k} {len(v)}" for k, v in seed_sets.items())
        )
    seeds = next(iter(seed_sets.values()), None)
    clusters = (
        {r["PanGene"]: r["member_of_PanGeneCluster"] for r in csv.DictReader(a.panres_meta.open(), delimiter="\t")}
        if a.panres_meta is not None
        else None
    )
    truth = load_truth(a.truth, seeds, clusters)
    cls = ReadClassifier(truth.loci, truth.seq_genome)

    # 1. recruited reads of all arms: extract once, place once, label with the CAMI genome
    hist = {arm: history(prefix) for arm, (prefix, _) in runs.items()}
    union = {r["read"] for h in hist.values() for r in h}
    recruited = out / "recruited_reads.fq"
    if runs:
        cfg = next(iter(runs.values()))[1]["config"]
        with recruited.open("w") as h:
            for key in ("reads_1", "reads_2", "singletons"):
                if cfg.get(key):
                    for rec in read_fastq(Path(cfg[key])):
                        if rec.name in union:
                            h.write(f"@{rec.name}\n{rec.seq}\n+\n{rec.qual}\n")
    paf = run_minimap2(a.minimap2, MINIMAP2_READS, truth.genome_files, recruited, a.threads) if union else []
    with gzip.open(out / "recruited_reads.paf.gz", "wt") as h:
        h.write("\n".join(paf) + "\n")
    placements = read_placements(paf)
    origins = read_origins(a.truth / "reads_mapping.tsv.gz", union)
    recruited.unlink(missing_ok=True)
    on_target_union = {n for n in union if cls.category(n, placements.get(n), origins.get(n)) == "target_5kb"}

    # 2. per arm: rounds (reads) and assemblies (contigs)
    index = build_index(a.minimap2, truth.genome_files, out / "genomes.asm5.mmi", a.threads, "asm5")
    round_rows, asm_rows, summary_rows, loci_rows, contig_rows = [], [], [], [], []
    for arm, (prefix, m) in runs.items():
        work = Path(m["work_dir"])
        by_record = {(int(r["record"]), r["mate"]): r["read"] for r in hist[arm]}
        first = {r["read"]: int(r["first_round"]) for r in hist[arm]}
        rt = list(csv.DictReader(Path(f"{prefix}.rounds.tsv").open(), delimiter="\t"))
        for row in rt:
            r = int(row["round"])
            rd = work / f"round_{r:03d}"
            pool = pool_names(rd, by_record)
            cum = {n for n, f in first.items() if f <= r}
            rec: dict[str, Any] = {"arm": arm, "recruitment_round": r + 1, "assembled": row["assembled"] == "1"}
            rec["new_reads"] = sum(1 for f in first.values() if f == r)
            rec.update(read_set_metrics(pool, placements, origins, cls, "pool"))
            rec.update(read_set_metrics(cum, placements, origins, cls, "cumulative"))
            on = {n for n in cum if n in on_target_union}
            rec["cumulative_recall_5kb_relative_to_union_of_arms"] = (
                round(len(on) / len(on_target_union), 4) if on_target_union else ""
            )
            round_rows.append(rec)
            if rec["assembled"]:
                chosen, off, contigs = score_contigs(rd / "selected.fasta", truth, a.minimap2, index, a.threads)
                asm_rows.append({"arm": arm, "recruitment_round": r + 1, **summary(chosen, off, contigs, truth.loci)})
        chosen, off, contigs = score_contigs(Path(f"{prefix}.fasta"), truth, a.minimap2, index, a.threads)
        final = summary(chosen, off, contigs, truth.loci)
        last = round_rows[-1] if round_rows and round_rows[-1]["arm"] == arm else {}
        n_rounds = m.get("recruitment_rounds", len(rt))
        status = (
            f"completed ({a.rounds} rounds)"
            if n_rounds == a.rounds
            else (f"INCOMPLETE: {n_rounds} of {a.rounds} rounds, stopped by {m['stopped_by']}")
        )
        if n_rounds != a.rounds:
            problems.append(f"{arm}: {status}")
        pools = [int(x["pool_reads"]) for x in round_rows if x["arm"] == arm]
        job_time = prefix.parent / "time.txt"
        job_rss = (
            next(
                (
                    int(line.split()[-1])
                    for line in job_time.read_text().splitlines()
                    if "Maximum resident set size" in line
                ),
                "",
            )
            if job_time.is_file()
            else ""
        )
        summary_rows.append(
            {
                "arm": arm,
                "status": status,
                "recruitment_rounds": n_rounds,
                "assembly_rounds": ",".join(map(str, m.get("assembly_rounds", []))),
                "stopped_by": m["stopped_by"],
                "graph_anchor_rule": graph_anchor_rule(m["config"]) or "",
                **{f"final_{k}": v for k, v in final.items()},
                **{k: v for k, v in last.items() if k.startswith("cumulative_")},
                "absolute_recall": "not computed (needs every read placed; recall here is relative to the union "
                "of on-target reads recruited by any arm)",
                "wall_seconds": m["resources"]["wall_seconds"],
                "peak_rss_kb_children": m["resources"].get("peak_rss_kb_children", ""),
                "job_peak_rss_kb": job_rss,
                "kma_calls": m.get("tool_calls", {}).get("kma", ""),
                "spades_calls": m.get("tool_calls", {}).get("spades.py", ""),
                "disk_bytes_run": sum(f.stat().st_size for f in prefix.parent.rglob("*") if f.is_file()),
                "disk_bytes_rounds": sum(f.stat().st_size for f in work.glob("round_*/**/*") if f.is_file()),
                "pool_reads_round1": pools[0] if pools else "",
                "pool_reads_max": max(pools, default=""),
                "pool_reads_last": pools[-1] if pools else "",
            }
        )
        credited = per_locus(chosen)
        for lc in truth.loci:
            if lc.target and lc.recoverable:
                x = credited.get(lc.id)
                loci_rows.append(
                    {
                        "arm": arm,
                        "locus": lc.id,
                        "status": lc.status,
                        "variant_band": variant_band(lc.seed_identity),
                        "seed_identity": lc.seed_identity,
                        "contig": x.contig if x else "",
                        "correct_up": x.up.correct if x else 0,
                        "correct_down": x.down.correct if x else 0,
                        "incorrect_up": x.up.incorrect if x else 0,
                        "incorrect_down": x.down.incorrect if x else 0,
                        "end_up": x.up.reason if x else "",
                        "end_down": x.down.reason if x else "",
                        "unique_up": lc.unique_up,
                        "unique_down": lc.unique_down,
                        "gsa_up": lc.gsa_up,
                        "gsa_down": lc.gsa_down,
                        "instance_recovered": int(bool(x and x.instance_recovered)),
                    }
                )
        for x in chosen:
            contig_rows.append(
                {
                    "arm": arm,
                    "contig": x.contig,
                    "locus": x.locus.id,
                    "target": x.aln.target,
                    "correct_up": x.up.correct,
                    "incorrect_up": x.up.incorrect,
                    "unscored_up": x.up.unscored,
                    "end_up": x.up.reason,
                    "correct_down": x.down.correct,
                    "incorrect_down": x.down.incorrect,
                    "unscored_down": x.down.unscored,
                    "end_down": x.down.reason,
                    "tied_loci": ",".join(x.tied),
                }
            )
    for name, tab in (
        ("summary", summary_rows),
        ("rounds", round_rows),
        ("assemblies", asm_rows),
        ("final_loci", loci_rows),
        ("final_contigs", contig_rows),
    ):
        cols = list(dict.fromkeys(k for r in tab for k in r))
        with (out / f"{name}.tsv").open("w") as h:
            h.write("\t".join(cols) + "\n")
            for r in tab:
                h.write(
                    "\t".join(
                        "" if r.get(c) is None else str(int(r[c]) if isinstance(r.get(c), bool) else r.get(c, ""))
                        for c in cols
                    )
                    + "\n"
                )
    for x in problems:
        print("PROBLEM:", x)
    print(f"{len(runs)} arms evaluated; {len(problems)} problem(s); tables in {out}")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
