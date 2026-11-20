#!/usr/bin/env python3
"""Runtime, assembly and flank table for the strategies of a paired-flank folder.

One row per sample x strategy found in CORRECT/validation.tsv (which names each run's benchmark folder):
  node, commit, rounds    from the run manifest (first session)
  wall_h                  wall time of the run (manifest resources.wall_seconds)
  cpu_h                   CPU time = user + system time of argextender itself plus all child tools
                          (KMA, SPAdes, Bandage), from the run's own rusage in the manifest
  cpu_self_h, cpu_tools_h the two parts of cpu_h
  peak_gb                 maximum resident set size from time.txt (GNU time)
  contigs, output_bp, n50 of the final assembly SAMPLE.fasta (N50 as in cami_simple_eval.py)
  primary_args            rows of PAIRED/paired_primary.tsv (one per strategy and match_id)
  raw_flank_bp            sum of upstream_bp + downstream_bp of those rows
  correct_flank_bp        sum of their correct bp (CORRECT/correct_flanks.tsv, 95%/100 bp windows);
                          copy-ambiguous sides have no value and are left out
  ambiguous_sides, ambiguous_side_bp  sides left out of correct_flank_bp and their raw bp
  correct_fraction        correct_flank_bp / raw bp of the sides that have a correct value

The summary has one row per strategy: sums over samples (medians for n50 and peak_gb),
and wall/cpu ratios against --reference (sum ratio, and min-max of the per-sample ratios).
Reads only; light enough to run without a batch job.
"""

import argparse
import csv
import json
import statistics
from collections import defaultdict
from pathlib import Path


def n50(lengths: list[int]) -> int:
    total, run = sum(lengths), 0
    for x in sorted(lengths, reverse=True):
        run += x
        if 2 * run >= total:
            return x
    return 0


def fasta_lengths(path: Path) -> list[int]:
    out: list[int] = []
    with path.open() as f:
        for line in f:
            if line.startswith(">"):
                out.append(0)
            elif out:
                out[-1] += len(line.strip())
    return out


def peak_gb(run: Path) -> float | str:
    t = run / "time.txt"
    if not t.is_file():
        return ""
    rss = next((int(x.split()[-1]) for x in t.read_text().splitlines() if "Maximum resident" in x), None)
    return round(rss / 1e6, 2) if rss else ""


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--paired", type=Path, required=True, help="folder with paired_primary.tsv")
    p.add_argument("--correct", type=Path, required=True, help="folder with correct_flanks.tsv, validation.tsv")
    p.add_argument("--runs-root", type=Path, required=True, help="runs/cami (holds BENCHMARK/STRATEGY/SAMPLE)")
    p.add_argument("--reference", default="A-scaffold-sasm-k25")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if a.out.exists():
        raise SystemExit(f"{a.out} exists; refusing to overwrite")

    validation = read_tsv(a.correct / "validation.tsv")
    if bad := [v for v in validation if v["check"] != "ok"]:
        raise SystemExit(f"correct-flank validation not ok: {bad}")
    primary = defaultdict(list)
    for r in read_tsv(a.paired / "paired_primary.tsv"):
        primary[r["sample"], r["strategy"]].append(r)
    correct = defaultdict(list)
    for r in read_tsv(a.correct / "correct_flanks.tsv"):
        correct[r["sample"], r["strategy"]].append(r)

    rows = []
    for v in sorted(validation, key=lambda v: (v["strategy"], int(v["sample"].split("_")[1]))):
        s, k = v["sample"], (v["sample"], v["strategy"])
        run = a.runs_root / v["benchmark"] / v["strategy"] / s
        m = json.loads((run / f"{s}.run_manifest.json").read_text())
        res = m["resources"]
        lengths = fasta_lengths(run / f"{s}.fasta")
        if len(primary[k]) != len(correct[k]) or {r["match_id"] for r in primary[k]} != {r["match_id"] for r in correct[k]}:
            raise SystemExit(f"paired_primary and correct_flanks rows differ for {k}")
        raw = sum(int(r["upstream_bp"]) + int(r["downstream_bp"]) for r in primary[k])
        good = scored_raw = amb = amb_bp = 0
        for r in correct[k]:
            for side in ("upstream", "downstream"):
                if r[f"{side}_correct_bp"] == "":
                    amb += 1
                    amb_bp += int(r[f"{side}_bp"])
                else:
                    good += int(r[f"{side}_correct_bp"])
                    scored_raw += int(r[f"{side}_bp"])
        rows.append(
            {
                "sample": s,
                "strategy": v["strategy"],
                "benchmark": v["benchmark"],
                "node": m["host"]["hostname"],
                "cpu_model": m["host"]["cpu_model"],
                "threads": m["host"]["cpus_available"],
                "commit": m["source"]["commit"][:7],
                "started_utc": m["sessions"][0]["started_utc"][:19],
                "sessions": len(m["sessions"]),
                "rounds": m["rounds"],
                "wall_h": round(res["wall_seconds"] / 3600, 3),
                "cpu_h": round((res["cpu_seconds_self"] + res["cpu_seconds_children"]) / 3600, 3),
                "cpu_self_h": round(res["cpu_seconds_self"] / 3600, 3),
                "cpu_tools_h": round(res["cpu_seconds_children"] / 3600, 3),
                "peak_gb": peak_gb(run),
                "contigs": len(lengths),
                "output_bp": sum(lengths),
                "n50": n50(lengths),
                "primary_args": len(primary[k]),
                "raw_flank_bp": raw,
                "correct_flank_bp": good,
                "ambiguous_sides": amb,
                "ambiguous_side_bp": amb_bp,
                "correct_fraction": round(good / scored_raw, 4) if scored_raw else "",
            }
        )

    by = defaultdict(dict)
    for r in rows:
        by[r["strategy"]][r["sample"]] = r
    ref = by[a.reference]
    summary = []
    for st, d in by.items():
        if set(d) != set(ref):
            raise SystemExit(f"{st} has samples {sorted(d)}, reference has {sorted(ref)}")
        tot = {c: sum(r[c] for r in d.values()) for c in ("wall_h", "cpu_h", "contigs", "output_bp", "primary_args", "raw_flank_bp", "correct_flank_bp")}
        row = {"strategy": st, "samples": len(d)}
        for c in ("wall_h", "cpu_h"):
            row[f"{c}_total"] = round(tot[c], 2)
            row[f"{c}_vs_ref"] = round(tot[c] / sum(r[c] for r in ref.values()), 3)
            ratios = [d[s][c] / ref[s][c] for s in d]
            row[f"{c}_vs_ref_min"], row[f"{c}_vs_ref_max"] = round(min(ratios), 3), round(max(ratios), 3)
        row["peak_gb_median"] = round(statistics.median(r["peak_gb"] for r in d.values()), 2)
        row["peak_gb_max"] = max(r["peak_gb"] for r in d.values())
        row["n50_median"] = statistics.median(r["n50"] for r in d.values())
        for c in ("contigs", "output_bp", "primary_args", "raw_flank_bp", "correct_flank_bp"):
            row[f"{c}_total"] = tot[c]
        row["correct_flank_vs_ref"] = round(tot["correct_flank_bp"] / sum(r["correct_flank_bp"] for r in ref.values()), 3)
        row["correct_fraction"] = round(
            tot["correct_flank_bp"] / (tot["raw_flank_bp"] - sum(r["ambiguous_side_bp"] for r in d.values())), 4
        )
        row["correct_flank_bp_per_cpu_h"] = round(tot["correct_flank_bp"] / tot["cpu_h"])
        row["commits"] = ",".join(sorted({r["commit"] for r in d.values()}))
        row["nodes"] = ",".join(sorted({r["node"] for r in d.values()}))
        summary.append(row)

    a.out.mkdir(parents=True)
    write_tsv(a.out / "runtime_flanks.tsv", rows)
    write_tsv(a.out / "runtime_flanks_summary.tsv", summary)
    print(f"{len(rows)} rows, {len(summary)} strategies -> {a.out}")


if __name__ == "__main__":
    main()
