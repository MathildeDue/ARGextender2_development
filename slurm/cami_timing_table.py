#!/usr/bin/env python3
"""Final table of the controlled runtime benchmark (slurm/cami_timing_submit.sh, 2026-11-18).

Inputs: runs/cami/<BENCH>/rep<N>/<strategy>/<sample>/ (manifest, time.txt, SAMPLE.fasta), plan.tsv,
rep<N>/node_load/<strategy>_<sample>.tsv, and the earlier runtime/flank table (cami_runtime_table.py),
whose flank and N50 columns are joined in. That is valid only because every timing run's assembly
has exactly the same contig sequences as the run the flanks were measured on; the script checks this
(sorted sequences, headers and order ignored) and stops otherwise.

Outputs in --out:
  runs.tsv        one row per run: wall_min, cpu_min (argextender + child tools), peak_gb,
                  other_jobs_min (minutes in which other users' jobs shared the node; 30 s samples)
  per_sample.tsv  one row per sample x strategy: mean over replicates, replicate CV, ratio to
                  --reference on the same node, flank and N50 columns
  summary.tsv     one row per strategy: totals over the 8 samples (replicate means), sum ratio and
                  median/min/max per-sample ratio to --reference, median replicate CV, peak memory,
                  N50 median, flank totals, correct flank bp per CPU hour
Reads only; light enough to run without a batch job.
"""

import argparse
import csv
import json
import statistics as st
from collections import defaultdict
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sequences(path: Path) -> list[str]:
    out: list[str] = []
    cur: list[str] = []
    with path.open() as f:
        for line in f:
            if line.startswith(">"):
                if cur:
                    out.append("".join(cur))
                cur = []
            else:
                cur.append(line.strip())
    if cur:
        out.append("".join(cur))
    return sorted(out)


def cv(xs: list[float]) -> float | str:
    return round(st.stdev(xs) / st.mean(xs), 4) if len(xs) > 1 else ""


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bench", type=Path, required=True, help="runs/cami/<BENCH>")
    p.add_argument("--flanks", type=Path, required=True, help="runtime_flanks.tsv of cami_runtime_table.py")
    p.add_argument("--runs-root", type=Path, required=True, help="runs/cami (holds the flank table's runs)")
    p.add_argument("--reference", default="A-scaffold-sasm-k25")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if a.out.exists():
        raise SystemExit(f"{a.out} exists; refusing to overwrite")

    flank = {(r["sample"], r["strategy"]): r for r in read_tsv(a.flanks)}
    plan = read_tsv(a.bench / "plan.tsv")
    if len(plan) != len({(r["replicate"], r["strategy"], r["sample"]) for r in plan}):
        raise SystemExit("plan.tsv has duplicate runs")

    runs = []
    for r in sorted(plan, key=lambda r: (r["strategy"], int(r["sample"].split("_")[1]), int(r["replicate"]))):
        rep, strat, s = r["replicate"], r["strategy"], r["sample"]
        d = a.bench / f"rep{rep}" / strat / s
        m = json.loads((d / f"{s}.run_manifest.json").read_text())
        res = m["resources"]
        rss = next(int(x.split()[-1]) for x in (d / "time.txt").read_text().splitlines() if "Maximum resident" in x)
        if m["host"]["hostname"] != r["node"]:
            raise SystemExit(f"{d}: ran on {m['host']['hostname']}, plan says {r['node']}")
        old = flank[s, strat]
        if sequences(d / f"{s}.fasta") != sequences(a.runs_root / old["benchmark"] / strat / s / f"{s}.fasta"):
            raise SystemExit(f"{d}: assembly differs from {old['benchmark']}; flank columns would not apply")
        load = read_tsv(a.bench / f"rep{rep}" / "node_load" / f"{strat}_{s}.tsv")
        runs.append(
            {
                "replicate": int(rep),
                "strategy": strat,
                "sample": s,
                "node": r["node"],
                "order_on_node": int(r["order"]),
                "commit": m["source"]["commit"][:7],
                "rounds": m["rounds"],
                "wall_min": round(res["wall_seconds"] / 60, 2),
                "cpu_min": round((res["cpu_seconds_self"] + res["cpu_seconds_children"]) / 60, 2),
                "cpu_self_min": round(res["cpu_seconds_self"] / 60, 2),
                "cpu_tools_min": round(res["cpu_seconds_children"] / 60, 2),
                "peak_gb": round(rss / 1e6, 2),
                "other_jobs_min": sum(1 for x in load if x["other_jobs"]) / 2,
                "assembly_same_as_flank_run": "yes",
            }
        )

    groups = defaultdict(list)
    for r in runs:
        groups[r["sample"], r["strategy"]].append(r)
    mean = {k: {c: st.mean(r[c] for r in v) for c in ("wall_min", "cpu_min", "peak_gb")} for k, v in groups.items()}
    per_sample = []
    for (s, strat), v in sorted(groups.items(), key=lambda kv: (kv[0][1], int(kv[0][0].split("_")[1]))):
        ref, f = mean[s, a.reference], flank[s, strat]
        per_sample.append(
            {
                "sample": s,
                "strategy": strat,
                "node": v[0]["node"],
                "replicates": len(v),
                "wall_min": round(mean[s, strat]["wall_min"], 2),
                "cpu_min": round(mean[s, strat]["cpu_min"], 2),
                "peak_gb": round(mean[s, strat]["peak_gb"], 2),
                "wall_cv": cv([r["wall_min"] for r in v]),
                "cpu_cv": cv([r["cpu_min"] for r in v]),
                "wall_vs_ref": round(mean[s, strat]["wall_min"] / ref["wall_min"], 3),
                "cpu_vs_ref": round(mean[s, strat]["cpu_min"] / ref["cpu_min"], 3),
                "other_jobs_min": sum(r["other_jobs_min"] for r in v),
                **{c: int(f[c]) for c in ("contigs", "output_bp", "n50", "primary_args", "raw_flank_bp", "correct_flank_bp")},
            }
        )

    summary = []
    ref_rows = {r["sample"]: r for r in per_sample if r["strategy"] == a.reference}
    for strat in dict.fromkeys(r["strategy"] for r in per_sample):
        d = [r for r in per_sample if r["strategy"] == strat]
        if {r["sample"] for r in d} != set(ref_rows):
            raise SystemExit(f"{strat}: samples differ from {a.reference}")
        row = {"strategy": strat, "samples": len(d), "runs": sum(r["replicates"] for r in d)}
        for c in ("wall", "cpu"):
            tot = sum(r[f"{c}_min"] for r in d)
            ratios = [r[f"{c}_vs_ref"] for r in d]
            row[f"{c}_h_total"] = round(tot / 60, 2)
            row[f"{c}_vs_ref"] = round(tot / sum(r[f"{c}_min"] for r in ref_rows.values()), 3)
            row[f"{c}_vs_ref_median"] = round(st.median(ratios), 3)
            row[f"{c}_vs_ref_min"], row[f"{c}_vs_ref_max"] = min(ratios), max(ratios)
            row[f"{c}_replicate_cv_median"] = round(st.median(r[f"{c}_cv"] for r in d if r[f"{c}_cv"] != ""), 4)
        row["cpu_per_wall"] = round(row["cpu_h_total"] / row["wall_h_total"], 2)
        row["peak_gb_median"] = round(st.median(r["peak_gb"] for r in d), 2)
        row["peak_gb_max"] = max(r["peak_gb"] for r in d)
        row["n50_median"] = st.median(r["n50"] for r in d)
        for c in ("raw_flank_bp", "correct_flank_bp"):
            row[f"{c}_total"] = sum(r[c] for r in d)
        row["correct_flank_vs_ref"] = round(
            row["correct_flank_bp_total"] / sum(r["correct_flank_bp"] for r in ref_rows.values()), 3
        )
        row["correct_flank_bp_per_cpu_h"] = round(row["correct_flank_bp_total"] / row["cpu_h_total"])
        row["runs_with_other_jobs"] = sum(1 for r in runs if r["strategy"] == strat and r["other_jobs_min"] > 0)
        summary.append(row)

    a.out.mkdir(parents=True)
    write_tsv(a.out / "runs.tsv", runs)
    write_tsv(a.out / "per_sample.tsv", per_sample)
    write_tsv(a.out / "summary.tsv", summary)
    print(f"{len(runs)} runs, {len(per_sample)} sample x strategy rows, {len(summary)} strategies -> {a.out}")


if __name__ == "__main__":
    main()
