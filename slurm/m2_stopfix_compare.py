"""Compare stopping-corrected runs with the historical vendored-script runs, iteration by iteration.

Pairs every run of a corrected job (slurm/m2_stopfix.sbatch) with the
historical pilot run on the same scenario, KMA version and database, compares
their instrumented snapshots (argextender.legacy.compare) and applies the
acceptance rule (`stopfix_verdict`). Writes comparison.tsv and exits 1 if any
pair fails.

Usage:
  python m2_stopfix_compare.py --runs runs/m2 --corrected-job J --c1-job 179902 --c5-job 179903 --out DIR
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

from argextender.eval.legacy_score import first_no_improvement
from argextender.legacy.compare import compare_runs, snapshot_dirs, stopfix_verdict
from argextender.legacy.trace import parse_trace

# corrected arm -> (historical job option, historical control directory)
PAIRS = {
    "s1_stopfix_kma1.4.9_whole_db": ("c1_job", "c1_whole_db"),
    "s2_stopfix_kma1.4.9_seed_only": ("c1_job", "c2_seed_only"),
    "s5_stopfix_kma1.6.18_whole_db": ("c5_job", "c5_kma_1.6.18"),
}
COLUMNS = [
    "scenario",
    "corrected_arm",
    "historical",
    "historical_state",
    "historical_snapshots",
    "historical_reported_iterations",
    "historical_first_no_improvement",
    "corrected_completed",
    "corrected_snapshots",
    "corrected_reported_iterations",
    "identical_prefix",
    "first_difference",
    "corrected_is_prefix_of_historical",
    "final_outputs_identical",
    "corrected_wall_seconds",
    "corrected_peak_rss_kb",
    "pass",
    "verdict",
]


def manifest(prefix: Path) -> dict[str, Any] | None:
    path = Path(f"{prefix}.run_manifest.json")
    return json.loads(path.read_text()) if path.is_file() else None


def complete_readcounts(prefix: Path) -> list[int]:
    """Summed readCountAln per complete snapshot (a killed job's unfinished last iteration is dropped)."""
    iters = Path(f"{prefix}.legacy_work") / "out.iters"
    rows = parse_trace(iters)
    snaps = snapshot_dirs(iters)
    if snaps and not (snaps[-1] / "select.tmp.target.index.fasta").is_file():
        rows = rows[:-1]
    return [r.readcount_aln for r in rows]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--runs", type=Path, required=True, help="runs/m2")
    parser.add_argument("--corrected-job", required=True)
    parser.add_argument("--c1-job", required=True, help="pilot job with c1_whole_db and c2_seed_only (KMA 1.4.9)")
    parser.add_argument("--c5-job", required=True, help="pilot job with c5_kma_1.6.18")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    rows = []
    for work in sorted((args.runs / args.corrected_job).glob("*/*/*.legacy_work")):
        scenario, arm = work.parent.name, work.parent.parent.name
        if arm not in PAIRS:
            continue
        job_option, control = PAIRS[arm]
        corrected = work.parent / scenario
        historical = args.runs / getattr(args, job_option) / control / scenario / scenario
        hm, cm = manifest(historical), manifest(corrected)
        hist_completed = hm is not None and hm.get("exit_code") == 0
        corr_completed = cm is not None and cm.get("exit_code") == 0
        counts = complete_readcounts(historical)
        stall = first_no_improvement(counts)
        c = compare_runs(historical, corrected)
        ok, verdict = stopfix_verdict(
            c,
            hist_completed,
            hm.get("legacy_reported_iterations") if hm else None,
            stall,
            corr_completed,
            cm.get("legacy_reported_iterations") if cm else None,
        )
        resources = (cm or {}).get("resources", {})
        rows.append(
            {
                "scenario": scenario,
                "corrected_arm": arm,
                "historical": f"{getattr(args, job_option)}/{control}",
                "historical_state": "completed" if hist_completed else "no final outputs (timed out)",
                "historical_snapshots": c.snapshots_a,
                "historical_reported_iterations": hm.get("legacy_reported_iterations") if hm else None,
                "historical_first_no_improvement": stall,
                "corrected_completed": corr_completed,
                "corrected_snapshots": c.snapshots_b,
                "corrected_reported_iterations": cm.get("legacy_reported_iterations") if cm else None,
                "identical_prefix": c.identical_prefix,
                "first_difference": c.first_difference,
                "corrected_is_prefix_of_historical": c.b_is_prefix_of_a,
                "final_outputs_identical": c.final_outputs_identical,
                "corrected_wall_seconds": resources.get("wall_seconds"),
                "corrected_peak_rss_kb": resources.get("peak_rss_kb"),
                "pass": ok,
                "verdict": verdict,
            }
        )
        print(f"{'PASS' if ok else 'FAIL'} {arm}/{scenario}: {verdict}")
    if not rows:
        sys.exit("no corrected runs found")
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "comparison.tsv").open("w") as handle:
        handle.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            handle.write("\t".join("" if row[k] is None else str(row[k]) for k in COLUMNS) + "\n")
    failed = sum(not r["pass"] for r in rows)
    print(f"{len(rows)} pairs, {failed} failed; {args.out / 'comparison.tsv'}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
