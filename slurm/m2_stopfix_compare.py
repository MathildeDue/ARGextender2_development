"""Compare stopping-corrected runs with the historical vendored-script runs, iteration by iteration.

Pairs every expected run of a corrected job (slurm/m2_stopfix.sbatch: 3 arms x
F2-F5) with the historical pilot run on the same scenario, KMA version and
database, compares their instrumented snapshots (argextender.legacy.compare)
and applies the acceptance rule (`stopfix_verdict`), plus a manifest check: the
run must identify the corrected comparator and the expected KMA version. A
missing, failed or incomplete corrected run is a failure, never a result.
Writes comparison.tsv and exits 1 if any pair fails.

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

# corrected arm -> (historical job option, historical control directory, expected KMA version)
PAIRS = {
    "s1_stopfix_kma1.4.9_whole_db": ("c1_job", "c1_whole_db", "1.4.9"),
    "s2_stopfix_kma1.4.9_seed_only": ("c1_job", "c2_seed_only", "1.4.9"),
    "s5_stopfix_kma1.6.18_whole_db": ("c5_job", "c5_kma_1.6.18", "1.6.18"),
}
SCENARIOS = ("F2_is_flanked_plasmid", "F3_two_contexts", "F4_near_identical_alleles", "F5_ambiguous_overlapping_hits")
COMPARATOR = "human_microbiome_stopfix"
COLUMNS = [
    "scenario",
    "corrected_arm",
    "historical",
    "historical_state",
    "historical_snapshots",
    "historical_reported_iterations",
    "historical_first_no_improvement",
    "corrected_completed",
    "corrected_script",
    "corrected_kma",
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


def pair_row(historical: Path, corrected: Path, kma: str) -> dict[str, Any]:
    hm, cm = manifest(historical), manifest(corrected)
    hist_completed = hm is not None and hm.get("exit_code") == 0
    outputs = (cm or {}).get("outputs", {})
    corr_completed = cm is not None and cm.get("exit_code") == 0 and all(v is not None for v in outputs.values())
    script = (cm or {}).get("script", {})
    corr_kma = (cm or {}).get("tools", {}).get("kma", {}).get("version")
    stall = first_no_improvement(complete_readcounts(historical))
    c = compare_runs(historical, corrected)
    ok, verdict = stopfix_verdict(
        c,
        hist_completed,
        hm.get("legacy_reported_iterations") if hm else None,
        stall,
        corr_completed,
        cm.get("legacy_reported_iterations") if cm else None,
    )
    identified = script.get("name") == COMPARATOR and "comparator" in str(script.get("role")) and corr_kma == kma
    if cm is not None and not identified:
        found = f"{script.get('name')}, KMA {corr_kma}"
        ok, verdict = False, f"manifest does not identify {COMPARATOR} with KMA {kma} (found {found})"
    resources = (cm or {}).get("resources", {})
    return {
        "historical_state": "completed" if hist_completed else "no final outputs (timed out)",
        "historical_snapshots": c.snapshots_a,
        "historical_reported_iterations": hm.get("legacy_reported_iterations") if hm else None,
        "historical_first_no_improvement": stall,
        "corrected_completed": corr_completed,
        "corrected_script": script.get("name"),
        "corrected_kma": corr_kma,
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


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--runs", type=Path, required=True, help="runs/m2")
    parser.add_argument("--corrected-job", required=True)
    parser.add_argument("--c1-job", required=True, help="pilot job with c1_whole_db and c2_seed_only (KMA 1.4.9)")
    parser.add_argument("--c5-job", required=True, help="pilot job with c5_kma_1.6.18")
    parser.add_argument("--arms", nargs="+", default=sorted(PAIRS), choices=sorted(PAIRS), help="arms expected")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    rows = []
    # Every expected (arm, scenario) is checked, so a task that failed before creating its run directory
    # counts as a failure instead of silently disappearing from the comparison.
    for arm in args.arms:
        job_option, control, kma = PAIRS[arm]
        for scenario in SCENARIOS:
            corrected = args.runs / args.corrected_job / arm / scenario / scenario
            historical = args.runs / getattr(args, job_option) / control / scenario / scenario
            key = {"scenario": scenario, "corrected_arm": arm, "historical": f"{getattr(args, job_option)}/{control}"}
            if not Path(f"{corrected}.legacy_work").is_dir():
                row = {**dict.fromkeys(COLUMNS), **key, "corrected_completed": False, "pass": False}
                row["verdict"] = "corrected run missing (the task did not start its run)"
            else:
                row = {**key, **pair_row(historical, corrected, kma)}
            rows.append(row)
            print(f"{'PASS' if row['pass'] else 'FAIL'} {arm}/{scenario}: {row['verdict']}")
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "comparison.tsv").open("w") as handle:
        handle.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            handle.write("\t".join("" if row[k] is None else str(row[k]) for k in COLUMNS) + "\n")
    failed = sum(not r["pass"] for r in rows)
    print(f"{len(rows)} pairs expected, {failed} failed; {args.out / 'comparison.tsv'}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
