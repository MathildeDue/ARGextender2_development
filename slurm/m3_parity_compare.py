"""Compare a Python `compat` run with an instrumented corrected-comparator run, round by round (M3, P7).

Usage: python m3_parity_compare.py --perl PERL_PREFIX --python PYTHON_PREFIX --report REPORT.json
Prints one line per round and exits 1 if the runs differ anywhere.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from argextender.legacy.parity import compare_parity


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--perl", type=Path, required=True)
    parser.add_argument("--python", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()

    perl_manifest = json.loads(Path(f"{args.perl}.run_manifest.json").read_text())
    py_manifest = json.loads(Path(f"{args.python}.run_manifest.json").read_text())
    problems = []
    if perl_manifest.get("script", {}).get("name") != "human_microbiome_stopfix":
        problems.append("the Perl run is not the stopping-corrected comparator")
    for tool in ("kma", "spades.py"):
        a, b = perl_manifest["tools"][tool]["sha256"], py_manifest["tools"][tool]["sha256"]
        if a != b:
            problems.append(f"{tool} executables differ between the runs")
    if perl_manifest.get("exit_code") != 0:
        problems.append("the Perl run did not complete")

    p = compare_parity(args.perl, args.python)
    for r in p.rounds:
        print(f"round {r.round:3d}: {'identical' if r.identical else 'DIFFERENT: ' + ', '.join(r.differences)}")
    differing = p.output_differences or "none"
    print(f"rounds: Perl {p.perl_rounds}, Python {p.python_rounds}; final outputs differing: {differing}")
    perl_loops, py_loops = perl_manifest.get("legacy_reported_iterations"), py_manifest.get("loop_rounds")
    if perl_loops != py_loops:
        problems.append(f"loop rounds: Perl {perl_loops}, Python {py_loops}")
    ok = p.identical and not problems
    report = {
        "identical": ok,
        "first_difference": p.first_difference(),
        "problems": problems,
        "perl_rounds": p.perl_rounds,
        "python_rounds": p.python_rounds,
        "python_stopped_by": py_manifest.get("stopped_by"),
        "rounds": [{"round": r.round, "differences": r.differences} for r in p.rounds],
        "final_output_differences": p.output_differences,
        "perl_wall_seconds": perl_manifest["resources"].get("wall_seconds"),
        "python_wall_seconds": py_manifest["resources"].get("wall_seconds"),
        "python_peak_rss_kb_children": py_manifest["resources"].get("peak_rss_kb_children"),
    }
    args.report.write_text(json.dumps(report, indent=2) + "\n")
    print("PARITY: identical" if ok else f"PARITY: DIFFERENT ({p.first_difference() or '; '.join(problems)})")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
