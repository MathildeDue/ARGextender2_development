"""Did rounds beyond 15 help? Analysis of existing 26-round schedule-A runs (no new runs; plan 08 §5 step 7).

Every round of these runs kept its assembly and its legacy scaffold selection, so the selection after
recruitment round k is exactly what a run stopped at round k would have output. The historical runs
used the legacy-corrected stop rule but reached the round limit, and the stop rule never changes a
round's targets, so their first 15 rounds equal a 15-round `fixed-rounds` run.

Runs (F1-F6; synthetic fixtures):
  A-scaffold  M3 controls: F1 180826; F3, F4, F5 180829; F6 180838
              (F2 180829 stopped after 4 rounds by legacy-corrected; listed, not informative beyond 15)
  A-graph     whole-component strain-graph targets: F2, F3, F4, F6 job 181041 (D49 anchors);
              F1, F5 job 181007 (before the anchor fix)

Scoring is `abc_compare.analyse_run` (the A/B/C definitions and truth). Writes rounds.tsv,
assemblies.tsv and frontier.tsv for all 26 rounds, and beyond_15.tsv: per run the round-15 values
against rounds 16-26 (correct flank, context recall, incorrect joins, frontier, pool precision and
off-target reads, and the wall time the extra rounds cost).

Usage: python abc_history.py --runs runs --fixtures runs/m2/fixtures --clusters TSV --out DIR [--at 15]
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
from abc_compare import analyse_run, write_tables  # noqa: E402

from argextender.eval.legacy_score import read_clusters  # noqa: E402

HISTORICAL = (
    ("A-scaffold", "F1_single_context", "m3/180826/F1_single_context/python/F1_single_context"),
    ("A-scaffold", "F2_is_flanked_plasmid", "m3/180829/F2_is_flanked_plasmid/python/F2_is_flanked_plasmid"),
    ("A-scaffold", "F3_two_contexts", "m3/180829/F3_two_contexts/python/F3_two_contexts"),
    ("A-scaffold", "F4_near_identical_alleles", "m3/180829/F4_near_identical_alleles/python/F4_near_identical_alleles"),
    (
        "A-scaffold",
        "F5_ambiguous_overlapping_hits",
        "m3/180829/F5_ambiguous_overlapping_hits/python/F5_ambiguous_overlapping_hits",
    ),
    ("A-scaffold", "F6_homologs_and_paralogs", "m3/180838/F6_homologs_and_paralogs/python/F6_homologs_and_paralogs"),
    ("A-graph (181007)", "F1_single_context", "msg/181007/strain-graph-component/F1_single_context/F1_single_context"),
    (
        "A-graph",
        "F2_is_flanked_plasmid",
        "msg/181041/strain-graph-component/F2_is_flanked_plasmid/F2_is_flanked_plasmid",
    ),
    ("A-graph", "F3_two_contexts", "msg/181041/strain-graph-component/F3_two_contexts/F3_two_contexts"),
    (
        "A-graph",
        "F4_near_identical_alleles",
        "msg/181041/strain-graph-component/F4_near_identical_alleles/F4_near_identical_alleles",
    ),
    (
        "A-graph (181007)",
        "F5_ambiguous_overlapping_hits",
        "msg/181007/strain-graph-component/F5_ambiguous_overlapping_hits/F5_ambiguous_overlapping_hits",
    ),
    (
        "A-graph",
        "F6_homologs_and_paralogs",
        "msg/181041/strain-graph-component/F6_homologs_and_paralogs/F6_homologs_and_paralogs",
    ),
)


def beyond(res: dict[str, Any], prefix: Path, at: int) -> dict[str, Any]:
    """Round-`at` values against the rounds after it (recruitment rounds, 1-based)."""
    rounds = {r["recruitment_round"]: r for r in res["rounds"]}
    asm = {a["recruitment_round"]: a for a in res["assemblies"]}
    n = max(rounds)
    out: dict[str, Any] = {"rounds": n, "stopped_by": res["manifest"]["stopped_by"]}
    if n <= at:
        return {**out, "verdict": f"not informative: the run has {n} rounds (<= {at})"}
    later = [k for k in sorted(asm) if k > at]
    base = asm.get(at, {})
    best_k = max(later, key=lambda k: (asm[k]["correct_flank_bp"], -k))
    seconds = {
        int(r["round"]) + 1: float(r["seconds"]) for r in csv.DictReader(open(f"{prefix}.rounds.tsv"), delimiter="\t")
    }
    out.update(
        {
            f"correct_flank_bp_at_{at}": base.get("correct_flank_bp", ""),
            f"correct_flank_bp_at_{n}": asm[n]["correct_flank_bp"] if n in asm else "",
            f"best_correct_flank_bp_after_{at}": asm[best_k]["correct_flank_bp"],
            "best_round_after": best_k,
            f"context_recall_at_{at}": base.get("context_recall", ""),
            f"context_recall_at_{n}": asm[n]["context_recall"] if n in asm else "",
            f"incorrect_joins_max_after_{at}": max(asm[k]["incorrect_joins"] for k in later),
            f"frontier_mean_bp_at_{at}": rounds[at]["frontier_mean_bp"],
            f"frontier_mean_bp_at_{n}": rounds[n]["frontier_mean_bp"],
            f"pool_precision_5kb_at_{at}": rounds[at]["pool_precision_5kb"],
            f"pool_precision_5kb_at_{n}": rounds[n]["pool_precision_5kb"],
            f"pool_off_target_20kb_at_{at}": rounds[at]["pool_off_target_20kb"],
            f"pool_off_target_20kb_at_{n}": rounds[n]["pool_off_target_20kb"],
            "round_of_last_flank_gain": res["summary"]["round_of_last_flank_gain"],
            "round_of_last_frontier_gain": res["summary"]["round_of_last_frontier_gain"],
            f"wall_seconds_rounds_{at + 1}_{n}": round(sum(v for k, v in seconds.items() if k > at), 1),
            f"wall_seconds_rounds_1_{at}": round(sum(v for k, v in seconds.items() if k <= at), 1),
        }
    )
    gain = asm[best_k]["correct_flank_bp"] - base.get("correct_flank_bp", 0)
    out["verdict"] = (
        f"correct flank +{gain} bp after round {at} (best at round {best_k})"
        if gain > 0
        else (f"no correct-flank gain after round {at}")
    )
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--runs", type=Path, required=True, help="the runs/ directory")
    parser.add_argument("--fixtures", type=Path, required=True)
    parser.add_argument("--clusters", type=Path, required=True)
    parser.add_argument("--seed", default="pan_27")
    parser.add_argument("--at", type=int, default=15)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    clusters = read_clusters(args.clusters)
    tables: dict[str, list[dict[str, Any]]] = {"beyond_15": [], "rounds": [], "assemblies": [], "frontier": []}
    problems = []
    for arm, sc, rel in HISTORICAL:
        prefix = args.runs / rel
        key = {"scenario": sc, "arm": arm, "run": rel.rsplit("/", 1)[0]}
        if not Path(f"{prefix}.run_manifest.json").is_file():
            problems.append(f"{sc}/{arm}: no run manifest at {prefix}")
            tables["beyond_15"].append({**key, "verdict": "MISSING"})
            continue
        res = analyse_run(prefix, args.fixtures / sc, clusters, args.seed)
        tables["beyond_15"].append({**key, **beyond(res, prefix, args.at)})
        for name in ("rounds", "assemblies", "frontier"):
            tables[name] += [{**key, **x} for x in res[name]]
    write_tables(tables, args.out)
    for p in problems:
        print("PROBLEM:", p)
    print(f"{len(tables['beyond_15'])} historical runs; {len(problems)} problem(s); tables in {args.out}")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
