"""Score M2 legacy baseline runs against the fixtures' ground truth (evaluation spec v3).

Finds every run under the given job directories
(`<job dir>/<control>/<scenario>/<scenario>.run_manifest.json`), scores its
final selected scaffolds with `argextender.eval.legacy_score`, and writes:

  runs.tsv          one row per run: status, resources, rounds, spec metrics, B13 verdict
  instances.tsv     per target ARG occurrence: correct upstream/downstream flank, recovered
  contigs.tsv       per (contig, gene family): assigned occurrence, flanks, ties, legacy annotation
  non_targets.tsv   other PanRes ARGs (e.g. F5 pan_2): not assembled vs assembled but not annotated
  annotation.tsv    independent annotation of the final contigs against one database for all controls
  iterations.tsv    per instrumented iteration: metrics of the selected scaffolds (B4 trajectory)
  b13.tsv           which iteration snapshot each final output file is identical to
  scores.json       everything above, per run

Usage:
  python m2_score.py --fixtures runs/m2/fixtures --annotation-db DB --clusters TSV --seed pan_27 \
      --out runs/m2/scores/<label> runs/m2/<job id> [runs/m2/<job id> ...]
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path
from typing import Any

from argextender.eval.legacy_score import read_clusters, score_run

RUN_COLUMNS = [
    "control",
    "scenario",
    "job",
    "task",
    "script",
    "run_class",
    "slurm_state",
    "slurm_elapsed",
    "final_outputs",
    "exit_code",
    "kma_version",
    "run_database",
    "legacy_reported_iterations",
    "iterations_run",
    "snapshots",
    "first_no_improvement_iteration",
    "max_readcount_aln",
    "wall_seconds",
    "cpu_seconds",
    "peak_rss_kb",
    "final_contigs",
    "final_bp",
    "primary_metric_bp",
    "flank_precision",
    "correct_flank_bp",
    "incorrect_flank_bp",
    "incorrect_joins",
    "unscored_bp",
    "instance_recall",
    "candidate_rate",
    "context_recall",
    "contexts_total",
    "ambiguous_assignments",
    "recoverable_targets",
    "b13_verdict",
]


def fmt(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.4f}".rstrip("0").rstrip(".") if value != int(value) else str(int(value))
    return str(value)


def write_tsv(path: Path, rows: list[dict[str, Any]], columns: list[str] | None = None) -> None:
    columns = columns or (list(rows[0]) if rows else [])
    with path.open("w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(fmt(row.get(c)) for c in columns) + "\n")


def read_slurm_states(path: Path | None) -> dict[str, tuple[str, str]]:
    """`sacct -X -n -P -o JobID,State,Elapsed` output -> {job id or array_task: (state, elapsed)}."""
    out: dict[str, tuple[str, str]] = {}
    if path is None:
        return out
    for line in path.read_text().splitlines():
        fields = line.split("|")
        if len(fields) >= 3:
            out[fields[0]] = (fields[1], fields[2])
    return out


def slurm_task(run_dir: Path) -> str | None:
    """`<array job>_<task>` (or the job ID) from the job_header.txt the M2 jobs write into each run directory."""
    header = run_dir / "job_header.txt"
    if not header.is_file():
        return None
    text = header.read_text()
    if m := re.search(r"array (\d+)_(\d+)", text):
        return f"{m.group(1)}_{m.group(2)}"
    if m := re.search(r"^job:\s+\S+ (\d+)", text, re.M):
        return m.group(1)
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("job_dirs", type=Path, nargs="+")
    parser.add_argument("--fixtures", type=Path, required=True)
    parser.add_argument("--annotation-db", type=Path, required=True, help="one complete database for all controls")
    parser.add_argument("--clusters", type=Path, required=True)
    parser.add_argument("--seed", action="append", required=True, help="seed gene ID(s) of the runs")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--finished-only",
        action="store_true",
        help="score only runs that wrote a run manifest (skip running or killed runs)",
    )
    parser.add_argument("--slurm-states", type=Path, help="sacct -X -n -P -o JobID,State,Elapsed output")
    args = parser.parse_args()

    clusters = read_clusters(args.clusters)
    states = read_slurm_states(args.slurm_states)
    args.out.mkdir(parents=True, exist_ok=True)
    tables: dict[str, list[dict[str, Any]]] = {
        k: [] for k in ("runs", "instances", "contigs", "non_targets", "annotation", "iterations", "b13")
    }
    scores = []
    for job_dir in args.job_dirs:
        # every run directory with a harness work directory, finished (manifest) or killed (snapshots only)
        for work in sorted(job_dir.glob("*/*/*.legacy_work")):
            scenario, control = work.parent.name, work.parent.parent.name
            prefix = work.parent / scenario
            if args.finished_only and not Path(f"{prefix}.run_manifest.json").is_file():
                print(f"{control}/{scenario}: skipped (no run manifest: still running or killed)")
                continue
            task = slurm_task(work.parent)
            state, elapsed = states.get(task or "", ("", ""))
            key = {"control": control, "scenario": scenario, "job": job_dir.name}
            s = score_run(prefix, args.fixtures / scenario, args.annotation_db, args.seed, clusters)
            status = s["run_class"] + (f" [Slurm {state}]" if state else "")
            tables["runs"].append(
                {
                    **key,
                    **s,
                    **s["summary"],
                    "task": task,
                    "slurm_state": state,
                    "slurm_elapsed": elapsed,
                    "b13_verdict": s["b13"]["verdict"],
                }
            )
            for name in ("instances", "contigs", "non_targets", "annotation", "iterations"):
                tables[name].extend({**key, **row} for row in s[name])
            for suffix, matches in s["b13"]["provenance"].items():
                tables["b13"].append({**key, "output": suffix, "identical_to": ";".join(matches) or "-"})
            scores.append({**key, **s})
            print(
                f"{control}/{scenario}: {status}, primary {fmt(s['summary']['primary_metric_bp'])} bp, "
                f"precision {fmt(s['summary']['flank_precision'])}, B13 {s['b13']['verdict']}"
            )
    if not scores:
        sys.exit("no runs found")
    write_tsv(args.out / "runs.tsv", tables["runs"], RUN_COLUMNS)
    for name in ("instances", "contigs", "non_targets", "annotation", "iterations", "b13"):
        write_tsv(args.out / f"{name}.tsv", tables[name])
    (args.out / "scores.json").write_text(json.dumps(scores, indent=2, default=str) + "\n")
    print(f"{len(scores)} runs scored; tables in {args.out}")


if __name__ == "__main__":
    main()
