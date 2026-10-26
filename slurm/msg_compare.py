"""M-sg analysis: scaffold targets (M3 control) vs graph targets (strain-graph whole components, the D48 default;
strain-graph one-link; final-graph whole components), per scenario.

For every scenario and arm: a settings check against the control (everything
but the target source must be identical: reads, database, tool executables,
schedule, stop rule, max rounds, threads, KMA and SPAdes flags); per round,
recruited-read identities (overlap with the control), precision and recall of
direct and rescued reads within 1/5/10/20 kb of the true target ARG
occurrences, paralog and non-target-homolog reads, template size and the
target source used (with any fallback); for the final contigs, the
evaluation-spec metrics (correct ARG flank per side, flank precision,
incorrect joins, ARG instance and context recovery) and context present in
any scaffold of the last round; cost (wall time, KMA/SPAdes calls, rounds).
For the last round's assembly pool: reads by true replicon and the reads
farther than 20 kb from every target ARG instance (off-target).
Writes summary.tsv and rounds.tsv; exits 1 if a run is missing or a control
does not match.

--scenarios / --arms restrict the analysis (focused validations);
--previous-job J adds the same graph arms of an earlier msg_targets job as
arms named `<arm> (J)`, e.g. the runs before the anchor fix.

Usage: python msg_compare.py --runs runs --msg-job J --fixtures runs/m2/fixtures --clusters TSV --out DIR
       [--scenarios F2_is_flanked_plasmid,...] [--arms strain-graph-component,...] [--previous-job J0]
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any

from argextender.eval.legacy_score import context_coverage, read_clusters, summary_metrics
from argextender.eval.metrics import (
    RECRUITMENT_WINDOWS,
    evaluate_contigs,
    feature_recruitment,
    recruitment_scores,
    target_instances,
)
from argextender.eval.truth import load_read_origins, load_truth, read_fasta
from argextender.tools import sha256_file

SCENARIOS = (
    "F1_single_context",
    "F2_is_flanked_plasmid",
    "F3_two_contexts",
    "F4_near_identical_alleles",
    "F5_ambiguous_overlapping_hits",
    "F6_homologs_and_paralogs",
)
GRAPH_ARMS = ("strain-graph-component", "strain-graph-one-link", "final-graph-component")
OFF_TARGET_BP = 20_000
CONTROL_JOBS = {"F1_single_context": "180826", "F6_homologs_and_paralogs": "180838"}  # others: 180829
SAME_CONFIG = (
    "schedule",
    "targets",
    "reads_1",
    "reads_2",
    "singletons",
    "stop_rule",
    "max_loop_rounds",
    "threads",
    "expected_versions",
    "kma_index_flags",
    "kma_recruit_flags",
    "kma_select_flags",
    "spades_flags",
)


def fastq_names(path: Path) -> set[str]:
    if not path.is_file():
        return set()
    return {line[1:].split()[0] for i, line in enumerate(path.read_text().splitlines()) if i % 4 == 0 and line}


def input_checksums(m: dict[str, Any]) -> dict[str, str | None]:
    """SHA-256 of reads_1, reads_2, singletons and targets from any of the manifest layouts.

    Layouts: `inputs.files.<key>` (current); `inputs.<key>` records (M-sg runs of 2026-10-26, where the
    singletons record was overwritten by the singletons count); `inputs.reads` list + `inputs.targets` (M3).
    A checksum the manifest does not hold is computed from the file at the configured path.
    """
    inputs = m["inputs"]
    out: dict[str, str | None] = {}
    if isinstance(inputs.get("files"), dict):
        out = {k: v.get("sha256") for k, v in inputs["files"].items() if isinstance(v, dict)}
    elif isinstance(inputs.get("reads"), list):
        keys = ["reads_1", "reads_2", "singletons"][: len(inputs["reads"])]
        out = {k: r.get("sha256") for k, r in zip(keys, inputs["reads"], strict=False)}
        out["targets"] = inputs.get("targets", {}).get("sha256")
    else:
        out = {k: v.get("sha256") for k, v in inputs.items() if isinstance(v, dict)}
    for key in ("reads_1", "reads_2", "singletons", "targets"):
        path = m["config"].get(key)
        if out.get(key) is None and path and Path(path).is_file():
            out[key] = sha256_file(Path(path))
    return out


def pool_origins(pool: set[str], origins: dict[str, Any], targets: list[Any]) -> tuple[str, int]:
    """Pool reads per true replicon ("replicon:n;..."), and reads > 20 kb from every target ARG instance."""
    by_replicon: dict[str, int] = {}
    off = 0
    for name in pool:
        os_ = origins.get(name, [])
        for rep in {o.replicon for o in os_} or {"unknown"}:
            by_replicon[rep] = by_replicon.get(rep, 0) + 1
        near = any(
            o.replicon == t.replicon and o.start <= t.end + OFF_TARGET_BP and o.end >= t.start - OFF_TARGET_BP
            for o in os_
            for t in targets
        )
        off += not near
    return ";".join(f"{k}:{v}" for k, v in sorted(by_replicon.items(), key=lambda kv: -kv[1])), off


def settings_problems(control: dict[str, Any], arm: dict[str, Any]) -> list[str]:
    out = [k for k in SAME_CONFIG if control["config"].get(k) != arm["config"].get(k)]
    out += [
        f"{t} executable" for t in ("kma", "spades.py") if control["tools"][t]["sha256"] != arm["tools"][t]["sha256"]
    ]
    a, b = input_checksums(control), input_checksums(arm)
    for key in ("reads_1", "reads_2", "singletons", "targets"):
        if a.get(key) is None or a.get(key) != b.get(key):
            out.append(f"input {key}")
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--runs", type=Path, required=True)
    parser.add_argument("--msg-job", required=True)
    parser.add_argument("--fixtures", type=Path, required=True)
    parser.add_argument("--clusters", type=Path, required=True)
    parser.add_argument("--seed", default="pan_27")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--scenarios", default=",".join(SCENARIOS))
    parser.add_argument("--arms", default=",".join(GRAPH_ARMS))
    parser.add_argument("--previous-job", default=None)
    args = parser.parse_args()
    scenarios = [s for s in args.scenarios.split(",") if s]
    graph_arms = [a for a in args.arms.split(",") if a]
    unknown = sorted(set(scenarios) - set(SCENARIOS)) + sorted(set(graph_arms) - set(GRAPH_ARMS))
    if unknown:
        parser.error(f"unknown scenario or arm: {', '.join(unknown)}")
    clusters = read_clusters(args.clusters)
    summary, per_round, problems = [], [], []
    for sc in scenarios:
        truth = load_truth(args.fixtures / sc)
        origins = load_read_origins(args.fixtures / sc)
        targets = target_instances(truth, [args.seed], clusters)
        arms = {
            "scaffolds (M3 control)": args.runs / "m3" / CONTROL_JOBS.get(sc, "180829") / sc / "python" / sc,
            **{arm: args.runs / "msg" / args.msg_job / arm / sc / sc for arm in graph_arms},
            **{
                f"{arm} ({args.previous_job})": args.runs / "msg" / args.previous_job / arm / sc / sc
                for arm in (graph_arms if args.previous_job else [])
            },
        }
        manifests: dict[str, dict[str, Any]] = {}
        for arm, prefix in arms.items():
            mpath = Path(f"{prefix}.run_manifest.json")
            if not mpath.is_file():
                problems.append(f"{sc}/{arm}: no run manifest (missing or failed run)")
                # an explicit row, so an incomplete run can never disappear from the table
                status = "MISSING: no run directory" if not prefix.parent.is_dir() else "FAILED: no run manifest"
                summary.append({"scenario": sc, "arm": arm, "status": status})
                continue
            manifests[arm] = json.loads(mpath.read_text())
        control = manifests.get("scaffolds (M3 control)")
        control_rounds: dict[int, set[str]] = {}
        for arm, prefix in arms.items():
            m = manifests.get(arm)
            if m is None:
                continue
            valid = "control" if arm.startswith("scaffolds") else ""
            if control is not None and not arm.startswith("scaffolds"):
                diff = settings_problems(control, m)
                valid = "identical settings" if not diff else "DIFFERENT: " + ", ".join(diff)
                if diff:
                    problems.append(f"{sc}/{arm}: settings differ from the control ({', '.join(diff)})")
            work = Path(m["work_dir"])
            tsv = Path(f"{prefix}.targets.tsv")
            sources = {int(r["round"]): r for r in csv.DictReader(tsv.open(), delimiter="\t")} if tsv.is_file() else {}
            rounds_tsv = list(csv.DictReader(Path(f"{prefix}.rounds.tsv").open(), delimiter="\t"))
            last_scores: dict[int, Any] = {}
            for rd in sorted(work.glob("round_*")):
                r = int(rd.name.split("_")[1])
                direct = set((rd / "recruited_reads.txt").read_text().split())
                pool = fastq_names(rd / "pool_1.fq") | fastq_names(rd / "pool_2.fq") | fastq_names(rd / "pool_s.fq")
                rescued = pool - direct
                if arm.startswith("scaffolds"):
                    control_rounds[r] = direct
                c = control_rounds.get(r)
                jaccard = len(direct & c) / len(direct | c) if c is not None and (direct | c) else None
                row: dict[str, Any] = {
                    "scenario": sc,
                    "arm": arm,
                    "round": r,
                    "target_source": sources.get(r, {}).get("source", "scaffolds"),
                    "fallback_reason": sources.get(r, {}).get("fallback_reason", ""),
                    # target-set size, connectivity and branching (targets.tsv; empty for the scaffold control)
                    **{
                        key: sources.get(r, {}).get(key, "")
                        for key in (
                            "policy",
                            "records",
                            "bp",
                            "growth_ratio",
                            "arg_components",
                            "excluded_components",
                            "excluded_segments",
                            "excluded_bp",
                            "branching_segments",
                            "max_end_degree",
                            "max_link_distance",
                            "repeat_suspects",
                            "candidate_only_segments",
                        )
                    },
                    "template_bp": rounds_tsv[r]["template_bp"] if r < len(rounds_tsv) else "",
                    "direct": len(direct),
                    "rescued": len(rescued),
                    "jaccard_direct_vs_control": round(jaccard, 4) if jaccard is not None else "",
                }
                for kind, names in (("direct", direct), ("rescued", rescued)):
                    for s in recruitment_scores(names, origins, truth, RECRUITMENT_WINDOWS, targets):
                        kb = s.window_bp // 1000
                        row[f"{kind}_precision_{kb}kb"] = round(s.precision, 4) if s.precision is not None else ""
                        row[f"{kind}_recall_{kb}kb"] = round(s.recall, 4) if s.recall is not None else ""
                    last_scores[r] = row
                fr = feature_recruitment(direct | rescued, origins, truth)
                row["paralog_reads_recruited"] = fr["paralog_recruited"]
                row["homolog_gene_reads_recruited"] = fr["homolog_gene_recruited"]
                row["pool_reads"] = len(pool)
                row["pool_by_replicon"], row["pool_off_target_20kb"] = pool_origins(pool, origins, targets)
                per_round.append(row)
            final = read_fasta(Path(f"{prefix}.fasta")) if Path(f"{prefix}.fasta").stat().st_size else {}
            ev = summary_metrics(evaluate_contigs(final, truth, targets))
            last = sorted(work.glob("round_*"))[-1]
            scaffolds = (
                read_fasta(last / "spades" / "scaffolds.fasta")
                if (last / "spades" / "scaffolds.fasta").is_file()
                else {}
            )
            cov = context_coverage(scaffolds, truth, targets)
            lr = last_scores.get(max(last_scores)) if last_scores else {}
            summary.append(
                {
                    "scenario": sc,
                    "arm": arm,
                    "status": "completed",
                    "settings": valid,
                    "rounds": m["rounds"],
                    "stopped_by": m["stopped_by"],
                    "fallback_rounds": sum(1 for v in sources.values() if v.get("fallback_reason")),
                    "wall_seconds": m["resources"]["wall_seconds"],
                    "peak_rss_kb_children": m["resources"].get("peak_rss_kb_children", ""),
                    "kma_calls": m.get("tool_calls", {}).get("kma", ""),
                    "spades_calls": m.get("tool_calls", {}).get("spades.py", ""),
                    "template_bp_last": rounds_tsv[-1]["template_bp"],
                    "direct_last": lr.get("direct", ""),
                    "direct_precision_5kb_last": lr.get("direct_precision_5kb", ""),
                    "direct_recall_5kb_last": lr.get("direct_recall_5kb", ""),
                    "rescued_precision_5kb_last": lr.get("rescued_precision_5kb", ""),
                    "paralog_reads_last": lr.get("paralog_reads_recruited", ""),
                    "homolog_gene_reads_last": lr.get("homolog_gene_reads_recruited", ""),
                    "pool_reads_last": lr.get("pool_reads", ""),
                    "pool_off_target_20kb_last": lr.get("pool_off_target_20kb", ""),
                    "pool_by_replicon_last": lr.get("pool_by_replicon", ""),
                    "candidate_only_rounds": sum(
                        1 for v in sources.values() if (v.get("candidate_only_segments") or "0") not in ("0", "")
                    ),
                    "final_contigs": len(final),
                    **ev,
                    "context_in_any_scaffold_bp": sum(u + d for u, d in cov.values()),
                }
            )
    args.out.mkdir(parents=True, exist_ok=True)
    for name, rows in (("summary.tsv", summary), ("rounds.tsv", per_round)):
        columns = list(dict.fromkeys(k for r in rows for k in r))
        with (args.out / name).open("w") as h:
            h.write("\t".join(columns) + "\n")
            for r in rows:
                h.write("\t".join("" if r.get(k) is None else str(r.get(k, "")) for k in columns) + "\n")
    for p in problems:
        print("PROBLEM:", p)
    print(f"{len(summary)} runs summarised; {len(problems)} problem(s); tables in {args.out}")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
