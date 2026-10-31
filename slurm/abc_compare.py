"""A/B/C analysis (plan 08 §3): the same scoring definitions and synthetic truth for every strategy.

For every scenario and arm (default: A-graph, A-scaffold, B3-graph, C) of one abc_pilot job:

  settings     identical across arms except schedule / assemble_every / profile / target source / graph
               policy: reads, seeds, database, tool executables, stop rule, round limit, threads, flags
  rounds.tsv   per recruitment round (1-based): assembled or not; direct, rescued, new and cumulative
               reads; the active pool (what an assembly after the round receives) and cumulative reads,
               each with on-target (within 5 / 20 kb of a target ARG instance) and off-target counts and
               precision / recall at 1/5/10/20 kb; paralog and homolog reads; the recruitment frontier
               (bp reached into the genuine flanks, min / mean / max over the target instances' sides)
  assemblies.tsv  per scheduled assembly (A: every round; B: every N-th and the last; C: the last): the
               selected scaffolds scored by the evaluation spec (correct flank, flank precision, incorrect
               joins, instance and context recall) and context present in any scaffold
  frontier.tsv per round, instance and side: the frontier in bp
  summary.tsv  per run: rounds, assemblies, stop reason, final-output metrics, cost, round of the last
               frontier and flank gain, and the exploratory saturation round (plan 08 §5, S12; a
               measurement, never a stopping rule)

Exits 1 if a run is missing, incomplete (fewer rounds than expected), its settings differ, or a graph arm
used another graph-anchor rule than --anchor-rule (default bandage-reduce, D55; legacy-match before D55, D50;
jobs before D50 used D49).

Usage: python abc_compare.py --runs runs/abc/JOB --fixtures runs/m2/fixtures --clusters TSV --out DIR
       [--scenarios F1_single_context,...] [--arms A-graph,...] [--rounds 15]
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from pathlib import Path
from typing import Any

from argextender.eval.legacy_score import context_coverage, read_clusters, summary_metrics
from argextender.eval.metrics import (
    RECRUITMENT_WINDOWS,
    circular_distance,
    evaluate_contigs,
    feature_recruitment,
    recruitment_frontier,
    recruitment_scores,
    target_instances,
)
from argextender.eval.truth import load_read_origins, load_truth, read_fasta
from argextender.fastq import load_reads
from argextender.tools import sha256_file

SCENARIOS = (
    "F1_single_context",
    "F2_is_flanked_plasmid",
    "F3_two_contexts",
    "F4_near_identical_alleles",
    "F5_ambiguous_overlapping_hits",
    "F6_homologs_and_paralogs",
)
ARMS = ("A-graph", "A-scaffold", "B3-graph", "C")
REFERENCE_ARM = "A-scaffold"
MAY_DIFFER = {"schedule", "assemble_every", "profile", "target_source", "graph_policy", "out_prefix"}
SAME_CONFIG = (
    "reads_1",
    "reads_2",
    "singletons",
    "targets",
    "stop_rule",
    "max_loop_rounds",
    "threads",
    "expected_versions",
    "kma_index_flags",
    "kma_recruit_flags",
    "kma_select_flags",
    "spades_flags",
)
# exploratory saturation (plan 08 §5, S12): reported, never used to stop a run
SAT_FRONTIER_BP = 150
SAT_WINDOW = 3
ON_TARGET_BP = 20_000


def fastq_names(path: Path) -> set[str]:
    if not path.is_file():
        return set()
    return {line[1:].split()[0] for i, line in enumerate(path.read_text().splitlines()) if i % 4 == 0 and line}


def pool_names(rd: Path, names: dict[str, list[str]]) -> set[str]:
    """The round's active pool: pool.json (B/C, record indices) or the pool FASTQs (A)."""
    if (rd / "pool.json").is_file():
        pool = json.loads((rd / "pool.json").read_text())
        out = {names[m][i] for i in pool["pairs"] for m in ("1", "2")}
        return out | {names["s"][i] for i in pool["singles"]}
    return fastq_names(rd / "pool_1.fq") | fastq_names(rd / "pool_2.fq") | fastq_names(rd / "pool_s.fq")


def first_rounds(prefix: Path) -> dict[str, int]:
    with gzip.open(f"{prefix}.reads_history.tsv.gz", "rt") as h:
        return {r["read"]: int(r["first_round"]) for r in csv.DictReader(h, delimiter="\t")}


def scores(kind: str, reads: set[str], origins: Any, truth: Any, targets: Any) -> dict[str, Any]:
    out: dict[str, Any] = {f"{kind}_reads": len(reads)}
    for s in recruitment_scores(reads, origins, truth, RECRUITMENT_WINDOWS, targets):
        kb = s.window_bp // 1000
        out[f"{kind}_precision_{kb}kb"] = round(s.precision, 4) if s.precision is not None else ""
        out[f"{kind}_recall_{kb}kb"] = round(s.recall, 4) if s.recall is not None else ""
        if s.window_bp in (5_000, ON_TARGET_BP):
            out[f"{kind}_on_target_{kb}kb"] = s.true_positives
            out[f"{kind}_off_target_{kb}kb"] = s.recruited - s.true_positives
    return out


def last_gain(values: list[tuple[int, float]]) -> int | str:
    """The round of the last increase of a series [(round, value), ...]; '' if it never increased."""
    best, at = None, ""
    for k, v in values:
        if best is None:
            best = v
        elif v > best:
            best, at = v, k
    return at


def saturation_round(rows: list[dict[str, Any]]) -> int | str:
    """First round after which, for SAT_WINDOW rounds, no frontier side grew by >= SAT_FRONTIER_BP and no
    new on-target read was recruited (exploratory, plan 08 §5); 'not reached' within the run."""
    for i, r in enumerate(rows):
        later = rows[i + 1 : i + 1 + SAT_WINDOW]
        if len(later) < SAT_WINDOW:
            break
        grew = any(x["frontier_max_gain_bp"] >= SAT_FRONTIER_BP or x["new_on_target_20kb"] > 0 for x in later)
        if not grew:
            return int(r["recruitment_round"])
    return "not reached"


def analyse_run(prefix: Path, scenario_dir: Path, clusters: dict[str, str], seed: str) -> dict[str, Any]:
    """Every per-round, per-assembly and summary measurement of one run (any schedule)."""
    m = json.loads(Path(f"{prefix}.run_manifest.json").read_text())
    work = Path(m["work_dir"])
    truth = load_truth(scenario_dir)
    origins = load_read_origins(scenario_dir)
    targets = target_instances(truth, [seed], clusters)
    cfg = m["config"]
    rs = load_reads(Path(cfg["reads_1"]), Path(cfg["reads_2"]), Path(cfg["singletons"]) if cfg["singletons"] else None)
    names = {mate: [r.name for r in recs] for mate, recs in rs.files().items()}
    rows_tsv = list(csv.DictReader(Path(f"{prefix}.rounds.tsv").open(), delimiter="\t"))
    first = first_rounds(prefix)
    near = target_neighbourhood(origins, truth, targets)
    rounds, assemblies, frontier_rows = [], [], []
    previous: dict[tuple[str, str], int] = {}
    for row in rows_tsv:
        r = int(row["round"])
        k = r + 1
        rd = work / f"round_{r:03d}"
        pool = pool_names(rd, names)
        cumulative = {n for n, f in first.items() if f <= r}
        new = {n for n, f in first.items() if f == r}
        fr_pool = recruitment_frontier(pool, origins, truth, targets)
        fr = recruitment_frontier(cumulative, origins, truth, targets)  # monotone: reached at any round so far
        gains = [fr[key] - previous.get(key, 0) for key in fr]
        previous = fr
        for inst, side in sorted(fr):
            frontier_rows.append(
                {
                    "recruitment_round": k,
                    "instance": inst,
                    "side": side,
                    "pool_frontier_bp": fr_pool[(inst, side)],
                    "cumulative_frontier_bp": fr[(inst, side)],
                }
            )
        feats = feature_recruitment(pool, origins, truth)
        out: dict[str, Any] = {
            "recruitment_round": k,
            "round": r,
            "assembled": row["assembled"] == "1",
            "templates": int(row["n_templates"]),
            "template_bp": int(row["template_bp"]),
            "direct": int(row["direct"]),
            "rescued": int(row["rescued"]),
            "new_reads": len(new),
            "new_on_target_20kb": len(new & near),
            "cumulative_reads": len(cumulative),
            **scores("pool", pool, origins, truth, targets),
            **scores("cumulative", cumulative, origins, truth, targets),
            "pool_paralog_reads": feats["paralog_recruited"],
            "pool_homolog_gene_reads": feats["homolog_gene_recruited"],
            "pool_frontier_min_bp": min(fr_pool.values(), default=0),
            "pool_frontier_max_bp": max(fr_pool.values(), default=0),
            "frontier_min_bp": min(fr.values(), default=0),
            "frontier_mean_bp": round(sum(fr.values()) / len(fr), 1) if fr else 0,
            "frontier_max_bp": max(fr.values(), default=0),
            "frontier_max_gain_bp": max(gains, default=0),
        }
        rounds.append(out)
        if out["assembled"]:
            sel = rd / "selected.fasta"
            contigs = read_fasta(sel) if sel.is_file() and sel.stat().st_size else {}
            scaffolds_path = rd / "spades" / "scaffolds.fasta"
            scaffolds = read_fasta(scaffolds_path) if scaffolds_path.is_file() else {}
            cov = context_coverage(scaffolds, truth, targets)
            assemblies.append(
                {
                    "recruitment_round": k,
                    "pool_reads": out["pool_reads"],
                    "selected_contigs": len(contigs),
                    **summary_metrics(evaluate_contigs(contigs, truth, targets)),
                    "context_in_any_scaffold_bp": sum(u + d for u, d in cov.values()),
                }
            )
    final = read_fasta(Path(f"{prefix}.fasta")) if Path(f"{prefix}.fasta").stat().st_size else {}
    fev = summary_metrics(evaluate_contigs(final, truth, targets))
    last = rounds[-1] if rounds else {}
    summary = {
        "recruitment_rounds": m.get("recruitment_rounds", len(rows_tsv)),
        "assemblies": len(assemblies),
        "assembly_rounds": ",".join(str(a["recruitment_round"]) for a in assemblies),
        "stopped_by": m["stopped_by"],
        "outputs_from_recruitment_round": (m["outputs_from_round"] + 1) if m["outputs_from_round"] is not None else "",
        "final_contigs": len(final),
        **{f"final_{key}": v for key, v in fev.items()},
        "last_pool_reads": last.get("pool_reads", ""),
        "last_pool_precision_5kb": last.get("pool_precision_5kb", ""),
        "last_pool_off_target_20kb": last.get("pool_off_target_20kb", ""),
        "last_cumulative_reads": last.get("cumulative_reads", ""),
        "last_cumulative_precision_5kb": last.get("cumulative_precision_5kb", ""),
        "last_frontier_min_bp": last.get("frontier_min_bp", ""),
        "last_frontier_max_bp": last.get("frontier_max_bp", ""),
        "max_pool_reads": max((x["pool_reads"] for x in rounds), default=0),
        "max_template_bp": max((x["template_bp"] for x in rounds), default=0),
        "round_of_last_frontier_gain": last_gain([(x["recruitment_round"], x["frontier_mean_bp"]) for x in rounds]),
        "round_of_last_flank_gain": last_gain([(a["recruitment_round"], a["correct_flank_bp"]) for a in assemblies]),
        "exploratory_saturation_round": saturation_round(rounds),
        "wall_seconds": m["resources"]["wall_seconds"],
        "peak_rss_kb_children": m["resources"].get("peak_rss_kb_children", ""),
        "kma_calls": m.get("tool_calls", {}).get("kma", ""),
        "spades_calls": m.get("tool_calls", {}).get("spades.py", ""),
    }
    return {"manifest": m, "rounds": rounds, "assemblies": assemblies, "frontier": frontier_rows, "summary": summary}


def target_neighbourhood(origins: Any, truth: Any, targets: Any) -> set[str]:
    """Read names originating within ON_TARGET_BP of a target ARG instance."""
    out = set()
    for name, ors in origins.items():
        for o in ors:
            rep = truth.replicons[o.replicon]
            if any(
                t.replicon == o.replicon
                and circular_distance(o.start, o.end, t.start, t.end, len(rep.sequence), rep.circular) <= ON_TARGET_BP
                for t in targets
            ):
                out.add(name)
                break
    return out


def settings_problems(reference: dict[str, Any], arm: dict[str, Any], work_ref: Path, work_arm: Path) -> list[str]:
    out = [k for k in SAME_CONFIG if reference["config"].get(k) != arm["config"].get(k)]
    out += [
        f"{t} executable" for t in ("kma", "spades.py") if reference["tools"][t]["sha256"] != arm["tools"][t]["sha256"]
    ]
    a, b = reference["inputs"]["files"], arm["inputs"]["files"]
    out += [f"input {k}" for k in sorted(set(a) | set(b)) if a.get(k, {}).get("sha256") != b.get(k, {}).get("sha256")]
    seeds = [sha256_file(w / "seeds.fasta") for w in (work_ref, work_arm)]
    if seeds[0] != seeds[1]:
        out.append("seeds")
    return out


def anchor_rule(m: dict[str, Any]) -> str | None:
    """The graph-anchor rule of a graph-target run; manifests from before the setting used D49."""
    if m["config"].get("target_source", "scaffolds") == "scaffolds":
        return None
    return m["config"].get("graph_anchor_rule", "seed-consistent")


def analyse(
    runs: Path,
    fixtures: Path,
    clusters: dict[str, str],
    scenarios: list[str],
    arms: list[str],
    seed: str,
    rounds: int,
    expected_anchor_rule: str = "bandage-reduce",
) -> tuple[dict[str, list[dict[str, Any]]], list[str]]:
    tables: dict[str, list[dict[str, Any]]] = {"summary": [], "rounds": [], "assemblies": [], "frontier": []}
    problems: list[str] = []
    for sc in scenarios:
        results: dict[str, dict[str, Any]] = {}
        for arm in arms:
            prefix = runs / arm / sc / sc
            if not Path(f"{prefix}.run_manifest.json").is_file():
                status = "MISSING: no run directory" if not prefix.parent.is_dir() else "FAILED: no run manifest"
                problems.append(f"{sc}/{arm}: {status}")
                tables["summary"].append({"scenario": sc, "arm": arm, "status": status})
                continue
            results[arm] = analyse_run(prefix, fixtures / sc, clusters, seed)
        ref = results.get(REFERENCE_ARM)
        for arm, res in results.items():
            m = res["manifest"]
            settings = "reference" if arm == REFERENCE_ARM else ""
            if ref is not None and arm != REFERENCE_ARM:
                diff = settings_problems(ref["manifest"], m, Path(ref["manifest"]["work_dir"]), Path(m["work_dir"]))
                settings = "identical settings" if not diff else "DIFFERENT: " + ", ".join(diff)
                if diff:
                    problems.append(f"{sc}/{arm}: settings differ ({', '.join(diff)})")
            rule = anchor_rule(m)
            if rule is not None and rule != expected_anchor_rule:  # A-graph and B(3) must share one rule (D50)
                settings = (
                    settings + "; " if settings else ""
                ) + f"ANCHOR RULE {rule} (expected {expected_anchor_rule})"
                problems.append(f"{sc}/{arm}: graph anchor rule {rule}, expected {expected_anchor_rule}")
            status = "completed"
            if res["summary"]["recruitment_rounds"] != rounds:
                status = f"INCOMPLETE: {res['summary']['recruitment_rounds']} of {rounds} rounds"
                problems.append(f"{sc}/{arm}: {status} (stopped by {m['stopped_by']})")
            key = {"scenario": sc, "arm": arm}
            tables["summary"].append(
                {**key, "status": status, "settings": settings, "anchor_rule": rule or "", **res["summary"]}
            )
            for name in ("rounds", "assemblies", "frontier"):
                tables[name] += [{**key, **x} for x in res[name]]
    return tables, problems


def write_tables(tables: dict[str, list[dict[str, Any]]], out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        columns = list(dict.fromkeys(k for r in rows for k in r))
        with (out / f"{name}.tsv").open("w") as h:
            h.write("\t".join(columns) + "\n")
            for r in rows:
                h.write("\t".join(fmt(r.get(k)) for k in columns) + "\n")


def fmt(v: Any) -> str:
    if v is None:
        return ""
    if isinstance(v, bool):
        return str(int(v))
    return str(v)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--runs", type=Path, required=True, help="runs/abc/<job>")
    parser.add_argument("--fixtures", type=Path, required=True)
    parser.add_argument("--clusters", type=Path, required=True)
    parser.add_argument("--seed", default="pan_27")
    parser.add_argument("--scenarios", default=",".join(SCENARIOS))
    parser.add_argument("--arms", default=",".join(ARMS))
    parser.add_argument("--rounds", type=int, default=15, help="expected recruitment rounds per run")
    parser.add_argument(
        "--anchor-rule",
        default="bandage-reduce",
        choices=("bandage-reduce", "legacy-match", "seed-consistent"),
        help="graph-anchor rule every graph arm must have used (D55: bandage-reduce; before D55 legacy-match)",
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    scenarios = [s for s in args.scenarios.split(",") if s]
    arms = [a for a in args.arms.split(",") if a]
    unknown = sorted(set(scenarios) - set(SCENARIOS)) + sorted(set(arms) - set(ARMS))
    if unknown:
        parser.error(f"unknown scenario or arm: {', '.join(unknown)}")
    tables, problems = analyse(
        args.runs,
        args.fixtures,
        read_clusters(args.clusters),
        scenarios,
        arms,
        args.seed,
        args.rounds,
        args.anchor_rule,
    )
    write_tables(tables, args.out)
    for p in problems:
        print("PROBLEM:", p)
    print(f"{len(tables['summary'])} runs summarised; {len(problems)} problem(s); tables in {args.out}")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
