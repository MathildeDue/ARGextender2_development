"""Score legacy (Perl) baseline runs on synthetic fixtures (M2; evaluation spec v3).

The scored sequences are the run's final selected scaffolds (`<prefix>.fasta`).
Every metric comes from `argextender.eval.metrics`: each contig is assigned to
one source occurrence per gene family and both of its flanks are compared with
that occurrence's context only, and an occurrence's correct flank comes from a
single contig, so correct flank is never combined across source contexts or
across contigs.

Besides the spec metrics this module adds three things the M2 baseline needs:

- an **independent post-assembly annotation** of the final contigs against one
  complete reference database, the same for every control, so controls that
  gave the Perl script different databases can be compared fairly; the four
  legacy output files are only read, never changed;
- a **classification of non-target ARGs** (e.g. F5's pan_2): not assembled,
  or assembled and annotated, or assembled but missing from the legacy
  annotation because the run's database did not contain the gene;
- **B13 provenance**: which instrumented iteration each final output file is
  identical to (all four should come from the same, last, iteration).
"""

from __future__ import annotations

import gzip
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from argextender.eval.align import find_gene, revcomp
from argextender.eval.metrics import (
    CANDIDATE_IDENTITY,
    COMPLETE_COVERAGE,
    FLANK_CAP_BP,
    MIN_HIT_BP,
    RECOVERED_IDENTITY,
    SampleEvaluation,
    evaluate_contigs,
    target_instances,
)
from argextender.eval.truth import Instance, Truth, load_truth, read_fasta
from argextender.legacy.trace import RoundRow, parse_trace

OUTPUT_SUFFIXES = (".fasta", ".gfa", ".frag.gz", ".frag_raw.gz")
# Instrumented snapshot (legacy/patches/keep_intermediates.patch) that each final output should equal.
SNAPSHOT_OF = {
    ".fasta": "select.tmp.target.index.fasta",
    ".gfa": "spades.assembly_graph_with_scaffolds.gfa",
    ".frag.gz": "select.tmp.target.kma.frag.gz",
    ".frag_raw.gz": "select.tmp.target.kma.frag_raw.gz",
}
# Other snapshots an output can come from in the abnormal last-iteration cases (B13, investigation §12.2).
ALTERNATIVE_SNAPSHOTS = {".frag.gz": ("recruit.tmp.target.kma.frag.gz",)}


def read_clusters(path: Path) -> dict[str, str]:
    """PanRes gene -> gene cluster, from a TSV with columns gene_id and gene_cluster."""
    out: dict[str, str] = {}
    lines = path.read_text().splitlines()
    header = lines[0].split("\t")
    gi, ci = header.index("gene_id"), header.index("gene_cluster")
    for line in lines[1:]:
        if line.strip():
            fields = line.split("\t")
            out[fields[gi]] = fields[ci]
    return out


def _content(path: Path) -> bytes:
    data = path.read_bytes()
    return gzip.decompress(data) if path.suffix == ".gz" else data


# --- legacy annotation (.frag.gz) --------------------------------------------------


def legacy_annotation(frag: Path) -> dict[str, set[str]]:
    """Contig -> reference names in a legacy `.frag.gz` (column 6 template, column 7 query; first tokens)."""
    out: dict[str, set[str]] = {}
    if not frag.is_file():
        return out
    with gzip.open(frag, "rt") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 7:
                out.setdefault(fields[6].split()[0], set()).add(fields[5].split()[0])
    return out


# --- independent post-assembly annotation ------------------------------------------


@dataclass(frozen=True)
class AnnotationHit:
    contig: str
    gene: str
    cluster: str | None
    identity: float
    coverage: float
    contig_start: int  # 0-based, half-open
    contig_end: int
    strand: str

    @property
    def complete(self) -> bool:
        return self.coverage >= COMPLETE_COVERAGE


def annotate_contigs(
    contigs: dict[str, str], database: dict[str, str], clusters: dict[str, str] | None = None
) -> list[AnnotationHit]:
    """Every database gene found in every contig (>= 90% identity over >= 100 bp, spec §3.1 candidate rule).

    The same database and rule are used for every control, independently of
    which database the Perl script was given.
    """
    hits = []
    for name in sorted(contigs):
        for gene in sorted(database):
            hit = find_gene(contigs[name], database[gene], min_identity=CANDIDATE_IDENTITY, min_length=MIN_HIT_BP)
            if hit is not None:
                hits.append(
                    AnnotationHit(
                        name,
                        gene,
                        (clusters or {}).get(gene),
                        round(hit.identity, 4),
                        round(hit.coverage, 4),
                        hit.contig_start,
                        hit.contig_end,
                        hit.strand,
                    )
                )
    return hits


# --- non-target ARGs (e.g. F5 pan_2) -----------------------------------------------


@dataclass(frozen=True)
class NonTargetResult:
    instance: str
    gene: str
    candidate: bool  # some final contig carries a candidate hit of this occurrence
    assembled: bool  # ... fully recovered (>= 90% coverage, >= 99% identity to the source occurrence)
    in_run_database: bool  # the gene was in the database the Perl script was given
    legacy_annotated: bool  # the gene appears in the run's final .frag.gz
    independently_annotated: bool  # the independent annotation finds the gene in a final contig
    status: str


def classify_non_targets(
    truth: Truth,
    targets: list[Instance],
    contigs: dict[str, str],
    run_database_ids: set[str],
    legacy: dict[str, set[str]],
    annotation: list[AnnotationHit],
) -> list[NonTargetResult]:
    """Separate failure to assemble a non-target ARG from failure to annotate it (database restriction)."""
    target_ids = {t.id for t in targets}
    legacy_genes = {g for genes in legacy.values() for g in genes}
    annotated = {h.gene for h in annotation if h.complete}
    out = []
    for inst in sorted(truth.instances, key=lambda i: i.id):
        if not inst.in_database or inst.id in target_ids:
            continue
        result = evaluate_contigs(contigs, truth, [inst]).instances[inst.id]
        in_db = inst.gene_id in run_database_ids
        legacy_hit = inst.gene_id in legacy_genes
        if not result.candidate:
            status = "not_assembled"
        elif not result.recovered:
            status = "partially_assembled"
        elif legacy_hit:
            status = "assembled_and_annotated"
        elif not in_db:
            status = "assembled_not_annotated_absent_from_run_database"
        else:
            status = "assembled_not_annotated_although_in_run_database"
        out.append(
            NonTargetResult(
                inst.id,
                inst.gene_id,
                result.candidate,
                result.recovered,
                in_db,
                legacy_hit,
                inst.gene_id in annotated,
                status,
            )
        )
    return out


# --- B13: which iteration each final output comes from -----------------------------


def output_provenance(prefix: Path, iters_dir: Path) -> dict[str, list[str]]:
    """Final output suffix -> snapshots (`iter_NNN/<file>`) with identical content (gz compared decompressed)."""
    snapshots = sorted(p for p in iters_dir.glob("iter_*") if p.is_dir()) if iters_dir.is_dir() else []
    out: dict[str, list[str]] = {}
    for suffix in OUTPUT_SUFFIXES:
        final = Path(f"{prefix}{suffix}")
        if not final.is_file():
            out[suffix] = []
            continue
        data = _content(final)
        names = (SNAPSHOT_OF[suffix], *ALTERNATIVE_SNAPSHOTS.get(suffix, ()))
        out[suffix] = [
            f"{snap.name}/{name}"
            for snap in snapshots
            for name in names
            if (snap / name).is_file() and _content(snap / name) == data
        ]
    return out


def b13_verdict(provenance: dict[str, list[str]], last_iteration: str | None) -> str:
    """'consistent' if every final output equals the last iteration's expected snapshot."""
    if last_iteration is None or any(not v for v in provenance.values()):
        return "undetermined"
    expected = {s: f"{last_iteration}/{SNAPSHOT_OF[s]}" for s in OUTPUT_SUFFIXES}
    return "consistent" if all(expected[s] in provenance[s] for s in OUTPUT_SUFFIXES) else "mixed"


# --- per-iteration trajectory (B4) -------------------------------------------------


CONTEXT_K = 31  # k-mer length for context coverage by any scaffold


def _kmers(seqs: list[str], k: int = CONTEXT_K) -> set[str]:
    out: set[str] = set()
    for s in seqs:
        for strand in (s.upper(), revcomp(s.upper())):
            out.update(strand[i : i + k] for i in range(len(strand) - k + 1))
    return out


def covered_bp(sequence: str, kmers: set[str], k: int = CONTEXT_K) -> int:
    """Bases of `sequence` covered by an exact k-mer present in `kmers` (either strand)."""
    covered = [False] * len(sequence)
    s = sequence.upper()
    for i in range(len(s) - k + 1):
        if s[i : i + k] in kmers:
            for j in range(i, i + k):
                covered[j] = True
    return sum(covered)


def context_coverage(
    scaffolds: dict[str, str], truth: Truth, targets: list[Instance], length: int = FLANK_CAP_BP
) -> dict[str, tuple[int, int]]:
    """Per target: bp of its true upstream / downstream context (first `length` bp) present in ANY scaffold.

    This ignores whether the sequence is joined to the ARG: comparing it with the
    correct flank of the ARG-carrying contig separates "flank never assembled"
    from "flank assembled but on separate scaffolds" (B4).
    """
    kmers = _kmers(list(scaffolds.values()))
    return {
        t.id: (covered_bp(truth.context(t, "up", length), kmers), covered_bp(truth.context(t, "down", length), kmers))
        for t in targets
    }


def arg_segment_links(gfa: Path, genes: list[str]) -> list[dict[str, Any]]:
    """Segments of an assembly graph that carry a (>= 90% complete) target gene, with the links at each end.

    More than one link at an end means the graph branches there, so a scaffold
    cannot continue unambiguously from the ARG into one context.
    """
    if not gfa.is_file():
        return []
    segments: dict[str, str] = {}
    links: list[tuple[str, str, str, str]] = []
    for line in gfa.read_text().splitlines():
        f = line.split("\t")
        if f[0] == "S" and len(f) >= 3:
            segments[f[1]] = f[2]
        elif f[0] == "L" and len(f) >= 5:
            links.append((f[1], f[2], f[3], f[4]))
    out = []
    for name, seq in sorted(segments.items()):
        hits = [find_gene(seq, g, min_identity=CANDIDATE_IDENTITY, min_length=MIN_HIT_BP) for g in genes]
        if not any(h is not None and h.coverage >= COMPLETE_COVERAGE for h in hits):
            continue
        right = {(b, bo) for a, ao, b, bo in links if a == name and ao == "+"} | {
            (a, ao) for a, ao, b, bo in links if b == name and bo == "-"
        }
        left = {(b, bo) for a, ao, b, bo in links if a == name and ao == "-"} | {
            (a, ao) for a, ao, b, bo in links if b == name and bo == "+"
        }
        out.append({"segment": name, "length": len(seq), "left_links": len(left), "right_links": len(right)})
    return out


def iteration_trajectory(
    iters_dir: Path, truth: Truth, targets: list[Instance], rounds: list[RoundRow] | None = None
) -> list[dict[str, Any]]:
    """Per instrumented iteration (an intermediate snapshot, never a final output):

    read counts; spec metrics of the selected scaffolds (the next recruitment
    target); the whole assembly (scaffold count, target context present in any
    scaffold); and the branching of the ARG segment in the assembly graph.
    Consecutive identical snapshots (a looping run) are scored once and marked.
    """
    by_index = {r.iteration: r for r in rounds or []}
    genes = sorted({truth.gene_sequence(t) for t in targets})
    rows: list[dict[str, Any]] = []
    previous_key: tuple[bytes, ...] | None = None
    previous: dict[str, Any] = {}
    snapshots = sorted(p for p in iters_dir.glob("iter_*") if p.is_dir()) if iters_dir.is_dir() else []
    for i, snap in enumerate(snapshots):
        sel = snap / SNAPSHOT_OF[".fasta"]
        scaf = snap / "spades.scaffolds.fasta"
        gfa = snap / "spades.assembly_graph_with_scaffolds.gfa"
        key = tuple(p.read_bytes() if p.is_file() else b"" for p in (sel, scaf, gfa))
        r = by_index.get(i)
        base = {
            "iteration": snap.name,
            "kind": "intermediate snapshot",
            "snapshot_complete": sel.is_file(),
            "recruited_read_ids": r.recruited_read_ids if r else None,
            "readcount_aln": r.readcount_aln if r else None,
        }
        if key == previous_key:
            rows.append({**previous, **base, "same_as_previous": True})
            continue
        selected = read_fasta(sel) if sel.is_file() else {}
        scaffolds = read_fasta(scaf) if scaf.is_file() else {}
        coverage = context_coverage(scaffolds, truth, targets)
        arg_segs = arg_segment_links(gfa, genes)
        metrics = {
            "selected_contigs": len(selected),
            "selected_bp": sum(len(s) for s in selected.values()),
            "assembly_scaffolds": len(scaffolds),
            "assembly_bp": sum(len(s) for s in scaffolds.values()),
            "context_in_any_scaffold_bp": sum(u + d for u, d in coverage.values()),
            "context_possible_bp": sum(
                len(truth.context(t, "up", FLANK_CAP_BP)) + len(truth.context(t, "down", FLANK_CAP_BP)) for t in targets
            ),
            "arg_segments": len(arg_segs),
            "arg_segment_max_links": max((max(s["left_links"], s["right_links"]) for s in arg_segs), default=None),
            **summary_metrics(evaluate_contigs(selected, truth, targets)),
        }
        previous_key, previous = key, metrics
        rows.append({**metrics, **base, "same_as_previous": False})
    return rows


def first_no_improvement(readcounts: list[int]) -> int | None:
    """First loop iteration whose summed readCountAln does not exceed the previous best (Perl's stop rule).

    Index 0 is the first runIteration call before the loop; the loop compares
    from index 1 on against the best value since then (`$prev_matches` starts at 0).
    """
    best = 0
    for i, value in enumerate(readcounts[1:], start=1):
        if value > best:
            best = value
        else:
            return i
    return None


# --- run summary --------------------------------------------------------------------


def summary_metrics(ev: SampleEvaluation) -> dict[str, Any]:
    assessed = [c for c in ev.contigs if c.instance]
    sides = [f for c in assessed for f in (c.up, c.down) if f is not None]
    rec = [r for r in ev.instances.values() if r.recoverable]
    return {
        "primary_metric_bp": ev.primary_metric,
        "flank_precision": ev.flank_precision,
        "correct_flank_bp": sum(c.correct for c in assessed),
        "incorrect_flank_bp": sum(c.incorrect for c in assessed),
        "incorrect_joins": sum(1 for f in sides if f.incorrect > 0),
        "unscored_bp": sum(c.unscored for c in assessed),
        "instance_recall": ev.instance_recall,
        "candidate_rate": ev.candidate_rate,
        "context_recall": ev.context_recall,
        "contexts_total": len({ev.contexts[r.instance] for r in rec}),
        "ambiguous_assignments": ev.ambiguous_assignments,
        "recoverable_targets": len(rec),
    }


def score_run(
    prefix: Path,
    fixture_dir: Path,
    annotation_db: Path,
    seeds: list[str],
    clusters: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Score one legacy run (its final selected scaffolds) against a fixture's truth.

    `prefix` is the run's output prefix (`<prefix>.fasta`, `<prefix>.run_manifest.json`, ...).
    """
    manifest_path = Path(f"{prefix}.run_manifest.json")
    manifest: dict[str, Any] = json.loads(manifest_path.read_text()) if manifest_path.is_file() else {}
    # Without a manifest (the job was killed, e.g. at its time limit) the work
    # directory is the harness default and only the iteration snapshots exist.
    truth = load_truth(fixture_dir)
    targets = target_instances(truth, seeds, clusters)
    # Final scores only for runs that finished and wrote all four outputs. A
    # killed (e.g. timed-out) run has no final outputs; its snapshots are
    # reported per iteration only and never treated as final results.
    final_ok = bool(manifest) and manifest.get("exit_code") == 0
    final_ok = final_ok and all(Path(f"{prefix}{s}").is_file() for s in OUTPUT_SUFFIXES)
    fasta = Path(f"{prefix}.fasta")
    contigs = read_fasta(fasta) if final_ok else {}
    ev = evaluate_contigs(contigs, truth, targets)

    run_db_path = Path(manifest["inputs"]["db"]["path"]) if manifest else None
    run_db_ids = set(read_fasta(run_db_path)) if run_db_path and run_db_path.is_file() else set()
    legacy = legacy_annotation(Path(f"{prefix}.frag.gz"))
    annotation = annotate_contigs(contigs, read_fasta(annotation_db), clusters)
    non_targets = classify_non_targets(truth, targets, contigs, run_db_ids, legacy, annotation) if final_ok else []

    work_dir = Path(manifest["work_dir"]) if manifest else Path(f"{prefix}.legacy_work")
    iters_dir = work_dir / "out.iters"
    rounds = parse_trace(iters_dir) if iters_dir.is_dir() else []
    readcounts = [r.readcount_aln for r in rounds]
    provenance = output_provenance(prefix, iters_dir)
    snapshots = sorted(p.name for p in iters_dir.glob("iter_*")) if iters_dir.is_dir() else []
    last = snapshots[-1] if snapshots else None

    instances = []
    for inst in targets if final_ok else []:
        r = ev.instances[inst.id]
        instances.append(
            {
                "instance": inst.id,
                "gene": inst.gene_id,
                "context": ev.contexts.get(inst.id),
                "recoverable": r.recoverable,
                "candidate": r.candidate,
                "recovered": r.recovered,
                "best_contig": r.best_contig,
                "correct_up_bp": r.correct_up,
                "correct_down_bp": r.correct_down,
                "capped_total_bp": r.capped_total(),
            }
        )
    contig_rows = [
        {
            "contig": c.contig,
            "length": len(contigs[c.contig]),
            "instance": c.instance,
            "identity": round(c.hit.identity, 4) if c.hit else None,
            "gene_coverage": round(c.hit.coverage, 4) if c.hit else None,
            "recovered_arg": c.recovered,
            "up_correct": c.up.correct if c.up else None,
            "up_incorrect": c.up.incorrect if c.up else None,
            "down_correct": c.down.correct if c.down else None,
            "down_incorrect": c.down.incorrect if c.down else None,
            "unscored": c.unscored,
            "tied_with": ",".join(c.tied),
            "legacy_annotation": ",".join(sorted(legacy.get(c.contig, ()))),
        }
        for c in ev.contigs
    ]
    resources = manifest.get("resources", {})
    if not manifest:
        run_class = "no final outputs (killed: no run manifest)"
    elif manifest.get("exit_code") != 0:
        run_class = f"failed (exit {manifest.get('exit_code')})"
    else:
        run_class = "completed" if final_ok else "completed without all four outputs"
    return {
        "prefix": str(prefix),
        "fixture": fixture_dir.name,
        "exit_code": manifest.get("exit_code"),
        "run_class": run_class,
        "final_outputs": final_ok,
        "script": manifest.get("script", {}).get("name"),
        "run_database": str(run_db_path) if run_db_path else None,
        "annotation_database": str(annotation_db),
        "kma_version": manifest.get("tools", {}).get("kma", {}).get("version"),
        "legacy_reported_iterations": manifest.get("legacy_reported_iterations"),
        "iterations_run": manifest.get("iterations_run"),
        "snapshots": len(rounds),
        "first_no_improvement_iteration": first_no_improvement(readcounts),
        "max_readcount_aln": max(readcounts) if readcounts else None,
        "wall_seconds": resources.get("wall_seconds"),
        "cpu_seconds": resources.get("cpu_seconds"),
        "peak_rss_kb": resources.get("peak_rss_kb"),
        "final_contigs": len(contigs) if final_ok else None,
        "final_bp": sum(len(s) for s in contigs.values()) if final_ok else None,
        "summary": summary_metrics(ev) if final_ok else dict.fromkeys(summary_metrics(ev)),
        "instances": instances,
        "contigs": contig_rows,
        "non_targets": [vars(n) for n in non_targets],
        "annotation": [vars(h) | {"complete": h.complete} for h in annotation],
        "b13": {"provenance": provenance, "last_iteration": last, "verdict": b13_verdict(provenance, last)},
        "iterations": iteration_trajectory(iters_dir, truth, targets, rounds),
        "thresholds": {
            "candidate_identity": CANDIDATE_IDENTITY,
            "min_hit_bp": MIN_HIT_BP,
            "complete_coverage": COMPLETE_COVERAGE,
            "recovered_identity": RECOVERED_IDENTITY,
        },
    }
