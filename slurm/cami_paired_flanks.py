"""Raw flank lengths of the ARGs in each final assembly, matched to their CAMI reference loci for paired plots.

Flanks: exactly those of slurm/cami_flank_lengths.py (imported, not copied). An assembled ARG is a maximal
run of overlapping seed hits on a final contig (the run's arg_hits.tsv: >= 90% identity over >= 100 bp);
its left and right flank run to the neighbouring ARG or the contig end. Upstream/downstream follow the
strand of the locus's representative hit (+: upstream = left). No truth scoring, no MAX_DIFF, no coverage
filter: every assembled ARG gets a row in one of the three output tables.

Matching: the final contigs are placed on the sample's genomes with the evaluation's minimap2 settings
(refscore.MINIMAP2_CONTIGS, which keeps equally good placements on identical copies). For one assembled ARG:

  1. candidate placements = alignments of its contig covering >= 90% of the ARG interval (ARG_COVER);
  2. the best by aligned matches ('=' over the whole contig alignment) wins; exact ties are all kept;
  3. each kept placement projects the ARG interval onto the genome; its locus is the annotated ARG locus
     (truth annotation/loci.tsv: every locus, any coverage) with the largest overlap, >= 100 bp
     (refscore.MIN_LOCUS_OVERLAP);
  4. the loci of the kept placements are compared by context group (below):
       matched     every kept placement is on a locus, all in one context group (one locus, or copies with
                   an equivalent context: the ARG cannot and need not be told apart between them)
       ambiguous   kept placements on loci of different context groups, or tied with a placement on no locus
       no_locus    placed, but no kept placement overlaps an annotated locus by >= 100 bp
       unplaced    no alignment covers >= 90% of the ARG

Context groups: loci with an identical gene sequence (in gene orientation; the identical_copies rule of
cami_truth_annotate.py) AND identical sequence for CONTEXT_BP (5 kb = refscore.FLANK_CAP) on both sides.
CAMI plasmid copies (accessions with a digit prefix, `0NZ_...`) are rotations of one circular plasmid, so
their windows wrap around the sequence end; other sequences are linear and their windows stop at the
sequence end. Identical genes in different contexts (e.g. related strains differing within 5 kb) are
different groups, so an assembled ARG that ties between them is ambiguous rather than forced onto one.
match_id = the locus ID for a single-locus group, else `CG_<first locus>`; it is the key for pairing the
same ARG occurrence across strategies.

Outputs in OUT (refuses to overwrite):
  paired_flanks.tsv     every matched assembled ARG (all occurrences; `occurrence` numbers them within
                        sample, strategy and match_id in FASTA order; `occurrences_in_group` counts them)
  paired_primary.tsv    for the paired plots: per sample, strategy and match_id the occurrence with the
                        longest upstream + downstream flank among cluster_match = 1 rows (ties: FASTA order),
                        with occurrences_in_group and occurrences_cluster_match
  ambiguous_flanks.tsv  ambiguous assembled ARGs with their candidate loci and context groups
  unmatched_flanks.tsv  no_locus and unplaced assembled ARGs (reason column)
  validation.tsv        per sample and strategy: assembled ARGs = matched + ambiguous + unmatched rows; the
                        flank rows against --reference-flanks (flank_lengths.tsv of cami_flank_lengths.py):
                        same ARG loci, positions, seeds and flank lengths; total flank against the base mask
Exit status 1 when a validation check fails.

cluster_match: 1 if the PanRes cluster of the ARG's representative seed (arg_id) equals the matched
locus's cluster; unassigned loci have no cluster and give 0. Kept in paired_flanks.tsv, excluded from
paired_primary.tsv.

Usage: python cami_paired_flanks.py --cami-root runs/cami --benches bench_sasm,... --strategies A,B
       --seeds-from A --truth-root runs/cami/truth --panres-meta PanGenes.tsv --minimap2 PATH
       --reference-flanks runs/cami/flank_lengths/flank_lengths.tsv [--reference-flanks ...]
       [--sample sample_0 ...] [--threads N] --out DIR
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from cami_evaluate import build_index, run_minimap2
from cami_flank_lengths import discover, extract_run, sample_key, write_tsv

from argextender.eval.cami import rows as read_rows
from argextender.eval.refscore import FLANK_CAP, MIN_LOCUS_OVERLAP, MINIMAP2_CONTIGS, Aln, parse_paf
from argextender.eval.truth import read_fasta
from argextender.targets import read_fasta_records

ARG_COVER = 0.90  # a placement must cover this fraction of the assembled ARG interval
CONTEXT_BP = FLANK_CAP  # 5 kb on each side defines an equivalent context
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

FLANK_COLUMNS = (
    "sample",
    "strategy",
    "contig",
    "contig_bp",
    "locus_index",
    "arg_id",
    "all_arg_ids",
    "arg_cluster",
    "arg_class",
    "arg_strand",
    "arg_start",
    "arg_end",
    "upstream_bp",
    "downstream_bp",
    "upstream_type",
    "downstream_type",
    "upstream_arg_cut",
    "downstream_arg_cut",
)
MATCH_COLUMNS = (
    "sample",
    "strategy",
    "match_id",
    "match_type",
    "group_size",
    "tied_loci",
    "tied_placements",
    "ref_locus",
    "ref_accession",
    "ref_start",
    "ref_end",
    "ref_strand",
    "ref_best_gene",
    "ref_cluster",
    "ref_status",
    "ref_coverage",
    "ref_recoverable",
    "ref_target",
    "gene_copy_group",
    "gene_copies",
    "cluster_match",
    "occurrence",
    "occurrences_in_group",
    "aln_matches",
    "aln_identity",
    *FLANK_COLUMNS[2:],
)
PRIMARY_COLUMNS = (*MATCH_COLUMNS, "occurrences_cluster_match")
AMBIGUOUS_COLUMNS = (
    *FLANK_COLUMNS,
    "tied_placements",
    "candidate_loci",
    "candidate_groups",
    "placements_without_locus",
    "aln_matches",
)
UNMATCHED_COLUMNS = (*FLANK_COLUMNS, "reason", "best_target", "best_target_start", "best_target_end", "aln_matches")
VALIDATION_COLUMNS = (
    "sample",
    "strategy",
    "benchmark",
    "status",
    "assembled_args",
    "matched",
    "ambiguous",
    "no_locus",
    "unplaced",
    "accounted",
    "primary_rows",
    "cluster_mismatch",
    "total_flank_bp",
    "mask_flank_bp",
    "ref_args",
    "ref_flank_mismatches",
    "check",
)


# ---------------------------------------------------------------- context groups


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def is_circular(accession: str) -> bool:
    """CAMI plasmid copies carry a digit prefix (`0NZ_...`, `1NZ_...`): rotations of one circular plasmid."""
    return accession[:1].isdigit()


def context_key(seq: str, start: int, end: int, strand: str, circular: bool, window: int = CONTEXT_BP) -> str:
    """SHA-1 of gene + `window` bp on each side, in gene orientation (1-based inclusive start/end)."""
    a, b = start - 1, end
    gene = seq[a:b]
    if circular:
        n = len(seq)
        w = min(window, n - (b - a))
        triple = seq * 3
        up, down = triple[n + a - w : n + a], triple[n + b : n + b + w]
    else:
        up, down = seq[max(0, a - window) : a], seq[b : b + window]
    if strand == "-":
        gene, up, down = revcomp(gene), revcomp(down), revcomp(up)
    return hashlib.sha1(f"{up}|{gene}|{down}".encode()).hexdigest()


def gene_key(seq: str, start: int, end: int, strand: str) -> str:
    """SHA-1 of the gene in gene orientation (cami_truth_annotate.py's identical-copy rule)."""
    g = seq[start - 1 : end]
    return hashlib.sha1((g if strand == "+" else revcomp(g)).encode()).hexdigest()


def group_ids(keys: dict[str, str], order: list[str]) -> dict[str, tuple[str, int]]:
    """locus -> (group ID, group size); a group is named after its first locus in `order`."""
    members: dict[str, list[str]] = defaultdict(list)
    for lid in order:
        members[keys[lid]].append(lid)
    out = {}
    for m in members.values():
        gid = m[0] if len(m) == 1 else f"CG_{m[0]}"
        for lid in m:
            out[lid] = (gid, len(m))
    return out


def context_groups(
    loci: list[dict[str, str]], seqs: dict[str, str], window: int = CONTEXT_BP
) -> tuple[dict[str, tuple[str, int]], dict[str, tuple[str, int]]]:
    """(context group, identical-gene group) of every locus."""
    ctx, gene = {}, {}
    for r in loci:
        s = seqs[r["accession"]]
        a, b, strand = int(r["start"]), int(r["end"]), r["strand"]
        ctx[r["locus"]] = context_key(s, a, b, strand, is_circular(r["accession"]), window)
        gene[r["locus"]] = gene_key(s, a, b, strand)
    order = [r["locus"] for r in loci]
    return group_ids(ctx, order), group_ids(gene, order)


def load_sequences(genome_files: list[Path], wanted: set[str]) -> dict[str, str]:
    seqs: dict[str, str] = {}
    for f in genome_files:
        for name, s in read_fasta(f).items():
            if name in wanted:
                seqs[name] = s.upper()
    missing = wanted - set(seqs)
    if missing:
        sys.exit(f"error: loci on sequences missing from the genomes: {', '.join(sorted(missing)[:5])}")
    return seqs


# ---------------------------------------------------------------- assembled ARGs and their placement


@dataclass
class AssembledArg:
    """One ARG locus of a final contig with its two flanks (two rows of cami_flank_lengths.flank_rows)."""

    contig: str
    contig_bp: int
    locus_index: int
    arg_id: str
    all_arg_ids: str
    arg_class: str
    strand: str
    start: int  # 1-based inclusive contig coordinates
    end: int
    left: dict[str, Any] = field(default_factory=dict)
    right: dict[str, Any] = field(default_factory=dict)

    def flank_fields(self) -> dict[str, Any]:
        up, down = (self.left, self.right) if self.strand == "+" else (self.right, self.left)
        return {
            "contig": self.contig,
            "contig_bp": self.contig_bp,
            "locus_index": self.locus_index,
            "arg_id": self.arg_id,
            "all_arg_ids": self.all_arg_ids,
            "arg_class": self.arg_class,
            "arg_strand": self.strand,
            "arg_start": self.start,
            "arg_end": self.end,
            "upstream_bp": up["flank_bp"],
            "downstream_bp": down["flank_bp"],
            "upstream_type": up["flank_type"],
            "downstream_type": down["flank_type"],
            "upstream_arg_cut": up["arg_cut_by_contig_end"],
            "downstream_arg_cut": down["arg_cut_by_contig_end"],
        }


def assembled_args(flank_rows: list[dict[str, Any]]) -> list[AssembledArg]:
    """Pair the left/right rows of cami_flank_lengths into one record per assembled ARG (FASTA order)."""
    out: dict[tuple[str, int], AssembledArg] = {}
    for r in flank_rows:
        key = (r["scaffold_id"], r["locus_index"])
        if key not in out:
            out[key] = AssembledArg(
                r["scaffold_id"],
                r["scaffold_bp"],
                r["locus_index"],
                r["arg_id"],
                r["all_arg_ids"],
                r["arg_class"],
                r["arg_strand"],
                r["arg_start"],
                r["arg_end"],
            )
        setattr(out[key], r["flank_side"], r)
    for x in out.values():
        if not x.left or not x.right:
            raise ValueError(f"{x.contig} locus {x.locus_index}: flank rows incomplete")
    return list(out.values())


def project(a: Aln, start: int, end: int) -> tuple[int, int] | None:
    """Genome interval (1-based inclusive) of the aligned bases of contig positions start..end (1-based)."""
    lo, hi = start - 1, end - 1
    t = a.t0
    q = a.q0 if a.strand == "+" else a.q1 - 1
    step = 1 if a.strand == "+" else -1
    t_min = t_max = None
    num = ""
    for ch in a.cigar:
        if ch.isdigit():
            num += ch
            continue
        n, num = int(num), ""
        if ch in "=XM":
            # column i pairs contig position q + i*step with genome position t + i
            i0, i1 = (max(0, lo - q), min(n - 1, hi - q)) if step == 1 else (max(0, q - hi), min(n - 1, q - lo))
            if i0 <= i1:
                t_min = t + i0 if t_min is None else min(t_min, t + i0)
                t_max = t + i1 if t_max is None else max(t_max, t + i1)
            t, q = t + n, q + n * step
        elif ch == "I":
            q += n * step
        else:  # D
            t += n
    if t_min is None:
        return None
    return t_min + 1, t_max + 1


def locus_on(loci_by_acc: dict[str, list[tuple[int, int, str]]], target: str, interval: tuple[int, int]) -> str | None:
    """The locus overlapping a genome interval most, by >= MIN_LOCUS_OVERLAP bp (ties: first in table)."""
    s, e = interval
    best, best_ov = None, MIN_LOCUS_OVERLAP - 1
    for ls, le, lid in loci_by_acc.get(target, []):
        ov = min(e, le) - max(s, ls) + 1
        if ov > best_ov:
            best, best_ov = lid, ov
    return best


@dataclass
class Match:
    status: str  # matched / ambiguous / no_locus / unplaced
    loci: list[str] = field(default_factory=list)  # distinct loci of the tied placements (first seen order)
    groups: list[str] = field(default_factory=list)
    placements: int = 0
    without_locus: int = 0
    best: Aln | None = None
    best_interval: tuple[int, int] | None = None


def match_arg(
    x: AssembledArg,
    alns: list[Aln],
    loci_by_acc: dict[str, list[tuple[int, int, str]]],
    groups: dict[str, tuple[str, int]],
) -> Match:
    """Steps 1-4 of the module docstring for one assembled ARG."""
    length = x.end - x.start + 1
    covering = [a for a in alns if min(a.q1, x.end) - max(a.q0, x.start - 1) >= ARG_COVER * length]
    if not covering:
        return Match("unplaced")
    top = max(a.matches for a in covering)
    tied = [a for a in covering if a.matches == top]
    loci: list[str] = []
    without = 0
    first_interval = None
    for a in tied:
        iv = project(a, x.start, x.end)
        first_interval = first_interval or iv
        lid = locus_on(loci_by_acc, a.target, iv) if iv else None
        if lid is None:
            without += 1
        elif lid not in loci:
            loci.append(lid)
    group_list: list[str] = []
    for lid in loci:
        if groups[lid][0] not in group_list:
            group_list.append(groups[lid][0])
    m = Match("", loci, group_list, len(tied), without, tied[0], first_interval)
    if not loci:
        m.status = "no_locus"
    elif without or len(group_list) > 1:
        m.status = "ambiguous"
    else:
        m.status = "matched"
    return m


# ---------------------------------------------------------------- validation against flank_lengths.tsv


def reference_flanks(paths: list[Path]) -> dict[tuple[str, str], dict[tuple[str, int, str], dict[str, str]]]:
    """(sample, strategy) -> (contig, locus_index, side) -> row, from earlier flank_lengths.tsv tables."""
    ref: dict[tuple[str, str], dict[tuple[str, int, str], dict[str, str]]] = {}
    seen: dict[tuple[str, str], Path] = {}
    for p in paths:
        local: dict[tuple[str, str], dict[tuple[str, int, str], dict[str, str]]] = defaultdict(dict)
        with p.open() as h:
            for r in csv.DictReader(h, delimiter="\t"):
                local[(r["sample"], r["strategy"])][(r["scaffold_id"], int(r["locus_index"]), r["flank_side"])] = r
        for k, v in local.items():
            if k not in seen:  # the first table listing a run is used
                seen[k] = p
                ref[k] = v
    return ref


def compare_flanks(new_rows: list[dict[str, Any]], ref: dict[tuple[str, int, str], dict[str, str]]) -> int:
    """Rows differing from the reference (missing on either side counts)."""
    fields = ("scaffold_bp", "arg_id", "all_arg_ids", "arg_strand", "arg_start", "arg_end", "flank_type", "flank_bp")
    bad = 0
    keys = set()
    for r in new_rows:
        k = (r["scaffold_id"], r["locus_index"], r["flank_side"])
        keys.add(k)
        o = ref.get(k)
        if o is None or any(str(r[f]) != o[f] for f in fields):
            bad += 1
    return bad + len(set(ref) - keys)


# ---------------------------------------------------------------- main


def primary_rows(matched: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Per sample, strategy and match_id: the cluster_match = 1 occurrence with the longest up + down flank."""
    by: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for r in matched:
        by[(r["sample"], r["strategy"], r["match_id"])].append(r)
    out = []
    for group in by.values():
        ok = [r for r in group if r["cluster_match"] == 1]
        if not ok:
            continue
        best = max(ok, key=lambda r: (r["upstream_bp"] + r["downstream_bp"], -r["occurrence"]))
        out.append({**best, "occurrences_cluster_match": len(ok)})
    return out


def seeds_of(runs: dict[tuple[str, str], tuple[str, Path]], sample: str, arm: str) -> list[tuple[str, str]] | None:
    """The seeds.fasta of the run's work dir, as cami_flank_lengths.main reads them."""
    found = runs.get((sample, arm))
    if found is None or not (found[1] / f"{sample}.run_manifest.json").is_file():
        return None
    m = json.loads((found[1] / f"{sample}.run_manifest.json").read_text())
    f = Path(m["work_dir"]) / "seeds.fasta"
    return read_fasta_records(f) if f.is_file() else None


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cami-root", type=Path, required=True)
    p.add_argument("--benches", required=True, help="comma-separated benchmark folders under --cami-root")
    p.add_argument("--strategies", required=True, help="comma-separated arms")
    p.add_argument("--seeds-from", required=True, help="arm whose seeds.fasta holds the sample's seeds")
    p.add_argument("--sample", action="append", help="default: every sample of the strategies")
    for x in ("--truth-root", "--panres-meta", "--out"):
        p.add_argument(x, type=Path, required=True)
    p.add_argument("--minimap2", required=True)
    p.add_argument("--reference-flanks", type=Path, action="append", default=[])
    p.add_argument("--threads", type=int, default=1)
    a = p.parse_args()
    outputs = ("paired_flanks", "paired_primary", "ambiguous_flanks", "unmatched_flanks", "validation")
    if any((a.out / f"{n}.tsv").exists() for n in outputs):
        sys.exit(f"error: {a.out} already holds a result")
    a.out.mkdir(parents=True, exist_ok=True)

    clusters = {
        r["PanGene"]: r["member_of_PanGeneCluster"] for r in csv.DictReader(a.panres_meta.open(), delimiter="\t")
    }
    runs = discover(a.cami_root, [b for b in a.benches.split(",") if b])
    strategies = [x for x in a.strategies.split(",") if x]
    missing = sorted(set(strategies) - {s for _, s in runs})
    if missing:
        sys.exit(f"error: no run of {', '.join(missing)} in {a.benches}")
    samples = a.sample or sorted({s for s, x in runs if x in strategies}, key=sample_key)
    ref = reference_flanks(a.reference_flanks)

    matched: list[dict[str, Any]] = []
    ambiguous: list[dict[str, Any]] = []
    unmatched: list[dict[str, Any]] = []
    checks: list[dict[str, Any]] = []
    for sample in samples:
        truth_dir = a.truth_root / sample
        loci = read_rows(truth_dir / "annotation" / "loci.tsv")
        loci_info = {r["locus"]: r for r in loci}
        genome_files = sorted((truth_dir / "genomes").iterdir())
        seqs = load_sequences(genome_files, {r["accession"] for r in loci})
        ctx_groups, gene_groups = context_groups(loci, seqs)
        del seqs
        loci_by_acc: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
        for r in loci:
            loci_by_acc[r["accession"]].append((int(r["start"]), int(r["end"]), r["locus"]))
        n_groups = len({g for g, n in ctx_groups.values() if n > 1})
        print(f"{sample}: {len(loci)} loci, {n_groups} context groups of copies", flush=True)
        seeds = seeds_of(runs, sample, a.seeds_from)
        index = build_index(a.minimap2, genome_files, a.out / f"{sample}.asm5.mmi", a.threads, "asm5")
        for strategy in strategies:
            bench, run = runs.get((sample, strategy), ("", None))
            v: dict[str, Any] = {"sample": sample, "strategy": strategy, "benchmark": bench}
            checks.append(v)
            if run is None:
                v.update(status="no_run", check="no_data")
                continue
            if seeds is None:
                v.update(status="no_seeds", check="no_data")
                continue
            fields, flank_rows = extract_run(sample, strategy, run, seeds, False, a.threads)
            v.update(
                status=fields["status"],
                total_flank_bp=fields.get("total_flank_bp", ""),
                mask_flank_bp=fields.get("mask_flank_bp", ""),
            )
            if fields["status"] not in ("ok", "ok_no_arg"):
                v["check"] = "no_data"
                continue
            args = assembled_args(flank_rows)
            alns_by_contig: dict[str, list[Aln]] = defaultdict(list)
            if args:
                for aln in parse_paf(
                    run_minimap2(a.minimap2, MINIMAP2_CONTIGS, index, run / f"{sample}.fasta", a.threads)
                ):
                    alns_by_contig[aln.contig].append(aln)
            counts = defaultdict(int)
            run_matched = []
            for x in args:
                m = match_arg(x, alns_by_contig.get(x.contig, []), loci_by_acc, ctx_groups)
                counts[m.status] += 1
                base = {
                    "sample": sample,
                    "strategy": strategy,
                    **x.flank_fields(),
                    "arg_cluster": clusters.get(x.arg_id, ""),
                }
                if m.status == "matched":
                    lid = m.loci[0]
                    lc = loci_info[lid]
                    gid, size = ctx_groups[lid]
                    ggid, gsize = gene_groups[lid]
                    run_matched.append(
                        {
                            **base,
                            "match_id": gid,
                            "match_type": "locus" if size == 1 else "context_group",
                            "group_size": size,
                            "tied_loci": ",".join(m.loci),
                            "tied_placements": m.placements,
                            "ref_locus": lid,
                            "ref_accession": lc["accession"],
                            "ref_start": lc["start"],
                            "ref_end": lc["end"],
                            "ref_strand": lc["strand"],
                            "ref_best_gene": lc["best_gene"],
                            "ref_cluster": lc["cluster"],
                            "ref_status": lc["status"],
                            "ref_coverage": lc["coverage"],
                            "ref_recoverable": lc["recoverable"],
                            "ref_target": lc["target"],
                            "gene_copy_group": ggid,
                            "gene_copies": gsize,
                            "cluster_match": int(bool(lc["cluster"]) and clusters.get(x.arg_id) == lc["cluster"]),
                            "aln_matches": m.best.matches if m.best else "",
                            "aln_identity": round(m.best.identity, 4) if m.best else "",
                        }
                    )
                elif m.status == "ambiguous":
                    ambiguous.append(
                        {
                            **base,
                            "tied_placements": m.placements,
                            "candidate_loci": ",".join(m.loci),
                            "candidate_groups": ",".join(m.groups),
                            "placements_without_locus": m.without_locus,
                            "aln_matches": m.best.matches if m.best else "",
                        }
                    )
                else:
                    iv = m.best_interval
                    unmatched.append(
                        {
                            **base,
                            "reason": m.status,
                            "best_target": m.best.target if m.best else "",
                            "best_target_start": iv[0] if iv else "",
                            "best_target_end": iv[1] if iv else "",
                            "aln_matches": m.best.matches if m.best else "",
                        }
                    )
            occ: dict[str, int] = defaultdict(int)
            for r in run_matched:
                occ[r["match_id"]] += 1
                r["occurrence"] = occ[r["match_id"]]
            for r in run_matched:
                r["occurrences_in_group"] = occ[r["match_id"]]
            matched.extend(run_matched)
            primary = primary_rows(run_matched)
            accounted = counts["matched"] + counts["ambiguous"] + counts["no_locus"] + counts["unplaced"]
            problems = []
            if accounted != len(args) or counts["matched"] != len(run_matched):
                problems.append("args_not_accounted")
            if v["total_flank_bp"] != v["mask_flank_bp"]:
                problems.append("rows_vs_mask")
            r_ref = ref.get((sample, strategy))
            if r_ref is None:
                problems.append("no_reference_flanks")
            else:
                v["ref_args"] = len(r_ref) // 2
                v["ref_flank_mismatches"] = compare_flanks(flank_rows, r_ref)
                if v["ref_flank_mismatches"]:
                    problems.append("reference_flanks")
            v.update(
                assembled_args=len(args),
                matched=counts["matched"],
                ambiguous=counts["ambiguous"],
                no_locus=counts["no_locus"],
                unplaced=counts["unplaced"],
                accounted=accounted,
                primary_rows=len(primary),
                cluster_mismatch=sum(r["cluster_match"] == 0 for r in run_matched),
                check="; ".join(problems) or "ok",
            )
            print(
                f"{sample} {strategy}: {len(args)} ARGs, matched {counts['matched']}, ambiguous {counts['ambiguous']}, "
                f"no_locus {counts['no_locus']}, unplaced {counts['unplaced']}; {v['check']}",
                flush=True,
            )
        (a.out / f"{sample}.asm5.mmi").unlink(missing_ok=True)

    write_tsv(a.out / "paired_flanks.tsv", MATCH_COLUMNS, matched)
    write_tsv(a.out / "paired_primary.tsv", PRIMARY_COLUMNS, primary_rows(matched))
    write_tsv(a.out / "ambiguous_flanks.tsv", AMBIGUOUS_COLUMNS, ambiguous)
    write_tsv(a.out / "unmatched_flanks.tsv", UNMATCHED_COLUMNS, unmatched)
    write_tsv(a.out / "validation.tsv", VALIDATION_COLUMNS, checks)
    bad = [v for v in checks if v["check"] != "ok"]
    print(
        f"{len(matched)} matched, {len(ambiguous)} ambiguous, {len(unmatched)} unmatched; "
        f"{len(bad)} of {len(checks)} sample/strategy pairs failed validation"
    )
    if bad:
        sys.exit(1)


if __name__ == "__main__":
    main()
