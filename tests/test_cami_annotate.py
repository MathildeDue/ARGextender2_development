"""ARG locus annotation from minimap2 PAF (evaluation spec §3.6): unit tests, and an end-to-end check
with the pinned minimap2 on generated fixtures with known ARG instances (skipped if minimap2 is absent)."""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest
from suite import DB_M2, make_scenario

from argextender.eval.annotate import MINIMAP2_ANNOTATE, build_loci, parse_paf
from argextender.eval.legacy_score import read_clusters
from argextender.eval.truth import load_truth

MINIMAP2 = Path("/hpc/projects/2026/unseenbio/ARGprofiler2-envs/argextender-eval/bin/minimap2")
CLUSTERS = Path(__file__).parent / "fixtures" / "data" / "panres2_filtered_subset_m2_clusters.tsv"


def paf(gene: str, glen: int, q0: int, q1: int, seq: str, t0: int, t1: int, matches: int, block: int) -> str:
    return "\t".join(map(str, [gene, glen, q0, q1, "+", seq, 100_000, t0, t1, matches, block, 60]))


def test_merging_assignment_and_ambiguity() -> None:
    clusters = {"g1": "c1", "g2": "c2", "g3": "c1", "g4": "c4"}
    hits = parse_paf(
        [
            paf("g1", 1000, 0, 1000, "s", 999, 1999, 995, 1000),  # 99.5%, full: best
            paf("g3", 1000, 0, 1000, "s", 999, 1999, 950, 1000),  # same cluster, lower
            paf("g2", 1000, 0, 1000, "s", 1009, 1999, 900, 990),  # other cluster, far below
            paf("g1", 1000, 0, 1000, "s", 9999, 10999, 900, 1000),  # second locus: 90.0%
            paf("g2", 1000, 0, 1000, "s", 9999, 10999, 896, 1000),  # 89.6%: within 1 pp of the best
            paf("g4", 1000, 0, 400, "s", 49_999, 50_399, 400, 400),  # a fragment
        ]
    )
    loci = build_loci(hits, clusters)
    # PAF ends are 0-based half-open: 1-based inclusive ends are the same numbers
    assert [(lc.start, lc.end) for lc in loci] == [(1000, 1999), (10000, 10999), (50000, 50399)]
    a, b, c = loci
    assert a.status == "assigned" and a.best is not None and a.best.gene == "g1" and a.cluster == "c1"
    assert a.runner_up_cluster == "c2"
    assert b.status == "ambiguous" and "c1" in b.reason and "c2" in b.reason
    assert c.status == "unassigned" and "gene coverage 0.4000" in c.reason


def test_divergent_homolog_is_not_assigned() -> None:
    loci = build_loci(parse_paf([paf("g1", 1000, 0, 1000, "s", 0, 1000, 880, 1000)]), {"g1": "c1"})
    assert loci[0].status == "unassigned" and "identity 0.8800" in loci[0].reason


@pytest.mark.skipif(not MINIMAP2.is_file(), reason="pinned minimap2 (argextender-eval) not installed")
@pytest.mark.parametrize(
    "scenario", ["F1_single_context", "F3_two_contexts", "F4_near_identical_alleles", "F6_homologs_and_paralogs"]
)
def test_minimap2_annotation_recovers_known_instances(tmp_path: Path, scenario: str) -> None:
    d = make_scenario(scenario, tmp_path)
    out = subprocess.run(
        [str(MINIMAP2), *MINIMAP2_ANNOTATE, str(d / "reference.fasta"), str(DB_M2)],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    loci = build_loci(parse_paf(out.splitlines()), read_clusters(CLUSTERS))
    truth = load_truth(d)
    for inst in truth.instances:
        match = [lc for lc in loci if lc.sequence == inst.replicon and lc.start == inst.start and lc.end == inst.end]
        assert len(match) == 1, f"{inst.id}: no locus at its exact coordinates"
        lc = match[0]
        assert lc.best is not None and lc.best.strand == inst.strand
        if inst.in_database:
            assert lc.status in ("assigned", "ambiguous") and lc.cluster == inst.gene_cluster, inst.id
        else:  # a non-database homolog: never assigned to the cluster of the gene it resembles
            assert lc.status == "unassigned" or lc.cluster != inst.gene_cluster, inst.id


# --- the CAMI annotation script on fixture-shaped truth directories -----------------------------


def truth_dir(scenario: str, root: Path) -> Path:
    """A directory in the layout cami_truth_prepare.py writes, from a generated fixture."""
    from argextender.eval.truth import read_fasta

    d = make_scenario(scenario, root / "fx")
    t = root / "truth"
    (t / "genomes").mkdir(parents=True)
    (t / "genomes" / "genome_a.fna").write_text((d / "reference.fasta").read_text())
    seqs = read_fasta(d / "reference.fasta")
    reps = {r.split("\t")[0]: r.split("\t") for r in (d / "replicons.tsv").read_text().splitlines()[1:]}
    (t / "sequences.tsv").write_text(
        "accession\tgenome_file\tasv\tlength\tgsa_bp\n"
        + "".join(f"{k}\tgenome_a.fna\tASV1.0\t{len(v)}\t{len(v)}\n" for k, v in seqs.items())
    )
    cov = min(float(r[3]) for r in reps.values())
    (t / "genome_map.tsv").write_text(
        "asv\tgenome_file\tcoverage\tsequences\tgenome_bp\tgsa_contigs\tgsa_bp\tgsa_fraction\n"
        f"ASV1.0\tgenome_a.fna\t{cov}\t{len(seqs)}\t0\t0\t0\t1\n"
    )
    (t / "gsa_intervals.tsv").write_text(
        "gsa_contig\tasv\taccession\tstart\tend\tlength\tmatches_genome\n"
        + "".join(f"{k}_from_1_to_{len(v)}\tASV1.0\t{k}\t1\t{len(v)}\t{len(v)}\t1\n" for k, v in seqs.items())
    )
    meta = root / "meta.tsv"
    meta.write_text(
        "PanGene\tmember_of_PanGeneCluster\n" + "".join(f"{g}\t{c}\n" for g, c in read_clusters(CLUSTERS).items())
    )
    mapstat = root / "x.mapstat.filtered"
    mapstat.write_text("## method\tKMA\n# refSequence\treadCount\npan_27\t10\n")
    return t


def run_annotate(t: Path, root: Path) -> list[dict[str, str]]:
    import csv
    import sys

    script = Path(__file__).resolve().parents[1] / "slurm" / "cami_truth_annotate.py"
    args = ["--truth", str(t), "--panres", str(DB_M2), "--panres-meta", str(root / "meta.tsv")]
    args += ["--mapstat", str(root / "x.mapstat.filtered"), "--minimap2", str(MINIMAP2), "--threads", "1"]
    subprocess.run([sys.executable, str(script), *args], check=True, capture_output=True, text=True)
    return list(csv.DictReader((t / "annotation" / "loci.tsv").open(), delimiter="\t"))


@pytest.mark.skipif(not MINIMAP2.is_file(), reason="pinned minimap2 (argextender-eval) not installed")
def test_annotation_script_labels_targets_and_homologs(tmp_path: Path) -> None:
    loci = run_annotate(truth_dir("F6_homologs_and_paralogs", tmp_path), tmp_path)
    by_place = {(r["accession"], r["start"], r["end"]): r for r in loci}
    arg = by_place[("chr1", "20001", "20876")]
    assert arg["status"] == "assigned" and arg["target"] == "1" and arg["recoverable"] == "1"
    assert arg["in_gsa"] == "1" and int(arg["gsa_up_bp"]) == 20_000
    homolog = by_place[("chr2", "20001", "20876")]
    assert homolog["status"] == "unassigned" and homolog["target"] == "0" and "identity 0.8995" in homolog["reason"]
    # the 90% paralogous flank is not >= 99% identical: not a shared context
    assert arg["shared_up"] == "" and arg["shared_down"] == ""
    assert arg["unique_up_bp"] == arg["unique_down_bp"] == "5000"


@pytest.mark.skipif(not MINIMAP2.is_file(), reason="pinned minimap2 (argextender-eval) not installed")
def test_annotation_script_labels_a_repeat_flanked_context(tmp_path: Path) -> None:
    t = truth_dir("F2_is_flanked_plasmid", tmp_path)
    loci = run_annotate(t, tmp_path)
    arg = next(r for r in loci if r["target"] == "1")
    # 300 bp after the ARG the plasmid's IS element begins, which also lies on the chromosome (and twice on
    # the plasmid): the downstream flank is unique for 300 bp, and the copies are labelled
    assert arg["strand"] == "+" and arg["unique_down_bp"] == "300", arg
    assert "chr1:25001-26300" in arg["shared_down"].replace("ASV1.0:", ""), arg
    seeds = (t / "annotation" / "seeds.tsv").read_text().splitlines()
    assert seeds[1].split("\t")[:3] == ["pan_27", "pan_cl2493", "1"]
