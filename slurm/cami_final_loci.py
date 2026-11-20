"""Per-locus flank of the final assembly only: one row per recoverable target ARG locus, sample and strategy.

The final_loci table of cami_evaluate.py without its read recruitment, intermediate assemblies and read
placement: each run's final <sample>.fasta is placed on the sample's genomes and scored with the same code
(load_truth, build_index, score_contigs, per_locus), the same CAMI truth and the same targets (the runs'
seeds and their PanRes clusters, D52). Every strategy of a sample must have been run with the same seeds,
so the loci and targets are identical across strategies.

Columns per row:
  max_diff                window threshold: differences allowed per 100 bp window (--max-diff; default 2,
                          D60; the original rule is 1); every value of the row is scored and assigned at
                          this threshold
  locus, status           the truth locus and its assignment (assigned / ambiguous: the CAMI annotation
                          could not tell the gene cluster apart from a runner-up)
  recovered               recovered (a final contig is credited with the locus) or unrecovered (all
                          flank values 0, contig empty)
  contig                  the credited contig (per_locus: the one with the most correct flank)
  correct_*, incorrect_*, unscored_*, end_*   the credited contig's two sides, as cami_evaluate.py
  instance_recovered      the gene itself recovered (refscore INSTANCE_COVERAGE / INSTANCE_IDENTITY)
  contigs_on_locus        final contigs the scorer placed on this locus
  tied_loci               other loci the credited contig's alignment tied with (equally good placements)
  shared_context, identical_copies, identical_copy_asvs, unique_*, gsa_*   the truth's copy and
                          shared-context labels: loci with identical copies or shared context cannot be
                          told apart by placement alone

Writes OUT/final_loci.tsv. Refuses to overwrite.

Usage: python cami_final_loci.py --bench runs/cami/bench_182133 --bench runs/cami/bench_toy_extra
       --arms A-scaffold,B3-graph-bandage --sample sample_0 [--sample ...] --truth-root runs/cami/truth
       --panres-meta PanGenes.tsv --minimap2 PATH --threads N [--max-diff 1,2,3,5] --out DIR
"""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from pathlib import Path
from typing import Any

from cami_evaluate import build_index, score_contigs_thresholds

from argextender.eval.cami import load_truth, rows
from argextender.eval.refscore import CAMI_MAX_DIFF, per_locus, variant_band


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bench", type=Path, action="append", required=True, help="benchmark folders holding ARM/SAMPLE")
    p.add_argument("--arms", required=True, help="comma-separated strategies")
    p.add_argument("--sample", action="append", required=True)
    for x in ("--truth-root", "--panres-meta", "--out"):
        p.add_argument(x, type=Path, required=True)
    p.add_argument("--minimap2", required=True)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument(
        "--max-diff",
        default=str(CAMI_MAX_DIFF),
        help="comma-separated window thresholds: differences allowed per 100 bp window (default 2, D60; the "
        "original rule is 1); one set of rows per threshold, each scored and assigned at that threshold",
    )
    a = p.parse_args()
    max_diffs = sorted({int(x) for x in a.max_diff.split(",") if x.strip()})
    if not max_diffs or min(max_diffs) < 0:
        sys.exit("error: --max-diff needs non-negative integers")
    if (a.out / "final_loci.tsv").exists():
        sys.exit(f"error: {a.out} already holds an evaluation")
    a.out.mkdir(parents=True, exist_ok=True)
    clusters = {
        r["PanGene"]: r["member_of_PanGeneCluster"] for r in csv.DictReader(a.panres_meta.open(), delimiter="\t")
    }
    arms = [x for x in a.arms.split(",") if x]
    out_rows: list[dict[str, Any]] = []
    for sample in a.sample:
        runs: dict[str, Path] = {}
        for arm in arms:
            found = [b / arm / sample for b in a.bench if (b / arm / sample / f"{sample}.run_manifest.json").is_file()]
            if len(found) != 1:
                sys.exit(f"error: {arm} {sample}: {len(found)} finished runs in the benchmark folders (need 1)")
            runs[arm] = found[0]
        # the seeds come from the runs themselves, and every strategy must share them (as cami_evaluate.py)
        seeds = {
            arm: tuple(json.loads((r / f"{sample}.run_manifest.json").read_text())["inputs"]["seeds"])
            for arm, r in runs.items()
        }
        if len(set(seeds.values())) > 1:
            sys.exit(
                f"error: {sample}: strategies run with different seeds: "
                + ", ".join(f"{k} {len(v)}" for k, v in seeds.items())
            )
        truth = load_truth(a.truth_root / sample, next(iter(seeds.values())), clusters)
        copies = {r["locus"]: r for r in rows(a.truth_root / sample / "annotation" / "loci.tsv")}
        index = build_index(a.minimap2, truth.genome_files, a.out / f"{sample}.asm5.mmi", a.threads, "asm5")
        for arm, run in runs.items():
            by_diff, _, _ = score_contigs_thresholds(
                run / f"{sample}.fasta", truth, a.minimap2, index, a.threads, max_diffs
            )
            for max_diff, chosen in by_diff.items():
                credited = per_locus(chosen)
                on_locus: dict[str, int] = {}
                for x in chosen:
                    on_locus[x.locus.id] = on_locus.get(x.locus.id, 0) + 1
                n = 0
                for lc in truth.loci:
                    if not (lc.target and lc.recoverable):
                        continue
                    x = credited.get(lc.id)
                    c = copies[lc.id]
                    out_rows.append(
                        {
                            "sample": sample,
                            "strategy": arm,
                            "max_diff": max_diff,
                            "run_dir": str(run),
                            "locus": lc.id,
                            "status": lc.status,
                            "recovered": "recovered" if x else "unrecovered",
                            "variant_band": variant_band(lc.seed_identity),
                            "seed_identity": lc.seed_identity,
                            "contig": x.contig if x else "",
                            "correct_up": x.up.correct if x else 0,
                            "correct_down": x.down.correct if x else 0,
                            "incorrect_up": x.up.incorrect if x else 0,
                            "incorrect_down": x.down.incorrect if x else 0,
                            "unscored_up": x.up.unscored if x else 0,
                            "unscored_down": x.down.unscored if x else 0,
                            "end_up": x.up.reason if x else "",
                            "end_down": x.down.reason if x else "",
                            "instance_recovered": int(bool(x and x.instance_recovered)),
                            "contigs_on_locus": on_locus.get(lc.id, 0),
                            "tied_loci": ",".join(x.tied) if x else "",
                            "shared_context": int(lc.shared_context),
                            "identical_copies": c.get("identical_copies", ""),
                            "identical_copy_asvs": c.get("identical_copy_asvs", ""),
                            "unique_up": lc.unique_up,
                            "unique_down": lc.unique_down,
                            "gsa_up": lc.gsa_up,
                            "gsa_down": lc.gsa_down,
                        }
                    )
                    n += 1
                print(f"{sample} {arm} max_diff {max_diff}: {n} target loci, {len(credited)} credited", flush=True)
        (a.out / f"{sample}.asm5.mmi").unlink(missing_ok=True)
    shutil.rmtree(a.out / "tmp", ignore_errors=True)
    cols = list(out_rows[0]) if out_rows else []
    with (a.out / "final_loci.tsv").open("w") as h:
        h.write("\t".join(cols) + "\n")
        for r in out_rows:
            h.write("\t".join("" if r[c] is None else str(r[c]) for c in cols) + "\n")
    print(f"{len(out_rows)} rows; table in {a.out / 'final_loci.tsv'}")


if __name__ == "__main__":
    main()
