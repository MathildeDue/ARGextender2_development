"""Score a Perl ARGextender run's final contigs on a CAMI sample, like cami_evaluate.py scores the arms.

The Perl script deletes its per-round intermediates, so only the final selected scaffolds (<sample>.fasta)
can be scored: the assembly metrics of cami_evaluate.py's summary (final_*: correct / incorrect flank,
joins, credited loci, instance and context recovery, variant bands, contigs without a target) plus
resources. Read-recruitment metrics (precision, recall, human reads) are not available.

The targets are those of the benchmark's Python arms: the seeds are taken from a reference arm's run
manifest of the same sample (default A-scaffold; every arm shares them) and the target loci recomputed
from their PanRes clusters (D52), so the Perl run is scored against exactly the same loci; the Perl run
itself recruits against the whole PanRes, as the pipeline calls it.

Writes OUT/{summary,final_loci,final_contigs}.tsv with the same columns as cami_evaluate.py (absent
columns are left out). Refuses to overwrite an evaluation.

Usage: python cami_evaluate_perl.py --run runs/cami/BENCH/Perl-fixed15/sample_4 --seeds-from
       runs/cami/BENCH/A-scaffold/sample_4 --truth runs/cami/truth/sample_4 --panres-meta PanGenes.tsv
       --minimap2 PATH --threads N --out DIR [--rounds 15]
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any

from cami_evaluate import build_index, score_contigs

from argextender.eval.cami import load_truth
from argextender.eval.refscore import per_locus, summary, variant_band


def write_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w") as h:
        h.write("\t".join(cols) + "\n")
        for r in rows:
            h.write("\t".join("" if r.get(c) is None else str(r.get(c, "")) for c in cols) + "\n")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--run", type=Path, required=True, help="the Perl run directory (holds <sample>.*)")
    p.add_argument("--seeds-from", type=Path, required=True, help="a Python arm's run directory, same sample")
    p.add_argument("--truth", type=Path, required=True)
    p.add_argument("--panres-meta", type=Path, required=True)
    p.add_argument("--minimap2", required=True)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--rounds", type=int, default=15, help="recruitment/assembly rounds the run must complete")
    p.add_argument("--arm", default="Perl-fixed15")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if (a.out / "summary.tsv").exists():
        sys.exit(f"error: {a.out} already holds an evaluation")
    a.out.mkdir(parents=True, exist_ok=True)
    sample = a.run.name
    prefix = a.run / sample
    m = json.loads(Path(f"{prefix}.run_manifest.json").read_text())
    ref = json.loads((a.seeds_from / f"{a.seeds_from.name}.run_manifest.json").read_text())
    if a.seeds_from.name != sample:
        sys.exit(f"error: --seeds-from is {a.seeds_from.name}, the run is {sample}")
    seeds = tuple(ref["inputs"]["seeds"])
    clusters = {
        r["PanGene"]: r["member_of_PanGeneCluster"] for r in csv.DictReader(a.panres_meta.open(), delimiter="\t")
    }
    truth = load_truth(a.truth, seeds, clusters)

    log = Path(m["log"]).read_text()
    spades = sum(1 for line in log.splitlines() if line.startswith("Running cmd:") and "spades.py" in line)
    kma = sum(1 for line in log.splitlines() if line.startswith("Running cmd:\tkma "))
    problems = []
    if m["exit_code"] != 0:
        problems.append(f"exit code {m['exit_code']}")
    status = f"completed ({a.rounds} rounds)" if spades == a.rounds else f"INCOMPLETE: {spades} of {a.rounds} rounds"
    if spades != a.rounds:
        problems.append(status)

    index = build_index(a.minimap2, truth.genome_files, a.out / "genomes.asm5.mmi", a.threads, "asm5")
    chosen, off, contigs = score_contigs(Path(f"{prefix}.fasta"), truth, a.minimap2, index, a.threads)
    final = summary(chosen, off, contigs, truth.loci)
    job_time = a.run / "time.txt"
    job_rss = next(
        (int(x.split()[-1]) for x in job_time.read_text().splitlines() if "Maximum resident set size" in x), ""
    )
    row = {
        "arm": a.arm,
        "status": status,
        "recruitment_rounds": spades,
        "assembly_rounds": ",".join(str(i) for i in range(1, spades + 1)),
        "stopped_by": "fixed rounds (legacy iter)",
        "graph_anchor_rule": "",
        "script": m["script"]["name"],
        "script_sha256": m["script"]["sha256"],
        "kma_version": m["tools"]["kma"]["version"],
        "spades_version": m["tools"]["spades.py"]["version"],
        "target_db_sequences": sum(1 for line in open(m["inputs"]["db"]["path"]) if line.startswith(">")),
        "seeds_for_targets": len(seeds),
        **{f"final_{k}": v for k, v in final.items()},
        "read_metrics": "not available (the Perl script deletes its per-round reads)",
        "wall_seconds": m["resources"]["wall_seconds"],
        "peak_rss_kb_children": m["resources"].get("peak_rss_kb", ""),
        "job_peak_rss_kb": job_rss,
        "cpu_seconds": m["resources"].get("cpu_seconds", ""),
        "kma_calls": kma,
        "spades_calls": spades,
        "disk_bytes_run": sum(f.stat().st_size for f in a.run.rglob("*") if f.is_file()),
    }
    credited = per_locus(chosen)
    loci_rows = []
    for lc in truth.loci:
        if lc.target and lc.recoverable:
            x = credited.get(lc.id)
            loci_rows.append(
                {
                    "arm": a.arm,
                    "locus": lc.id,
                    "status": lc.status,
                    "variant_band": variant_band(lc.seed_identity),
                    "seed_identity": lc.seed_identity,
                    "contig": x.contig if x else "",
                    "correct_up": x.up.correct if x else 0,
                    "correct_down": x.down.correct if x else 0,
                    "incorrect_up": x.up.incorrect if x else 0,
                    "incorrect_down": x.down.incorrect if x else 0,
                    "end_up": x.up.reason if x else "",
                    "end_down": x.down.reason if x else "",
                    "unique_up": lc.unique_up,
                    "unique_down": lc.unique_down,
                    "gsa_up": lc.gsa_up,
                    "gsa_down": lc.gsa_down,
                    "instance_recovered": int(bool(x and x.instance_recovered)),
                }
            )
    contig_rows = [
        {
            "arm": a.arm,
            "contig": x.contig,
            "locus": x.locus.id,
            "target": x.aln.target,
            "correct_up": x.up.correct,
            "incorrect_up": x.up.incorrect,
            "unscored_up": x.up.unscored,
            "end_up": x.up.reason,
            "correct_down": x.down.correct,
            "incorrect_down": x.down.incorrect,
            "unscored_down": x.down.unscored,
            "end_down": x.down.reason,
            "tied_loci": ",".join(x.tied),
        }
        for x in chosen
    ]
    write_tsv(a.out / "summary.tsv", [row])
    write_tsv(a.out / "final_loci.tsv", loci_rows)
    write_tsv(a.out / "final_contigs.tsv", contig_rows)
    for x in problems:
        print("PROBLEM:", x)
    print(f"{a.arm} {sample}: {len(contigs)} contigs scored; {len(problems)} problem(s); tables in {a.out}")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
