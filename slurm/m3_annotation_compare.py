"""Check that complete-PanRes annotation (--mapstat-filtered mode, D34) changes only the annotation files.

Compares two Python runs with the same seeds: one with `--targets SEEDS`
(Perl-equivalent selection and annotation) and one with `--mapstat-filtered`
+ `--panres` (final contigs annotated against complete PanRes). Every round
(recruited reads, KMA mapstat, targets, SPAdes scaffolds and graph, selected
contigs, selection .frag files), the stopping round, `.fasta`, `.gfa`,
`arg_hits.tsv` and the read history must be identical; `.frag.gz` and
`.frag_raw.gz` may differ. Reports the references each mode's `.frag.gz`
annotates. Exits 1 if anything other than the annotation files differs.

Usage: python m3_annotation_compare.py --targets-run PREFIX --panres-run PREFIX --report REPORT.json
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

from argextender.legacy.compare import comparable_content

ROUND_FILES = (
    "recruited_reads.txt",
    "recruit.mapstat",
    "target.fasta",
    "spades/scaffolds.fasta",
    "spades/assembly_graph_with_scaffolds.gfa",
    "selected.fasta",
    "select.kma.frag.gz",
    "select.kma.frag_raw.gz",
)
SAME_OUTPUTS = (".fasta", ".gfa", ".arg_hits.tsv", ".reads_history.tsv.gz")
ANNOTATION_OUTPUTS = (".frag.gz", ".frag_raw.gz")


def same(a: Path, b: Path) -> bool:
    if not a.is_file() or not b.is_file():
        return a.is_file() == b.is_file()
    return comparable_content(a) == comparable_content(b)


def templates(frag: Path) -> list[str]:
    names = set()
    with gzip.open(frag, "rt") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 7:
                names.add(fields[5].split()[0])
    return sorted(names)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--targets-run", type=Path, required=True)
    parser.add_argument("--panres-run", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()

    a_rounds = sorted(Path(f"{args.targets_run}.argx_work").glob("round_*"))
    b_rounds = sorted(Path(f"{args.panres_run}.argx_work").glob("round_*"))
    problems = []
    if len(a_rounds) != len(b_rounds):
        problems.append(f"rounds: {len(a_rounds)} vs {len(b_rounds)}")
    for ra, rb in zip(a_rounds, b_rounds, strict=False):
        diff = [f for f in ROUND_FILES if not same(ra / f, rb / f)]
        if diff:
            problems.append(f"{ra.name}: {', '.join(diff)}")
    ma = json.loads(Path(f"{args.targets_run}.run_manifest.json").read_text())
    mb = json.loads(Path(f"{args.panres_run}.run_manifest.json").read_text())
    for key in ("rounds", "stopped_by", "outputs_from_round"):
        if ma[key] != mb[key]:
            problems.append(f"{key}: {ma[key]} vs {mb[key]}")
    problems += [
        f"output {s}" for s in SAME_OUTPUTS if not same(Path(f"{args.targets_run}{s}"), Path(f"{args.panres_run}{s}"))
    ]
    changed = [s for s in ANNOTATION_OUTPUTS if not same(Path(f"{args.targets_run}{s}"), Path(f"{args.panres_run}{s}"))]
    report = {
        "only_annotation_differs": not problems,
        "problems": problems,
        "rounds": len(a_rounds),
        "stopped_by": mb["stopped_by"],
        "annotation_files_changed": changed,
        "targets_mode_frag_references": templates(Path(f"{args.targets_run}.frag.gz")),
        "panres_mode_frag_references": templates(Path(f"{args.panres_run}.frag.gz")),
        "panres_mode_annotation_db": mb.get("frag_annotation"),
        "seeds": mb["inputs"].get("seeds"),
    }
    args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(f"rounds {len(a_rounds)}, stopped by {mb['stopped_by']}; annotation files changed: {changed or 'none'}")
    print(
        f".frag references: --targets {report['targets_mode_frag_references']}; "
        f"--mapstat-filtered {report['panres_mode_frag_references']}"
    )
    print(
        "ANNOTATION CHECK:", "only the annotation files differ" if not problems else "DIFFERENT: " + "; ".join(problems)
    )
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
