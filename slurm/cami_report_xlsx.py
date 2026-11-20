"""CAMI strategy benchmark workbook (Excel) from the evaluation tables.

Reads the five Python arms' evaluations (runs/cami/evaluation_bench_182133_sample_<n>_bandage_b3 and
evaluation_bench_toy_extra_sample_<n>_no_c) and the Perl baseline's (evaluation_<bench>_sample_<n>_perl),
writes one workbook: Overview, By sample (every metric per sample and strategy as formulas over the raw
sheet, best per row highlighted, mean over samples), Metric definitions, Raw data. Also writes the raw table
as CSV beside it. Light: reads summary.tsv files only (run anywhere; needs openpyxl).

Usage: python3 slurm/cami_report_xlsx.py [--runs runs/cami] [--out runs/cami/reports/CAMI_strategy_benchmark.xlsx]
"""

from __future__ import annotations

import argparse
import csv
from datetime import date
from pathlib import Path

from openpyxl import Workbook
from openpyxl.formatting.rule import FormulaRule
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
from openpyxl.workbook.properties import CalcProperties

BENCHES = [("bench_182133", n, "_bandage_b3") for n in (0, 2, 3, 4, 6)] + [
    ("bench_toy_extra", n, "_no_c") for n in (12, 15, 18)
]
STRATEGIES = ["A-scaffold", "A-graph", "A-graph-bandage", "B3-graph", "B3-graph-bandage", "Perl-fixed15"]
RAW = {  # raw column -> summary.tsv column
    "primary_bp": "final_primary_metric_bp",
    "primary_bound_bp": "final_primary_metric_bound_bp",
    "unique_bp": "final_unique_context_primary_metric_bp",
    "unique_bound_bp": "final_unique_context_bound_bp",
    "shared_bp": "final_shared_context_primary_metric_bp",
    "shared_bound_bp": "final_shared_context_bound_bp",
    "targets_with_context": "final_targets_with_context",
    "recoverable_targets": "final_recoverable_targets",
    "flank_precision": "final_flank_precision",
    "incorrect_joins": "final_incorrect_joins",
    "contigs": "final_contigs",
    "contigs_without_target": "final_contigs_without_target",
    "read_precision_5kb": "cumulative_precision_5kb",
    "read_recall_rel_union": "cumulative_recall_5kb_relative_to_union_of_arms",
    "human_reads": "cumulative_human",
    "wall_seconds": "wall_seconds",
    "peak_rss_kb": "job_peak_rss_kb",
    "spades_calls": "spades_calls",
}
# id, label, better (1 higher, -1 lower, 0 none), numerator, denominator (column, number or None), format,
# meaning, calculation
METRICS = [
    (
        "primary_ratio",
        "Main metric: correct flank / max recoverable flank",
        1,
        "primary_bp",
        "primary_bound_bp",
        "0.000",
        "Share of the DNA next to the target genes (up to 5 kb per side) that could be rebuilt from the reads and "
        "that the strategy rebuilt correctly. The benchmark's primary metric.",
        "Sum over recoverable target genes of correct flank (each side capped at 5 kb) / sum of the read-covered "
        "flank (gold-standard assembly, each side capped at 5 kb).",
    ),
    (
        "primary_kb",
        "Correct flank recovered (kb)",
        1,
        "primary_bp",
        1000,
        "#,##0.0",
        "The main metric's numerator in kilobases: correct flank next to recoverable target genes.",
        "Sum of correct flank (each side capped at 5 kb) / 1000.",
    ),
    (
        "unique_ratio",
        "Main metric, targets with a unique context",
        1,
        "unique_bp",
        "unique_bound_bp",
        "0.000",
        "The main metric for target genes whose gene copy and 5 kb flanks occur only once in the sample.",
        "As the main metric, over targets without identical copies or shared flank segments.",
    ),
    (
        "shared_ratio",
        "Main metric, targets with a shared context",
        1,
        "shared_bp",
        "shared_bound_bp",
        "0.000",
        "The main metric for target genes with an identical copy elsewhere or a flank segment (>= 200 bp at >= 99%"
        " identity) that occurs elsewhere.",
        "As the main metric, over targets with identical copies or shared flank segments.",
    ),
    (
        "context_share",
        "Targets with >= 500 bp of context",
        1,
        "targets_with_context",
        "recoverable_targets",
        "0.000",
        "Share of recoverable target genes whose best contig has at least 500 bp of correct flank on one side.",
        "Targets with >= 500 bp correct on at least one side / recoverable targets.",
    ),
    (
        "flank_precision",
        "Flank precision",
        1,
        "flank_precision",
        None,
        "0.000",
        "Correct bases as a share of all scored bases in the flanks next to target genes on the final contigs.",
        "Correct flank bases / (correct + incorrect flank bases); unscored bases (after an N or past a draft "
        "genome end) left out.",
    ),
    (
        "incorrect_joins",
        "Incorrect joins",
        -1,
        "incorrect_joins",
        None,
        "#,##0",
        "Gene flanks (one per side of each target gene on a contig) with any incorrect stretch.",
        "Count of flank sides where the contig jumps to sequence from elsewhere or a 100 bp window has more than "
        "one difference.",
    ),
    (
        "contigs_without_target",
        "Contigs without a target",
        -1,
        "contigs_without_target",
        None,
        "#,##0",
        "Final contigs that contain no target gene.",
        "Final contigs not overlapping any target gene locus by >= 100 bp.",
    ),
    (
        "read_precision",
        "Read precision (within 5 kb of a target)",
        1,
        "read_precision_5kb",
        None,
        "0.000",
        "Share of all recruited reads that truly come from within 5 kb of a recoverable target gene. Not available"
        " for Perl.",
        "Recruited reads placed within 5 kb of a recoverable target / all reads recruited over the run.",
    ),
    (
        "read_recall",
        "Read recall (relative to all strategies)",
        1,
        "read_recall_rel_union",
        None,
        "0.000",
        "Share of the on-target reads found by any of the Python strategies that this strategy found. Not "
        "available for Perl.",
        "This strategy's reads within 5 kb of a target / union of such reads over the Python strategies "
        "scored together.",
    ),
    (
        "human_reads",
        "Human reads recruited",
        -1,
        "human_reads",
        None,
        "#,##0",
        "Reads from the human genome pulled in by recruitment. Not available for Perl.",
        "Recruited reads whose CAMI genome of origin is the human genome.",
    ),
    (
        "wall_h",
        "Wall time (hours)",
        -1,
        "wall_seconds",
        3600,
        "0.00",
        "Run time on the same 56-CPU node class with 8 CPUs.",
        "Run wall seconds / 3600.",
    ),
    (
        "peak_gb",
        "Peak memory (GB)",
        -1,
        "peak_rss_kb",
        1048576,
        "0.00",
        "Peak memory of the largest single process in the run (GNU time).",
        "Maximum resident set size (kB) / 1048576.",
    ),
    (
        "spades_calls",
        "SPAdes calls",
        0,
        "spades_calls",
        None,
        "0",
        "Number of SPAdes assemblies per run: A strategies and Perl every round, B3 every third round and the last.",
        "Count of SPAdes runs.",
    ),
]
FONT = "Arial"
F, FB = Font(name=FONT, size=10), Font(name=FONT, size=10, bold=True)
FH, FM = Font(name=FONT, size=14, bold=True), Font(name=FONT, size=9, italic=True, color="595959")
HEAD_FILL, BEST_FILL = PatternFill("solid", fgColor="DDE4EE"), PatternFill("solid", fgColor="C6EFCE")
THIN = Side(style="thin", color="A6A6A6")


def collect(runs: Path) -> list[dict[str, str]]:
    out = []
    for bench, n, label in BENCHES:
        tables = [runs / f"evaluation_{bench}_sample_{n}{label}" / "summary.tsv"]
        perl = runs / f"evaluation_{bench}_sample_{n}_perl" / "summary.tsv"
        if perl.is_file():
            tables.append(perl)
        for t in tables:
            for r in csv.DictReader(t.open(), delimiter="\t"):
                out.append(
                    {
                        "sample": f"sample_{n}",
                        "benchmark": bench,
                        "strategy": r["arm"],
                        **{k: r.get(v, "") for k, v in RAW.items()},
                    }
                )
    return out


def build(rows: list[dict[str, str]], out: Path) -> None:
    samples = sorted({r["sample"] for r in rows}, key=lambda s: int(s.split("_")[1]))
    perl_n = len({r["sample"] for r in rows if r["strategy"] == "Perl-fixed15"})
    wb = Workbook()
    wb.calculation = CalcProperties(fullCalcOnLoad=True)

    raw = wb.active
    raw.title = "Raw data"
    head = ["key", "sample", "benchmark", "strategy", *RAW]
    raw.append(head)
    for r in rows:
        raw.append(
            [
                f"{r['sample']}|{r['strategy']}",
                r["sample"],
                r["benchmark"],
                r["strategy"],
                *[None if r[c] == "" else float(r[c]) for c in RAW],
            ]
        )
    col_of = {name: get_column_letter(i + 1) for i, name in enumerate(head)}
    for cell in raw[1]:
        cell.font, cell.fill = FB, HEAD_FILL
        cell.alignment = Alignment(wrap_text=True, vertical="bottom")
    for row in raw.iter_rows(min_row=2):
        for cell in row:
            cell.font = F
    raw.freeze_panes = "E2"
    for i, name in enumerate(head, 1):
        raw.column_dimensions[get_column_letter(i)].width = 26 if name == "key" else max(11, min(22, len(name) + 2))
    raw.cell(
        row=raw.max_row + 2,
        column=1,
        value="Source: runs/cami/evaluation_*/summary.tsv (slurm/cami_evaluate.py; "
        "Perl: slurm/cami_evaluate_perl.py). Blank = not available.",
    ).font = FM

    bs = wb.create_sheet("By sample", 0)
    bs["A1"], bs["A1"].font = "CAMI strategy benchmark: scores by sample", FH
    bs["A2"] = (
        "Each block is one metric: one row per sample, one column per strategy, looked up from 'Raw data'. "
        "Green = best value in the row (where higher or lower is better). Mean is shown only when all "
        "samples have a value."
    )
    bs["A2"].font = FM
    bs.column_dimensions["A"].width = 14
    for j in range(len(STRATEGIES)):
        bs.column_dimensions[get_column_letter(j + 2)].width = 18
    note_col = len(STRATEGIES) + 2
    bs.column_dimensions[get_column_letter(note_col)].width = 60
    keys, first, last = "'Raw data'!$A:$A", "B", get_column_letter(len(STRATEGIES) + 1)
    r0 = 4
    for _mid, label, better, num, den, fmt, meaning, _calc in METRICS:
        bs.cell(row=r0, column=1, value=label).font = Font(name=FONT, size=11, bold=True)
        note = {1: "Higher is better.", -1: "Lower is better.", 0: "Information only."}[better]
        c = bs.cell(row=r0, column=note_col, value=f"{note} {meaning}")
        c.font, c.alignment = FM, Alignment(wrap_text=True, vertical="top")
        h = r0 + 1
        bs.cell(row=h, column=1, value="Sample")
        for j, s in enumerate(STRATEGIES):
            bs.cell(row=h, column=j + 2, value=s)
        for col in range(1, len(STRATEGIES) + 2):
            c = bs.cell(row=h, column=col)
            c.font, c.fill, c.border = FB, HEAD_FILL, Border(bottom=THIN)
            c.alignment = Alignment(horizontal="center" if col > 1 else "left")
        numc = f"'Raw data'!${col_of[num]}:${col_of[num]}"
        for i, sample in enumerate(samples):
            rr = h + 1 + i
            bs.cell(row=rr, column=1, value=sample).font = F
            for j in range(len(STRATEGIES)):
                cl = get_column_letter(j + 2)
                m = f'MATCH($A{rr}&"|"&{cl}${h},{keys},0)'
                v = f"INDEX({numc},{m})"
                if den is None:
                    expr = v
                elif isinstance(den, (int, float)):
                    expr = f"{v}/{den}"
                else:
                    expr = f"{v}/INDEX('Raw data'!${col_of[den]}:${col_of[den]},{m})"
                c = bs.cell(row=rr, column=j + 2, value=f'=IFERROR(IF({v}="","",{expr}),"")')
                c.font, c.number_format = F, fmt
        mr = h + 1 + len(samples)
        bs.cell(row=mr, column=1, value="Mean").font = FB
        bs.cell(row=mr, column=1).border = Border(top=THIN)
        for j in range(len(STRATEGIES)):
            cl = get_column_letter(j + 2)
            rng = f"{cl}{h + 1}:{cl}{mr - 1}"
            c = bs.cell(row=mr, column=j + 2, value=f'=IF(COUNT({rng})={len(samples)},AVERAGE({rng}),"")')
            c.font, c.number_format, c.border = FB, fmt, Border(top=THIN)
        if better:
            agg = "MAX" if better > 0 else "MIN"
            bs.conditional_formatting.add(
                f"{first}{h + 1}:{last}{mr}",
                FormulaRule(
                    formula=[f"AND(ISNUMBER({first}{h + 1}),{first}{h + 1}={agg}(${first}{h + 1}:${last}{h + 1}))"],
                    fill=BEST_FILL,
                    font=Font(name=FONT, bold=True),
                ),
            )
        r0 = mr + 3
    bs.freeze_panes = "B4"

    md = wb.create_sheet("Metric definitions", 1)
    md.append(["Metric", "Better", "What it means", "How it is calculated"])
    for _mid, label, better, _n, _d, _f, meaning, calc in METRICS:
        md.append([label, {1: "Higher", -1: "Lower", 0: "-"}[better], meaning, calc])
    md.append([])
    for line in [
        "Common basis",
        "Target gene: a resistance-gene locus in the true genomes whose PanRes cluster matches a gene "
        "ARGprofiler detected in the sample.",
        "Recoverable: an assigned (unambiguous) target gene in a genome with at least 5x coverage.",
        "Correct flank: contig bases next to a target gene that match the true genome, read outwards from the "
        "gene end along the "
        "minimap2 alignment in 100 bp windows (at most one difference per window); counting stops at the first "
        "failing window, a "
        "jump to other sequence, an N, the contig end or 5 kb.",
        "Each target gene is credited once, with the contig that gives it the most correct flank.",
        "Mean = plain average of the per-sample values (each sample weighs the same).",
    ]:
        md.append([line])
    for cell in md[1]:
        cell.font, cell.fill = FB, HEAD_FILL
    for row in md.iter_rows(min_row=2):
        for cell in row:
            cell.font, cell.alignment = F, Alignment(wrap_text=True, vertical="top")
    md.cell(row=len(METRICS) + 3, column=1).font = FB
    for col, w in zip("ABCD", (34, 9, 60, 70), strict=True):
        md.column_dimensions[col].width = w

    ov = wb.create_sheet("Overview", 0)
    perl_note = (
        f"Perl: all {perl_n} samples scored."
        if perl_n == len(samples)
        else f"Perl: {perl_n} of {len(samples)} samples scored so far; the others are blank."
    )
    lines = [
        ("CAMI strategy benchmark", FH),
        (
            f"Generated {date.today().isoformat()} from the CAMI evaluations of the ARGextender 2.0 project "
            "(slurm/cami_report_xlsx.py).",
            FM,
        ),
        ("", F),
        ("Data", FB),
        (
            "CAMI Toy Human Gut samples "
            + ", ".join(s.split("_")[1] for s in samples)
            + "; every strategy ran 15 rounds per sample, one run per sample.",
            F,
        ),
        ("All strategies are scored against the same target genes per sample.", F),
        ("", F),
        ("Strategies", FB),
        (
            "A-scaffold: Python reproduction of the original algorithm (assemble every round; selected scaffolds "
            "are the next targets).",
            F,
        ),
        (
            "A-graph: assemble every round; SPAdes strain-graph segments around the genes are the next targets "
            "(KMA anchors).",
            F,
        ),
        ("A-graph-bandage: as A-graph, graph anchors chosen with Bandage (identity >= 90%, alignment >= 100 bp).", F),
        (
            "B3-graph / B3-graph-bandage: as the graph strategies, but assembling only every third round and the last.",
            F,
        ),
        (
            "Perl-fixed15: the pipeline's original targetAsm.pl (KMA 1.4.9, SPAdes 3.15.5, whole PanRes as targets)"
            " with the "
            "stop rule removed so it runs exactly 15 rounds.",
            F,
        ),
        ("", F),
        ("Notes", FB),
        ("Strategy C is not included: its runs are still in progress.", F),
        (
            perl_note + " Only Perl's final contigs can be scored (the script deletes its per-round reads),"
            " so its read metrics are blank.",
            F,
        ),
        (
            "Perl used KMA 1.4.9 and 1.7 GB of memory (the Python strategies KMA 1.6.18 and 32 GB), so timing "
            "differences mix "
            "algorithm, KMA version and file caching.",
            F,
        ),
        (
            "Read recall is relative to the reads found by the Python strategies together, not to every relevant "
            "read in the sample.",
            F,
        ),
        ("", F),
        ("Sheets", FB),
        ("By sample: every metric per sample and strategy, best value per row in green, mean over samples.", F),
        ("Metric definitions: what each metric means and how it is calculated.", F),
        ("Raw data: the evaluation numbers the other sheets look up (one row per sample and strategy).", F),
    ]
    for i, (text, font) in enumerate(lines, 1):
        c = ov.cell(row=i, column=1, value=text)
        c.font, c.alignment = font, Alignment(wrap_text=True, vertical="top")
    ov.column_dimensions["A"].width = 130
    out.parent.mkdir(parents=True, exist_ok=True)
    wb.save(out)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--runs", type=Path, default=Path("runs/cami"))
    p.add_argument("--out", type=Path, default=Path("runs/cami/reports/CAMI_strategy_benchmark.xlsx"))
    a = p.parse_args()
    rows = collect(a.runs)
    build(rows, a.out)
    with a.out.with_suffix(".csv").open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=["sample", "benchmark", "strategy", *RAW])
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} sample x strategy rows; wrote {a.out} and {a.out.with_suffix('.csv')}")


if __name__ == "__main__":
    main()
