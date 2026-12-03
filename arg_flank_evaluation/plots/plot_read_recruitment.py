from pathlib import Path

import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# ==========================================
# CONFIGURATION
# ==========================================

SCRIPT_DIR = Path(__file__).resolve().parent

REPO_ROOT = SCRIPT_DIR.parent.parent

ROOT = REPO_ROOT / "results" / "assemblies"

OUTPUT = SCRIPT_DIR / "figures" / "recruitment_methods"

SAMPLES = [0, 2, 3, 4, 6, 12, 15, 18]

STRATEGIES = [
    "A-scaffold_mapping-k25",
    "A-scaffold_align",
    "A-graph-bandage_mapping-k25",
    "A-graph-bandage_align",
    "B3-graph-bandage_mapping-k25",
    "B3-graph-bandage_align",
    "C_mapping-k25",
    "C_align",
]

COLORS = {
    "A-scaffold_mapping-k25": "#A3BAD5",
    "A-scaffold_align": "#4F7094",

    "A-graph-bandage_mapping-k25": "#83C8BF",
    "A-graph-bandage_align": "#278F84",

    "B3-graph-bandage_mapping-k25": "#E6A4C9",
    "B3-graph-bandage_align": "#B85A91",

    "C_mapping-k25": "#F2D77E",
    "C_align": "#C49B36",
}

LABELS = {
    "A-scaffold_mapping-k25":
        "A scaffold (mapping)",

    "A-scaffold_align":
        "A scaffold (mapping + alignment)",

    "A-graph-bandage_mapping-k25":
        "A graph (mapping)",

    "A-graph-bandage_align":
        "A graph (mapping + alignment)",

    "B3-graph-bandage_mapping-k25":
        "B3 graph (mapping)",

    "B3-graph-bandage_align":
        "B3 graph (mapping + alignment)",

    "C_mapping-k25":
        "C (mapping)",

    "C_align":
        "C (mapping + alignment)",
}

EXPECTED_MISSING = {
    ("C_align", 3),
    ("C_align", 4),
    ("C_align", 6),
}

OUTPUT.mkdir(parents=True, exist_ok=True)

# ==========================================
# LOAD PER-ROUND DATA
# ==========================================

round_frames = []
summary_rows = []

REQUIRED_COLUMNS = [
    "round",
    "direct",
    "new_direct",
    "rescued",
    "new_rescued",
    "active_pool",
    "history_total",
    "assembled",
    "seconds",
]

for strategy in STRATEGIES:

    for sample in SAMPLES:

        sample_name = f"sample_{sample}"

        path = (
            ROOT
            / strategy
            / sample_name
            / f"{sample_name}.rounds.tsv"
        )

        if not path.is_file():

            if (strategy, sample) in EXPECTED_MISSING:

                print(
                    f"Expected missing run: "
                    f"{strategy}, {sample_name}"
                )

                continue

            raise FileNotFoundError(path)

        df = pd.read_csv(path, sep="\t")

        if df.empty:
            raise ValueError(f"Empty file: {path}")

        missing_columns = (
            set(REQUIRED_COLUMNS) - set(df.columns)
        )

        if missing_columns:
            raise ValueError(
                f"Missing columns in {path}: "
                f"{missing_columns}"
            )

        for col in REQUIRED_COLUMNS:

            df[col] = pd.to_numeric(
                df[col],
                errors="raise"
            )

            if not np.isfinite(df[col]).all():
                raise ValueError(
                    f"Invalid values in {path}: {col}"
                )

            if (df[col] < 0).any():
                raise ValueError(
                    f"Negative values in {path}: {col}"
                )

        df = df.sort_values("round").copy()

        if df["round"].duplicated().any():
            raise ValueError(
                f"Duplicated rounds in {path}"
            )

        if not df["assembled"].isin([0, 1]).all():
            raise ValueError(
                f"Unexpected assembled values in {path}"
            )

        if (df["history_total"].diff().dropna() < 0).any():
            raise ValueError(
                f"Decreasing history_total in {path}"
            )

        df["sample"] = sample
        df["strategy"] = strategy

        df["cumulative_assembly_reads"] = (
            df["active_pool"]
            .where(df["assembled"] == 1, 0)
            .cumsum()
        )

        assembled = df[
            df["assembled"] == 1
        ]

        if assembled.empty:
            print(f"WARNING: No assembled rounds in {path}")

        round_frames.append(df)

        stopped_by = ""

        if "stopped_by" in df.columns:

            reasons = (
                df["stopped_by"]
                .dropna()
                .astype(str)
                .str.strip()
            )

            reasons = reasons[reasons != ""]

            if not reasons.empty:
                stopped_by = reasons.iloc[-1]

        summary_rows.append({

            "sample": sample,

            "strategy": strategy,

            # Total distinct reads recruited
            # across all recorded rounds.
            "distinct_reads":
                df["history_total"].iloc[-1],

            # Repeated recruitment is counted.
            "cumulative_direct_reads":
                df["direct"].sum(),

            "new_direct_reads":
                df["new_direct"].sum(),

            "new_rescued_reads":
                df["new_rescued"].sum(),

            # Repeated assembly is counted.
            "cumulative_assembly_reads":
                assembled["active_pool"].sum(),

            "max_active_pool":
                assembled["active_pool"].max(),

            "mean_active_pool":
                assembled["active_pool"].mean(),

            "final_active_pool":
                assembled["active_pool"].iloc[-1]
                if not assembled.empty else np.nan,

            "recruitment_rounds":
                len(df),

            "assembly_iterations":
                len(assembled),

            "recorded_round_time_min":
                df["seconds"].sum() / 60,

            "termination_reason":
                stopped_by,

            "source_file":
                str(path.relative_to(REPO_ROOT)),
        })

round_data = pd.concat(
    round_frames,
    ignore_index=True
)

summary = pd.DataFrame(summary_rows)

# ==========================================
# CHECK AVAILABLE RUNS
# ==========================================

print("\n=== Available runs ===")

availability = pd.crosstab(
    summary["sample"],
    summary["strategy"]
).reindex(
    index=SAMPLES,
    columns=STRATEGIES,
    fill_value=0
)

print(availability.to_string())

print(f"\nTotal available runs: {len(summary)}")

# ==========================================
# PLOT SETTINGS
# ==========================================

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.labelsize": 12,
    "xtick.labelsize": 11,
    "ytick.labelsize": 10,
    "legend.fontsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

x = np.arange(len(SAMPLES))


def save_figure(fig, filename):

    fig.savefig(
        OUTPUT / f"{filename}.png",
        dpi=300,
        bbox_inches="tight"
    )

    fig.savefig(
        OUTPUT / f"{filename}.pdf",
        bbox_inches="tight"
    )

    plt.close(fig)

    print(f"Saved: {filename}")

SUBTITLE = "Mapping vs. mapping followed by alignment"

# ==========================================
# GROUPED BAR PLOTS
# ==========================================

METRICS = {

    "distinct_reads": (
        "Total distinct recruited reads",
        "Distinct recruited reads (millions)",
        "distinct_recruited_reads",
        1e-6
    ),

    "cumulative_direct_reads": (
        "Cumulative direct read recruitment",
        "Direct recruitment events (millions)",
        "cumulative_direct_reads",
        1e-6
    ),

    "cumulative_assembly_reads": (
        "Cumulative assembly workload",
        "Reads passed to assembly (millions)",
        "cumulative_assembly_reads",
        1e-6
    ),

    "max_active_pool": (
        "Maximum assembly read pool",
        "Maximum active pool (million reads)",
        "max_active_pool",
        1e-6
    ),

    "mean_active_pool": (
        "Mean assembly read pool",
        "Mean active pool (million reads)",
        "mean_active_pool",
        1e-6
    ),

    "assembly_iterations": (
        "Number of assembly iterations",
        "Assembly iterations",
        "assembly_iterations",
        1
    ),

    "recorded_round_time_min": (
        "Runtime across extension rounds",
        "Recorded round time (min)",
        "recorded_round_time",
        1
    ),
}

width = 0.095

for metric, config in METRICS.items():

    title, ylabel, filename, factor = config

    fig, ax = plt.subplots(figsize=(12, 5))

    fig.suptitle(
        title,
        fontsize=16,
        y=0.98
    )

    fig.text(
        0.5,
        0.91,
        SUBTITLE,
        ha="center",
        va="center",
        fontsize=12,
        color="#555555"
    )

    pivot = summary.pivot(
        index="sample",
        columns="strategy",
        values=metric
    ).reindex(
        index=SAMPLES,
        columns=STRATEGIES
    )

    for i, strategy in enumerate(STRATEGIES):

        offset = (
            i - (len(STRATEGIES) - 1) / 2
        ) * width

        ax.bar(
            x + offset,
            pivot[strategy] * factor,
            width=width,
            label=LABELS[strategy],
            color=COLORS[strategy],
            edgecolor="white",
            linewidth=0.4,
            zorder=3
        )

    ax.set_xticks(x)
    ax.set_xticklabels(SAMPLES)

    ax.set_xlabel("CAMI sample")
    ax.set_ylabel(ylabel)

    ax.set_ylim(bottom=0)

    ax.set_xlim(
        -0.5,
        len(SAMPLES) - 0.5
    )

    ax.set_axisbelow(True)

    ax.grid(
        axis="y",
        linestyle="--",
        linewidth=0.6,
        alpha=0.25
    )

    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.02),
        ncol=2,
        frameon=False,
        columnspacing=1.8,
        fontsize=9
    )

    fig.tight_layout(
        rect=[0, 0, 1, 0.73]
    )

    save_figure(fig, filename)


# ==========================================
# PER-ROUND LINE PLOTS
# ==========================================

ROUND_METRICS = {

    "direct": (
        "Read recruitment across extension rounds",
        "Directly recruited reads (millions)",
        "direct_reads_per_round"
    ),

    "active_pool": (
        "Assembly read pool across extension rounds",
        "Active read pool (millions)",
        "active_pool_per_round"
    ),

    "history_total": (
        "Accumulation of distinct recruited reads",
        "Distinct recruited reads (millions)",
        "distinct_reads_per_round"
    ),

    "cumulative_assembly_reads": (
        "Accumulation of assembly workload",
        "Cumulative assembly reads (millions)",
        "cumulative_assembly_reads_per_round"
    ),
}

for metric, config in ROUND_METRICS.items():

    title, ylabel, filename = config

    fig, axes = plt.subplots(
        2,
        4,
        figsize=(15, 7),
        sharex=True,
        sharey=True
    )

    axes = axes.flatten()

    for ax, sample in zip(axes, SAMPLES):

        for strategy in STRATEGIES:

            subset = round_data[
                (round_data["sample"] == sample)
                & (round_data["strategy"] == strategy)
            ].sort_values("round")

            if subset.empty:
                continue

            ax.plot(
                subset["round"],
                subset[metric] * 1e-6,
                color=COLORS[strategy],
                linewidth=1.8,
                marker="o",
                markersize=2.5,
                linestyle=(
                    "--"
                    if strategy.endswith("_align")
                    else "-"
                )
            )

        ax.set_title(
            f"Sample {sample}",
            fontsize=12,
            pad=8
        )

        ax.set_ylim(bottom=0)
        ax.set_xlim(left=0)

        ax.grid(
            axis="y",
            linestyle="--",
            linewidth=0.6,
            alpha=0.25
        )

    handles = [

        Line2D(
            [0],
            [0],
            color=COLORS[strategy],
            linewidth=2,
            linestyle=(
                "--"
                if strategy.endswith("_align")
                else "-"
            ),
            label=LABELS[strategy]
        )

        for strategy in STRATEGIES
    ]

    fig.suptitle(
        title,
        fontsize=16,
        y=0.98
    )

    fig.text(
        0.5,
        0.93,
        SUBTITLE,
        ha="center",
        va="center",
        fontsize=12,
        color="#555555"
    )

    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.89),
        ncol=4,
        frameon=False,
        columnspacing=1.4,
        fontsize=9
    )

    fig.supxlabel(
        "Extension round",
        fontsize=12
    )

    fig.supylabel(
        ylabel,
        fontsize=12
    )

    fig.tight_layout(
        rect=[0.025, 0.025, 1, 0.78]
    )

    save_figure(fig, filename)


# ==========================================
# PAIRED RECRUITMENT COMPARISONS
# ==========================================

PAIRS = {

    "A scaffold": (
        "A-scaffold_mapping-k25",
        "A-scaffold_align"
    ),

    "A graph": (
        "A-graph-bandage_mapping-k25",
        "A-graph-bandage_align"
    ),

    "B3 graph": (
        "B3-graph-bandage_mapping-k25",
        "B3-graph-bandage_align"
    ),

    "C": (
        "C_mapping-k25",
        "C_align"
    ),
}

COMPARISON_METRICS = [
    "distinct_reads",
    "cumulative_direct_reads",
    "cumulative_assembly_reads",
    "max_active_pool",
    "assembly_iterations",
    "recorded_round_time_min",
]

comparison_rows = []

for name, (mapping, align) in PAIRS.items():

    for metric in COMPARISON_METRICS:

        subset = summary[
            summary["strategy"].isin(
                [mapping, align]
            )
        ]

        pivot = subset.pivot(
            index="sample",
            columns="strategy",
            values=metric
        ).reindex(
            columns=[mapping, align]
        ).dropna()

        if pivot.empty:
            continue

        relative = (
            100
            * (pivot[align] - pivot[mapping])
            / pivot[mapping].replace(0, np.nan)
        )

        total_mapping = pivot[mapping].sum()
        total_align = pivot[align].sum()

        comparison_rows.append({

            "strategy": name,

            "metric": metric,

            "n_samples": len(pivot),

            "mapping_total": total_mapping,

            "alignment_total": total_align,

            "overall_change_pct": (
                100
                * (total_align - total_mapping)
                / total_mapping
                if total_mapping > 0 else np.nan
            ),

            "median_sample_change_pct":
                relative.median(),

            "min_sample_change_pct":
                relative.min(),

            "max_sample_change_pct":
                relative.max(),

        })

comparison = pd.DataFrame(comparison_rows)

# ==========================================
# SAVE TABLES
# ==========================================

summary.to_csv(
    OUTPUT / "read_recruitment_summary.tsv",
    sep="\t",
    index=False
)

round_data.to_csv(
    OUTPUT / "read_recruitment_per_round.tsv",
    sep="\t",
    index=False
)

comparison.to_csv(
    OUTPUT / "read_recruitment_comparison.tsv",
    sep="\t",
    index=False
)

# ==========================================
# PRINT RESULTS
# ==========================================

print("\n=== Recruitment summary ===")

print(
    summary[[
        "sample",
        "strategy",
        "distinct_reads",
        "cumulative_assembly_reads",
        "max_active_pool",
        "assembly_iterations",
        "recorded_round_time_min",
        "termination_reason",
    ]].round(2).to_string(index=False)
)

print("\n=== Effect of adding alignment ===")

print(
    comparison[[
        "strategy",
        "metric",
        "n_samples",
        "overall_change_pct",
        "median_sample_change_pct",
    ]].round(2).to_string(index=False)
)

print("\nAll figures generated successfully.")

print(f"Output directory: {OUTPUT}")
