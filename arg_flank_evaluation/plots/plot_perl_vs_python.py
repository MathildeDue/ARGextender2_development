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

ROOT = SCRIPT_DIR.parent / "correct_flank_all_strategies"

TIMING_FILE = (
    SCRIPT_DIR.parent.parent
    / "runs"
    / "cami"
    / "perl_vs_ascaffold_timing_20261125"
    / "per_run.tsv"
)

OUTPUT = SCRIPT_DIR / "figures" / "perl_vs_python"

SAMPLES = [0, 2, 3, 4, 6, 12, 15, 18]

STRATEGIES = [
    "Perl-fixed15_align",
    "A-scaffold_align",
]

LABELS = {
    "Perl-fixed15_align":
        "Original implementation (Perl)",

    "A-scaffold_align":
        "A scaffold (mapping + alignment)",
}

COLORS = {
    "Perl-fixed15_align": "#7D828C",
    "A-scaffold_align": "#4F7094",
}

METRICS = {
    "placed_bp_scored_loci": (
        "Correct flank recovery (Mbp)",
        "correct_flank_bp",
        1e-6
    ),

    "cpu_minutes": (
        "Total CPU time (min)",
        "cpu_time",
        1
    ),
}

TITLES = {
    "placed_bp_scored_loci":
        "Correctly recovered flanking sequence",

    "cpu_minutes":
        "Computational cost",
}

OUTPUT.mkdir(parents=True, exist_ok=True)

sample_order = [
    f"sample_{n}" for n in SAMPLES
]

# ==========================================
# LOAD FLANK RECOVERY DATA
# ==========================================

frames = []

for n in SAMPLES:

    path = (
        ROOT
        / f"sample_{n}"
        / "combined_flank_summary.tsv"
    )

    if not path.is_file():
        raise FileNotFoundError(
            f"Missing evaluation file: {path}"
        )

    df = pd.read_csv(path, sep="\t")

    # Include all ARG classes without double-counting
    # the complete and partial subsets.

    df = df[
        (df["arg_class"] == "all")
        & df["strategy"].isin(STRATEGIES)
    ].copy()

    frames.append(df)

flank_data = pd.concat(
    frames,
    ignore_index=True
)

# ==========================================
# LOAD CPU TIME DATA
# ==========================================

timing = pd.read_csv(TIMING_FILE, sep="\t")

timing = timing[
    (timing["exit_status"] == 0)
    & timing["sample"].isin(sample_order)
    & timing["strategy"].isin([
        "Perl-fixed15",
        "A-scaffold",
    ])
].copy()

# Match the strategy names used in the
# flank recovery evaluation.

timing["strategy"] = timing["strategy"].map({
    "Perl-fixed15": "Perl-fixed15_align",
    "A-scaffold": "A-scaffold_align",
})

# Total CPU time summed across threads.

timing["cpu_seconds"] = (
    timing["user_seconds"]
    + timing["system_seconds"]
)

timing["cpu_minutes"] = (
    timing["cpu_seconds"] / 60
)

# Average the two technical replicates
# for each sample and strategy.

timing_summary = (
    timing.groupby(
        ["sample", "strategy"],
        as_index=False
    )["cpu_minutes"]
    .mean()
)

# ==========================================
# VALIDATE DATA
# ==========================================

flank_counts = pd.crosstab(
    flank_data["sample"],
    flank_data["strategy"]
).reindex(
    index=sample_order,
    columns=STRATEGIES,
    fill_value=0
).fillna(0)

if not (flank_counts == 1).all().all():
    raise ValueError(
        f"Missing or duplicated flank configurations:"
        f"\n{flank_counts}"
    )

timing_counts = pd.crosstab(
    timing["sample"],
    timing["strategy"]
).reindex(
    index=sample_order,
    columns=STRATEGIES,
    fill_value=0
).fillna(0)

if not (timing_counts == 2).all().all():
    raise ValueError(
        f"Expected two technical replicates:"
        f"\n{timing_counts}"
    )

if timing.duplicated(
    ["sample", "strategy", "replicate"]
).any():
    raise ValueError(
        "Duplicated timing replicate"
    )

# Combine biological and computational data.

data = flank_data.merge(
    timing_summary,
    on=["sample", "strategy"],
    how="left",
    validate="one_to_one"
)

for metric in METRICS:

    if metric not in data.columns:
        raise ValueError(
            f"Missing metric: {metric}"
        )

    if not np.isfinite(data[metric]).all():
        raise ValueError(
            f"Missing or invalid values in: {metric}"
        )

print("\n=== Available flank configurations ===")
print(flank_counts.to_string())

print("\n=== Available timing replicates ===")
print(timing_counts.to_string())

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

width = 0.35

# ==========================================
# CREATE GROUPED BAR PLOTS
# ==========================================

for metric, (ylabel, filename, factor) in METRICS.items():

    fig, ax = plt.subplots(figsize=(10, 5))

    fig.suptitle(
        TITLES[metric],
        fontsize=16,
        fontweight="normal",
        y=0.97
    )

    fig.text(
        0.5,
        0.89,
        "Baseline comparison – Perl vs. Python",
        ha="center",
        va="center",
        fontsize=12,
        color="#555555"
    )

    pivot = data.pivot(
        index="sample",
        columns="strategy",
        values=metric
    ).reindex(
        index=sample_order,
        columns=STRATEGIES
    )

    # --------------------------------------
    # Plot one bar per strategy per sample
    # --------------------------------------

    for i, strategy in enumerate(STRATEGIES):

        offset = (
            i - (len(STRATEGIES) - 1) / 2
        ) * width

        values = pivot[strategy] * factor

        ax.bar(
            x + offset,
            values,
            width=width,
            label=LABELS[strategy],
            color=COLORS[strategy],
            edgecolor="white",
            linewidth=0.4,
            zorder=3
        )

        # ----------------------------------
        # Show technical timing replicates
        # ----------------------------------

        if metric == "cpu_minutes":

            for replicate, marker, jitter in [
                ("rep1", "o", -0.065),
                ("rep2", "x",  0.065),
            ]:

                values = timing.loc[
                    (timing["strategy"] == strategy)
                    & (timing["replicate"] == replicate)
                ].set_index("sample").reindex(sample_order)

                ax.scatter(
                    x + offset + jitter,
                    values["cpu_minutes"],
                    marker=marker,
                    s=22,
                    facecolors="white" if marker == "o" else "#333333",
                    edgecolors="#333333" if marker == "o" else None,
                    linewidths=0.9,
                    zorder=4
                )

    # --------------------------------------
    # Axis labels and ticks
    # --------------------------------------

    ax.set_xticks(x)

    ax.set_xticklabels(SAMPLES)

    ax.set_xlabel("CAMI sample")

    ax.set_ylabel(ylabel)

    ax.set_xlim(-0.5, len(SAMPLES) - 0.5)

    ax.set_ylim(bottom=0)

    # --------------------------------------
    # Grid and legend
    # --------------------------------------

    ax.set_axisbelow(True)

    ax.grid(
        axis="y",
        linestyle="--",
        linewidth=0.6,
        alpha=0.25
    )

    # --------------------------------------
    # Strategy legend
    # --------------------------------------

    handles, labels = ax.get_legend_handles_labels()

    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.84),
        ncol=2,
        frameon=False,
        columnspacing=1.8
    )

    # --------------------------------------
    # Technical replicate legend
    # --------------------------------------

    if metric == "cpu_minutes":

        replicate_handles = [
            Line2D(
                [0], [0],
                marker="o",
                color="#333333",
                markerfacecolor="white",
                linestyle="none",
                markersize=5,
                label="Replicate 1"
            ),
            Line2D(
                [0], [0],
                marker="x",
                color="#333333",
                linestyle="none",
                markersize=5,
                label="Replicate 2"
            ),
        ]

        fig.legend(
            handles=replicate_handles,
            loc="upper center",
            bbox_to_anchor=(0.5, 0.78),
            ncol=2,
            frameon=False,
            columnspacing=1.8
        )

    # --------------------------------------
    # Figure layout
    # --------------------------------------

    fig.subplots_adjust(
        left=0.10,
        right=0.98,
        bottom=0.12,
        top=0.70 if metric == "cpu_minutes" else 0.76
    )
    # --------------------------------------
    # Save figures
    # --------------------------------------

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

    print(f"Saved: {filename}.png")
    print(f"Saved: {filename}.pdf")

# ==========================================
# EXPORT UNDERLYING PLOTTING DATA
# ==========================================

data.to_csv(
    OUTPUT / "plot_data.tsv",
    sep="\t",
    index=False
)

timing.to_csv(
    OUTPUT / "timing_plot_data.tsv",
    sep="\t",
    index=False
)

print("\nAll plots generated successfully.")

print(f"Output directory: {OUTPUT}")
