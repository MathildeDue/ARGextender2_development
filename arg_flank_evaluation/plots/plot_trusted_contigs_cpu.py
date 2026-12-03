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

INPUT = (
    REPO_ROOT
    / "runs/cami/timing_bench/timing_table/per_sample.tsv"
)

RUNS_FILE = (
    REPO_ROOT
    / "runs/cami/timing_bench/timing_table/runs.tsv"
)

OUTPUT = SCRIPT_DIR / "figures" / "graph_vs_scaffold"

OUTPUT = SCRIPT_DIR / "figures" / "trusted_contigs"

SAMPLES = [0, 2, 3, 4, 6, 12, 15, 18]

STRATEGIES = [
    "A-scaffold-sasm-k25",
    "T-whole-contigs-sasm-k25",
]

LABELS = {
    "A-scaffold-sasm-k25":
        "A scaffold (mapping)",

    "T-whole-contigs-sasm-k25":
        "Trusted contigs (whole-contig recruitment - mapping)",
}

COLORS = {
    "A-scaffold-sasm-k25": "#A3BAD5",
    "T-whole-contigs-sasm-k25": "#B65E1D",
}

TITLE = "Computational cost"

OUTPUT.mkdir(parents=True, exist_ok=True)

# ==========================================
# LOAD DATA
# ==========================================

if not INPUT.is_file():
    raise FileNotFoundError(
        f"Missing timing file: {INPUT}"
    )

df = pd.read_csv(INPUT, sep="\t")

sample_order = [
    f"sample_{n}" for n in SAMPLES
]

data = df[
    df["strategy"].isin(STRATEGIES)
    & df["sample"].isin(sample_order)
].copy()

# ==========================================
# LOAD INDIVIDUAL TECHNICAL REPLICATES
# ==========================================

if not RUNS_FILE.is_file():
    raise FileNotFoundError(
        f"Missing individual timing file: {RUNS_FILE}"
    )

timing_runs = pd.read_csv(RUNS_FILE, sep="\t")

timing_runs = timing_runs[
    timing_runs["strategy"].isin(STRATEGIES)
    & timing_runs["sample"].isin(sample_order)
].copy()

timing_runs["replicate"] = (
    timing_runs["replicate"].astype(int)
)

# ==========================================
# VALIDATE DATA
# ==========================================

counts = pd.crosstab(
    data["sample"],
    data["strategy"]
).reindex(
    index=sample_order,
    columns=STRATEGIES,
    fill_value=0
).fillna(0)

if not (counts == 1).all().all():
    raise ValueError(
        f"Missing or duplicated measurements:\n{counts}"
    )

for metric in ["cpu_min", "wall_min", "peak_gb"]:

    if not np.isfinite(data[metric]).all():
        raise ValueError(
            f"Invalid measurements in {metric}"
        )

    if (data[metric] <= 0).any():
        raise ValueError(
            f"Non-positive measurements in {metric}"
        )

# Verify that the two strategies were evaluated
# on the same node for each sample.

node_counts = data.groupby("sample")["node"].nunique()

if not (node_counts == 1).all():
    raise ValueError(
        "Strategies were run on different nodes "
        "for at least one sample"
    )

print("\n=== Available configurations ===")
print(counts.to_string())

# Verify that individual timing runs are unique.

if timing_runs.duplicated(
    ["sample", "strategy", "replicate"]
).any():
    raise ValueError(
        "Duplicated technical replicates"
    )

if not np.isfinite(timing_runs["cpu_min"]).all():
    raise ValueError(
        "Invalid individual CPU time measurements"
    )

# Verify the expected number of replicates.

for sample in sample_order:

    expected = (
        {1, 2, 3}
        if sample in [
            "sample_3",
            "sample_6",
            "sample_15",
            "sample_18"
        ]
        else {1}
    )

    for strategy in STRATEGIES:

        observed = set(timing_runs.loc[
            (timing_runs["sample"] == sample)
            & (timing_runs["strategy"] == strategy),
            "replicate"
        ])

        if observed != expected:
            raise ValueError(
                f"Unexpected replicates for "
                f"{sample}, {strategy}: {observed}"
            )

# Verify that individual measurements agree
# with the existing sample-level means.

replicate_means = (
    timing_runs.groupby(
        ["sample", "strategy"]
    )["cpu_min"].mean()
)

reported_means = (
    data.set_index(
        ["sample", "strategy"]
    )["cpu_min"]
)

if not np.allclose(
    replicate_means.reindex(reported_means.index),
    reported_means,
    atol=0.011,
    rtol=0
):
    raise ValueError(
        "Individual measurements do not match "
        "the reported sample-level means"
    )

# ==========================================
# PLOT SETTINGS
# ==========================================

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.labelsize": 12,
    "xtick.labelsize": 11,
    "ytick.labelsize": 10,
    "legend.fontsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

x = np.arange(len(SAMPLES))
width = 0.36

# ==========================================
# CREATE GROUPED BAR PLOT
# ==========================================

fig, ax = plt.subplots(figsize=(10, 5))

fig.suptitle(
    TITLE,
    fontsize=16,
    fontweight="normal",
    y=0.97
)

fig.text(
    0.5,
    0.89,
    "Scaffold-based extension vs. trusted-contigs assembly",
    ha="center",
    va="center",
    fontsize=12,
    color="#555555"
)

pivot = data.pivot(
    index="sample",
    columns="strategy",
    values="cpu_min"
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

    ax.bar(
        x + offset,
        pivot[strategy],
        width=width,
        label=LABELS[strategy],
        color=COLORS[strategy],
        edgecolor="white",
        linewidth=0.4,
        zorder=3
    )

    # --------------------------------------
    # Individual technical replicates
    # --------------------------------------

    for replicate, marker, jitter in [
        (1, "o", -width * 0.25),
        (2, "x",  0),
        (3, "^",  width * 0.25),
    ]:

        values = timing_runs.loc[
            (timing_runs["strategy"] == strategy)
            & (timing_runs["replicate"] == replicate)
        ].set_index("sample").reindex(sample_order)

        # Centre the marker for samples with
        # only one timing measurement.

        positions = x + offset + np.where(
            np.isin(SAMPLES, [3, 6, 15, 18]),
            jitter,
            0
        )

        ax.scatter(
            positions,
            values["cpu_min"],
            marker=marker,
            s=22,
            facecolors=(
                "#333333" if marker == "x"
                else "white"
            ),
            edgecolors=(
                None if marker == "x"
                else "#333333"
            ),
            linewidths=0.9,
            zorder=4
        )

# --------------------------------------
# Axis labels and ticks
# --------------------------------------

ax.set_xticks(x)
ax.set_xticklabels(SAMPLES)

ax.set_xlabel("CAMI sample")
ax.set_ylabel("CPU time (min)")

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

    Line2D(
        [0], [0],
        marker="^",
        color="#333333",
        markerfacecolor="white",
        linestyle="none",
        markersize=5,
        label="Replicate 3"
    ),

]

fig.legend(
    handles=replicate_handles,
    loc="upper center",
    bbox_to_anchor=(0.5, 0.78),
    ncol=3,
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
    top=0.70
)
# --------------------------------------
# Save figures
# --------------------------------------

fig.savefig(
    OUTPUT / "cpu_time.png",
    dpi=300,
    bbox_inches="tight"
)

fig.savefig(
    OUTPUT / "cpu_time.pdf",
    bbox_inches="tight"
)

plt.close(fig)

print("Saved: cpu_time.png")
print("Saved: cpu_time.pdf")

# ==========================================
# SUMMARY STATISTICS
# ==========================================

for metric in ["cpu_min", "wall_min", "peak_gb"]:

    values = data.pivot(
        index="sample",
        columns="strategy",
        values=metric
    ).reindex(sample_order)

    scaffold = values[STRATEGIES[0]]
    trusted = values[STRATEGIES[1]]

    ratio = trusted / scaffold
    change = (ratio - 1) * 100

    print(f"\n=== {metric} ===")

    if metric != "peak_gb":

        print(f"Total scaffold: {scaffold.sum():.2f} min")
        print(f"Total trusted: {trusted.sum():.2f} min")

        overall_change = (
            trusted.sum() / scaffold.sum() - 1
        ) * 100

        print(f"Overall change: {overall_change:.2f}%")

    else:

        print(f"Median scaffold: {scaffold.median():.2f} GB")
        print(f"Median trusted: {trusted.median():.2f} GB")

    print(f"Median ratio: {ratio.median():.3f}")

    print(f"Mean change: {change.mean():.2f}%")
    print(f"Median change: {change.median():.2f}%")
    print(f"Minimum change: {change.min():.2f}%")
    print(f"Maximum change: {change.max():.2f}%")

    print(
        f"Samples with increased requirements: "
        f"{(ratio > 1).sum()}/{len(ratio)}"
    )

    print(
        f"Samples with reduced requirements: "
        f"{(ratio < 1).sum()}/{len(ratio)}"
    )

# ==========================================
# EXPORT UNDERLYING PLOTTING DATA
# ==========================================

data.to_csv(
    OUTPUT / "timing_plot_data.tsv",
    sep="\t",
    index=False
)

print("\nPlot generated successfully.")
print(f"Output directory: {OUTPUT}")
