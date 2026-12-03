from pathlib import Path

import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt


# ==========================================
# CONFIGURATION
# ==========================================

SCRIPT_DIR = Path(__file__).resolve().parent

INPUT_FILE = Path(
    "/hpc/projects/2026/unseenbio/ARGextender/"
    "human_microbiome/human_gut_10samples_r30_growth2pct/"
    "analysis/per_sample.tsv"
)

OUTPUT = SCRIPT_DIR / "figures" / "unseen_bio"

STRATEGIES = [
    "A-scaffold",
    "B-graph",
]

LABELS = {
    "A-scaffold": "A scaffold",
    "B-graph": "B graph",
}

COLORS = {
    "A-scaffold": "#759BBF",
    "B-graph": "#D878AD",
}

OOM_SAMPLES = {
    "100000000315030",
    "100000000313899",
}

SUBTITLE = (
    "Mapping-only recruitment (k25), maximum 30 rounds, "
    "2% minimum flank growth"
)

OUTPUT.mkdir(parents=True, exist_ok=True)


# ==========================================
# LOAD AND VALIDATE DATA
# ==========================================

data = pd.read_csv(
    INPUT_FILE,
    sep="\t",
    dtype={"sample": str}
)

if data.duplicated(["sample", "strategy"]).any():
    raise ValueError("Duplicated sample-strategy combinations")

if not (
    data.groupby("sample")["total_reads"].nunique() == 1
).all():
    raise ValueError("Inconsistent input read counts")

samples = (
    data[["sample", "total_reads"]]
    .drop_duplicates()
    .sort_values("total_reads")
)

sample_order = samples["sample"].tolist()

sample_labels = [
    f"{i + 1}"
    for i in range(len(sample_order))
]

data["reads_million"] = data["total_reads"] / 1e6
data["flank_mbp"] = data["final_flank_bp"] / 1e6
data["cpu_hours"] = data["cpu_min"] / 60
data["rss_gib"] = data["rss_mib"] / 1024

a_data = (
    data[data["strategy"] == "A-scaffold"]
    .sort_values("total_reads")
)

b_data = data[data["strategy"] == "B-graph"]

if len(samples) != 10 or len(a_data) != 10:
    raise ValueError("Expected 10 completed A-scaffold runs")

missing_b = set(sample_order) - set(b_data["sample"])

if missing_b != OOM_SAMPLES:
    raise ValueError(
        f"Unexpected missing B-graph results: {missing_b}"
    )


# ==========================================
# PLOT SETTINGS
# ==========================================

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.labelsize": 12,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def format_axis(ax):

    ax.set_axisbelow(True)

    ax.grid(
        axis="y",
        linestyle="--",
        linewidth=0.6,
        alpha=0.25
    )

    ax.spines["left"].set_color("#555555")
    ax.spines["bottom"].set_color("#555555")


def save_plot(fig, filename):

    for extension in ["png", "pdf"]:

        path = OUTPUT / f"{filename}.{extension}"

        fig.savefig(
            path,
            dpi=300,
            bbox_inches="tight",
            facecolor="white"
        )

        print(f"Saved: {path}")

    plt.close(fig)


# ==========================================
# FIGURE 1: TOTAL FLANK RECOVERY
# ==========================================

pivot = data.pivot(
    index="sample",
    columns="strategy",
    values="flank_mbp"
).reindex(
    index=sample_order,
    columns=STRATEGIES
)

x = np.arange(len(sample_order))
width = 0.36

fig, ax = plt.subplots(figsize=(10, 5))

for i, strategy in enumerate(STRATEGIES):

    offset = (
        i - (len(STRATEGIES) - 1) / 2
    ) * width

    values = pivot[strategy]
    valid = values.notna().to_numpy()

    ax.bar(
        x[valid] + offset,
        values.to_numpy()[valid],
        width=width,
        color=COLORS[strategy],
        label=LABELS[strategy],
        edgecolor="white",
        linewidth=0.4,
        zorder=3
    )

    # Mark failed executions without assigning zero recovery
    for xpos in x[~valid]:

        ax.text(
            xpos + offset,
            0.04,
            "OOM",
            ha="center",
            va="bottom",
            rotation=90,
            fontsize=9,
            color="#777777"
        )

ax.set_xticks(x)

ax.set_xticklabels(
    sample_labels,
    ha="right",
    fontsize=9
)

ax.set_xlabel("Sample")
ax.set_ylabel("Total flank recovery (Mbp)")

ax.set_xlim(-0.5, len(sample_order) - 0.5)
ax.set_ylim(0, pivot.max().max() * 1.12)

format_axis(ax)

fig.suptitle(
    "Total flank recovery across UnseenBio samples",
    fontsize=16,
    y=0.97
)

fig.text(
    0.5,
    0.90,
    SUBTITLE,
    ha="center",
    va="center",
    fontsize=11,
    color="#555555"
)

handles, labels = ax.get_legend_handles_labels()

fig.legend(
    handles,
    labels,
    loc="upper center",
    bbox_to_anchor=(0.5, 0.86),
    ncol=2,
    frameon=False,
    columnspacing=1.5
)

fig.subplots_adjust(
    left=0.10,
    right=0.98,
    bottom=0.13,
    top=0.79
)

save_plot(
    fig,
    "unseen_bio_total_flank_recovery"
)


# ==========================================
# FIGURE 2: COMPUTATIONAL PERFORMANCE
# A-SCAFFOLD ONLY
# ==========================================

fig, axes = plt.subplots(
    1,
    2,
    figsize=(10, 4.8),
    sharex=True
)

metrics = [
    (
        "cpu_hours",
        "CPU time (hours)",
        "(a)"
    ),
    (
        "rss_gib",
        "Maximum RSS (GiB)",
        "(b)"
    ),
]

for ax, (metric, ylabel, panel) in zip(
    axes,
    metrics
):

    ax.scatter(
        a_data["reads_million"],
        a_data[metric],
        color=COLORS["A-scaffold"],
        s=65,
        edgecolors="white",
        linewidths=0.6,
        zorder=3
    )

    ax.set_xlabel("Input reads (millions)")
    ax.set_ylabel(ylabel)

    ax.set_xlim(0, 240)
    ax.set_xticks([0, 50, 100, 150, 200])

    ax.set_ylim(
        0,
        a_data[metric].max() * 1.15
    )

    ax.text(
        0.02,
        0.97,
        panel,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=12,
        fontweight="bold"
    )

    format_axis(ax)

fig.suptitle(
    "Computational performance across UnseenBio samples",
    fontsize=16,
    y=0.97
)

fig.text(
    0.5,
    0.90,
    "A scaffold (mapping k25), maximum 30 rounds, "
    "2% minimum flank growth",
    ha="center",
    va="center",
    fontsize=11,
    color="#555555"
)

fig.subplots_adjust(
    left=0.10,
    right=0.98,
    bottom=0.15,
    top=0.81,
    wspace=0.32
)

save_plot(
    fig,
    "unseen_bio_computational_performance"
)

print("\nAll figures saved to:", OUTPUT)
