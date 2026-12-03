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

ROOT = SCRIPT_DIR.parent / "correct_flank_all_strategies"

INPUT_FILE = ROOT / "all_samples_summary.tsv"

OUTPUT = SCRIPT_DIR / "figures" / "trusted_contigs"

SAMPLES = [0, 2, 3, 4, 6, 12, 15, 18]

STRATEGIES = [
    "A-scaffold_mapping-k25",
    "T-whole-contigs_mapping-k25",
    "T-contigs_mapping-k25",
]

LABELS = {
    "A-scaffold_mapping-k25":
        "A scaffold (mapping)",

    "T-whole-contigs_mapping-k25":
        "Trusted contigs (whole-contig recruitment - mapping)",

    "T-contigs_mapping-k25":
        "Trusted contigs (400 bp end recruitment - mapping)",
}

COLORS = {
    "A-scaffold_mapping-k25": "#A1B8D2",
    "T-whole-contigs_mapping-k25": "#B65E1D",
    "T-contigs_mapping-k25": "#E7A64A",
}

METRICS = {
    "raw_bp_scored_loci": (
        "Total flank recovery (Mbp)",
        "total_flank_bp",
        1e-6
    ),

    "placed_bp_scored_loci": (
        "Correct flank recovery (Mbp)",
        "correct_flank_bp",
        1e-6
    ),
}

TITLES = {
    "raw_bp_scored_loci":
        "Total flanking sequence recovery",

    "placed_bp_scored_loci":
        "Correctly recovered flanking sequence",
}

OUTPUT.mkdir(parents=True, exist_ok=True)

sample_order = [
    f"sample_{n}" for n in SAMPLES
]


# ==========================================
# LOAD FLANK RECOVERY DATA
# ==========================================

if not INPUT_FILE.is_file():
    raise FileNotFoundError(
        f"Missing evaluation file: {INPUT_FILE}"
    )

data = pd.read_csv(INPUT_FILE, sep="\t")

# Include all ARG classes without double-counting
# the complete and partial subsets.

data = data[
    (data["arg_class"] == "all")
    & data["strategy"].isin(STRATEGIES)
    & data["sample"].isin(sample_order)
].copy()


# ==========================================
# VALIDATE DATA
# ==========================================

flank_counts = pd.crosstab(
    data["sample"],
    data["strategy"]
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

if (
    (data["exact_bp_scored_loci"]
     > data["placed_bp_scored_loci"])

    | (data["placed_bp_scored_loci"]
       > data["raw_bp_scored_loci"])
).any():

    raise ValueError(
        "Inconsistent flank recovery metrics"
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

width = 0.24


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
        "Iterative extension vs. trusted-contigs assembly",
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
    # Grid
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
        top=0.76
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
# DESCRIPTIVE STATISTICS
# ==========================================

COMPARISONS = [

    (
        "A-scaffold_mapping-k25",
        "T-whole-contigs_mapping-k25"
    ),

    (
        "A-scaffold_mapping-k25",
        "T-contigs_mapping-k25"
    ),

    (
        "T-whole-contigs_mapping-k25",
        "T-contigs_mapping-k25"
    ),

]

statistics = []

for metric in METRICS:

    print(f"\n=== {metric} ===")

    pivot = data.pivot(
        index="sample",
        columns="strategy",
        values=metric
    ).reindex(
        index=sample_order,
        columns=STRATEGIES
    )

    print(pivot.to_string())

    for baseline, alternative in COMPARISONS:

        baseline_values = pivot[baseline]

        alternative_values = pivot[alternative]

        difference = (
            alternative_values - baseline_values
        )

        percentage_difference = (
            difference
            / baseline_values.replace(0, np.nan)
            * 100
        )

        mean_percentage = percentage_difference.mean()

        pooled_percentage = (
            difference.sum()
            / baseline_values.sum()
            * 100
            if baseline_values.sum() != 0
            else np.nan
        )

        print(
            f"\n{LABELS[alternative]} "
            f"vs. {LABELS[baseline]}"
        )

        print(
            f"Mean percentage difference: "
            f"{mean_percentage:.2f}%"
        )

        print(
            f"Pooled percentage difference: "
            f"{pooled_percentage:.2f}%"
        )

        print(
            f"Mean difference (bp): "
            f"{difference.mean():.2f}"
        )

        print(
            f"Samples improved: "
            f"{(difference > 0).sum()}"
        )

        print(
            f"Samples reduced: "
            f"{(difference < 0).sum()}"
        )

        print(
            f"Samples unchanged: "
            f"{(difference == 0).sum()}"
        )

        statistics.append({

            "metric": metric,

            "baseline": baseline,

            "alternative": alternative,

            "mean_percentage_difference":
                mean_percentage,

            "pooled_percentage_difference":
                pooled_percentage,

            "mean_difference_bp":
                difference.mean(),

            "samples_improved":
                int((difference > 0).sum()),

            "samples_reduced":
                int((difference < 0).sum()),

            "samples_unchanged":
                int((difference == 0).sum()),

        })


# ==========================================
# EXPORT UNDERLYING PLOTTING DATA
# ==========================================

data.to_csv(
    OUTPUT / "plot_data.tsv",
    sep="\t",
    index=False
)

pd.DataFrame(statistics).to_csv(
    OUTPUT / "descriptive_statistics.tsv",
    sep="\t",
    index=False
)

print("\nAll plots generated successfully.")

print(f"Output directory: {OUTPUT}")
