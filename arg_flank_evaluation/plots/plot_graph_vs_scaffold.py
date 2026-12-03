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
OUTPUT = SCRIPT_DIR / "figures" / "graph_vs_scaffold"

SAMPLES = [0, 2, 3, 4, 6, 12, 15, 18]

STRATEGIES = [
    "A-scaffold_mapping-k25",
    "A-scaffold_align",
    "A-graph-bandage_mapping-k25",
    "A-graph-bandage_align",
]

LABELS = {
    "A-scaffold_mapping-k25":
        "A scaffold (mapping)",
    "A-scaffold_align":
        "A scaffold (mapping + alignment)",
    "A-graph-bandage_mapping-k25":
        "A graph (mapping)",
    "A-graph-bandage_align":
        "A graph (mapping + alignment)",
}

COLORS = {
    "A-scaffold_mapping-k25": "#A3BAD5",
    "A-scaffold_align": "#4F7094",
    "A-graph-bandage_mapping-k25": "#83C8BF",
    "A-graph-bandage_align": "#278F84",
}

# Column, y-axis label, output filename,
# and conversion factor

METRICS = {
    "placed_bp_scored_loci": (
        "Correct flank recovery (Mbp)",
        "correct_flank_bp",
        1e-6
    ),
    "raw_bp_scored_loci": (
        "Total flank recovery (Mbp)",
        "total_flank_bp",
        1e-6
    ),
    "placed_fraction_of_raw_scored": (
        "Correctly recovered flanking sequence (%)",
        "correct_fraction",
        100
    ),
    "exact_fraction_of_placed_scored": (
        "Nucleotide accuracy (%)",
        "nucleotide_accuracy",
        100
    ),
    "scored_biological_loci": (
        "Number of scored biological loci",
        "scored_loci",
        1
    ),
}

TITLES = {
    "placed_bp_scored_loci":
        "Correctly recovered flanking sequence",
    "raw_bp_scored_loci":
        "Total flanking sequence recovery",
    "placed_fraction_of_raw_scored":
        "Flanking sequence correctness",
    "exact_fraction_of_placed_scored":
        "Nucleotide-level accuracy",
    "scored_biological_loci":
        "Biological ARG locus recovery",
}


OUTPUT.mkdir(parents=True, exist_ok=True)

# ==========================================
# LOAD DATA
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

data = pd.concat(frames, ignore_index=True)

sample_order = [
    f"sample_{n}" for n in SAMPLES
]

# ==========================================
# VALIDATE DATA
# ==========================================

# Each strategy should occur exactly once
# for each sample.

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
        f"Missing or duplicated configurations:\n{counts}"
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

print("\n=== Available configurations ===")
print(counts.to_string())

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
width = 0.19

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
        "Target selection comparison - scaffold vs graph",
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

    if metric in [
        "placed_fraction_of_raw_scored",
        "exact_fraction_of_placed_scored",
    ]:
        ax.set_ylim(0, 100)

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

print("\nAll plots generated successfully.")
print(f"Output directory: {OUTPUT}")
