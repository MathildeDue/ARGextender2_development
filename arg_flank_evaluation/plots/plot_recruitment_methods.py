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

OUTPUT = SCRIPT_DIR / "figures" / "recruitment_methods"

SAMPLES = [0, 2, 3, 4, 6, 12, 15, 18]

SAMPLE_ORDER = [f"sample_{n}" for n in SAMPLES]

PAIRS = {
    "A scaffold": (
        "A-scaffold_mapping-k25",
        "A-scaffold_align"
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

STRATEGIES = [
    strategy
    for pair in PAIRS.values()
    for strategy in pair
]

LABELS = {
    mapping: f"{name} (mapping)"
    for name, (mapping, align) in PAIRS.items()
}

LABELS.update({
    align: f"{name} (mapping + alignment)"
    for name, (mapping, align) in PAIRS.items()
})

COLORS = {
    "A-scaffold_mapping-k25": "#A3BAD5",
    "A-scaffold_align": "#4F7094",

    "B3-graph-bandage_mapping-k25": "#E6A4C9",
    "B3-graph-bandage_align": "#B85A91",

    "C_mapping-k25": "#F2D77E",
    "C_align": "#C49B36",
}

STRATEGY_COLORS = {
    "A scaffold": "#4F7094",
    "B3 graph": "#B85A91",
    "C": "#C49B36",
}

METRICS = {
    "placed_bp_scored_loci": (
        "Correct flank recovery (Mbp)",
        "correct_flank_bp",
        1e-6
    ),

    "raw_bp_scored_loci": (
        "Total flanking sequence (Mbp)",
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

summary_frames = []
locus_frames = []

for n in SAMPLES:

    folder = ROOT / f"sample_{n}"

    summary_path = folder / "combined_flank_summary.tsv"
    locus_path = folder / "per_locus.tsv"

    if not summary_path.is_file():
        raise FileNotFoundError(summary_path)

    if not locus_path.is_file():
        raise FileNotFoundError(locus_path)

    summary = pd.read_csv(summary_path, sep="\t")

    summary = summary[
        (summary["arg_class"] == "all")
        & summary["strategy"].isin(STRATEGIES)
    ].copy()

    summary_frames.append(summary)

    loci = pd.read_csv(locus_path, sep="\t")

    loci = loci[
        loci["strategy"].isin(STRATEGIES)
    ].copy()

    locus_frames.append(loci)

data = pd.concat(summary_frames, ignore_index=True)

loci = pd.concat(locus_frames, ignore_index=True)

# ==========================================
# VALIDATE DATA
# ==========================================

counts = pd.crosstab(
    data["sample"],
    data["strategy"]
).reindex(
    index=SAMPLE_ORDER,
    columns=STRATEGIES,
    fill_value=0
).fillna(0)

if (counts > 1).any().any():
    raise ValueError(
        f"Duplicated configurations:\n{counts}"
    )

# All strategies except C are expected to
# have measurements for all eight samples.

for strategy in STRATEGIES:

    if strategy.startswith("C_"):
        continue

    if not (counts[strategy] == 1).all():
        raise ValueError(
            f"Missing measurements for {strategy}"
        )

# Validate the existing measurements.
# Missing C configurations are allowed.

for metric in METRICS:

    if metric not in data.columns:
        raise ValueError(f"Missing metric: {metric}")

    if not np.isfinite(data[metric]).all():
        raise ValueError(
            f"Invalid measurements in {metric}"
        )

keys = ["sample", "strategy", "biological_locus"]

if loci.duplicated(keys).any():
    raise ValueError("Duplicate biological loci found")

if not np.isfinite(loci["total_placed_bp"]).all():
    raise ValueError("Invalid locus-level measurements")

if not (loci["assignment_status"] == "matched").all():
    raise ValueError("Unmatched locus assignments")

# Identify samples with both recruitment methods.

paired_samples = {}

for name, (mapping, align) in PAIRS.items():

    available = counts.index[
        (counts[mapping] == 1)
        & (counts[align] == 1)
    ].tolist()

    if not available:
        raise ValueError(
            f"No paired samples for {name}"
        )

    paired_samples[name] = available

print("\n=== Available configurations ===")
print(counts.to_string())

print("\n=== Paired samples ===")

for name, available in paired_samples.items():

    print(
        f"{name}: {len(available)} samples "
        f"({', '.join(available)})"
    )

if len(paired_samples["C"]) != 5:

    print(
        "\nWARNING: Expected five paired samples for C, "
        f"found {len(paired_samples['C'])}."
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
    "legend.fontsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

SUBTITLE = "Read recruitment comparison - mapping vs mapping + alignment"

x = np.arange(len(SAMPLES))


def add_double_header(fig, title):

    fig.suptitle(
        title,
        fontsize=16,
        fontweight="normal",
        y=0.97
    )

    fig.text(
        0.5,
        0.89,
        SUBTITLE,
        ha="center",
        va="center",
        fontsize=12,
        color="#555555"
    )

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

    print(f"Saved: {filename}.png")
    print(f"Saved: {filename}.pdf")


def format_sample_axis(ax, ylabel):

    ax.set_xticks(x)
    ax.set_xticklabels(SAMPLES)

    ax.set_xlabel("CAMI sample")
    ax.set_ylabel(ylabel)

    ax.set_xlim(-0.5, len(SAMPLES) - 0.5)

    ax.set_axisbelow(True)

    ax.grid(
        axis="y",
        linestyle="--",
        linewidth=0.6,
        alpha=0.25
    )


# ==========================================
# FIGURES 1-4:
# GROUPED BAR PLOTS
# ==========================================

# Six configurations per sample.
# Missing measurements remain NaN.

width = 0.125

for metric, (ylabel, filename, factor) in METRICS.items():

    fig, ax = plt.subplots(figsize=(12, 5))

    add_double_header(fig, TITLES[metric])

    pivot = data.pivot(
        index="sample",
        columns="strategy",
        values=metric
    ).reindex(
        index=SAMPLE_ORDER,
        columns=STRATEGIES
    )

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

    format_sample_axis(ax, ylabel)

    ax.set_ylim(bottom=0)

    if metric in [
        "placed_fraction_of_raw_scored",
        "exact_fraction_of_placed_scored",
    ]:
        ax.set_ylim(0, 100)

    fig.legend(
        *ax.get_legend_handles_labels(),
        loc="upper center",
        bbox_to_anchor=(0.5, 0.84),
        ncol=3,
        frameon=False,
        columnspacing=1.8,
        fontsize=9,
        labelspacing=0.3
    )

    fig.subplots_adjust(
        left=0.10,
        right=0.98,
        bottom=0.12,
        top=0.73
    )

    save_figure(fig, filename)


# ==========================================
# CALCULATE RELATIVE DIFFERENCES
# ==========================================

relative_frames = []
overall_results = []

for name, (mapping, align) in PAIRS.items():

    available = paired_samples[name]

    subset = data[
        data["strategy"].isin([mapping, align])
        & data["sample"].isin(available)
    ]

    pivot = subset.pivot(
        index="sample",
        columns="strategy",
        values="placed_bp_scored_loci"
    ).reindex(available)

    mapping_bp = pivot[mapping]
    align_bp = pivot[align]

    difference = align_bp - mapping_bp

    relative = (
        100 * difference
        / mapping_bp.replace(0, np.nan)
    )

    relative_frames.append(pd.DataFrame({
        "sample": available,
        "strategy": name,
        "mapping_bp": mapping_bp.to_numpy(),
        "alignment_bp": align_bp.to_numpy(),
        "difference_bp": difference.to_numpy(),
        "relative_difference_pct": relative.to_numpy()
    }))

    total_mapping = mapping_bp.sum()
    total_align = align_bp.sum()

    overall_change = (
        100 * (total_align - total_mapping)
        / total_mapping
        if total_mapping > 0 else np.nan
    )

    overall_results.append({
        "strategy": name,
        "n_samples": len(available),
        "mapping_bp": total_mapping,
        "alignment_bp": total_align,
        "difference_bp": total_align - total_mapping,
        "relative_difference_pct": overall_change,
        "median_sample_change_pct": relative.median(),
        "alignment_better_samples": int(
            (difference > 0).sum()
        ),
        "mapping_better_samples": int(
            (difference < 0).sum()
        ),
        "equal_samples": int(
            (difference == 0).sum()
        ),
    })

relative_data = pd.concat(
    relative_frames,
    ignore_index=True
)

overall_data = pd.DataFrame(overall_results)


# ==========================================
# FIGURE 5:
# RELATIVE DIFFERENCE PER SAMPLE
# ==========================================

fig, ax = plt.subplots(figsize=(10, 5))

add_double_header(fig, "Effect of alignment on correct flank recovery")

width = 0.24

relative_pivot = relative_data.pivot(
    index="sample",
    columns="strategy",
    values="relative_difference_pct"
).reindex(
    index=SAMPLE_ORDER,
    columns=list(PAIRS)
)

for i, name in enumerate(PAIRS):

    offset = (
        i - (len(PAIRS) - 1) / 2
    ) * width

    ax.bar(
        x + offset,
        relative_pivot[name],
        width=width,
        label=name,
        color=STRATEGY_COLORS[name],
        edgecolor="white",
        linewidth=0.4,
        zorder=3
    )

ax.axhline(
    0,
    color="#555555",
    linewidth=0.9
)

format_sample_axis(
    ax,
    "Change in correct flank recovery (%)"
)

ax.legend(
    loc="lower center",
    bbox_to_anchor=(0.5, 1.02),
    ncol=4,
    frameon=False,
    columnspacing=1.8
)

fig.tight_layout(rect=[0, 0, 1, 0.85])

save_figure(
    fig,
    "relative_correct_flank_per_sample"
)


# ==========================================
# FIGURE 6:
# OVERALL RELATIVE DIFFERENCE
# ==========================================

fig, ax = plt.subplots(figsize=(8, 4.5))

values = overall_data["relative_difference_pct"]

y = np.arange(len(PAIRS))

bars = ax.barh(
    y,
    values,
    height=0.55,
    color=[
        STRATEGY_COLORS[name]
        for name in overall_data["strategy"]
    ],
    edgecolor="white",
    linewidth=0.4,
    zorder=3
)

ax.set_yticks(y)

ax.set_yticklabels([
    f"{row.strategy} (n = {row.n_samples})"
    for row in overall_data.itertuples()
])

ax.invert_yaxis()

ax.axvline(
    0,
    color="#555555",
    linewidth=0.9
)

ax.set_xlabel(
    "Change in total correct flank recovery (%)"
)

add_double_header(fig, "Overall effect of including alignment")

ax.set_axisbelow(True)

ax.grid(
    axis="x",
    linestyle="--",
    linewidth=0.6,
    alpha=0.25
)

ax.bar_label(
    bars,
    labels=[f"{v:+.2f}%" for v in values],
    padding=5,
    fontsize=10
)

ax.margins(x=0.25)

fig.tight_layout(rect=[0, 0, 1, 0.85])

save_figure(
    fig,
    "overall_relative_correct_flank"
)


# ==========================================
# PAIRED LOCUS-LEVEL ANALYSIS
# ==========================================

locus_results = []
paired_frames = []

for name, (mapping, align) in PAIRS.items():

    available = paired_samples[name]

    mapping_loci = loci[
        (loci["strategy"] == mapping)
        & loci["sample"].isin(available)
    ]

    align_loci = loci[
        (loci["strategy"] == align)
        & loci["sample"].isin(available)
    ]

    paired = mapping_loci.merge(
        align_loci,
        on=["sample", "biological_locus"],
        suffixes=("_mapping", "_align"),
        how="outer",
        indicator=True,
        validate="one_to_one"
    )

    shared = paired[
        paired["_merge"] == "both"
    ].copy()

    if shared.empty:
        raise ValueError(
            f"No shared biological loci for {name}"
        )

    shared["difference_bp"] = (
        shared["total_placed_bp_align"]
        - shared["total_placed_bp_mapping"]
    )
    d = shared["difference_bp"]

    n = len(shared)

    mapping_better = int((d < 0).sum())
    equal = int((d == 0).sum())
    align_better = int((d > 0).sum())

    locus_results.append({
        "strategy": name,
        "n_samples": len(available),
        "shared_loci": n,

        "mapping_only_loci": int(
            (paired["_merge"] == "left_only").sum()
        ),

        "alignment_only_loci": int(
            (paired["_merge"] == "right_only").sum()
        ),

        "mapping_better": mapping_better,
        "equal": equal,
        "alignment_better": align_better,

        "mapping_better_pct":
            100 * mapping_better / n,

        "equal_pct":
            100 * equal / n,

        "alignment_better_pct":
            100 * align_better / n,

        "mean_difference_bp": d.mean(),
        "median_difference_bp": d.median(),
    })

    shared["comparison"] = name

    paired_frames.append(shared[[
        "comparison",
        "sample",
        "biological_locus",
        "total_placed_bp_mapping",
        "total_placed_bp_align",
        "difference_bp"
    ]])

locus_summary = pd.DataFrame(locus_results)

paired_data = pd.concat(
    paired_frames,
    ignore_index=True
)


# ==========================================
# FIGURE 7:
# PAIRED LOCUS OUTCOMES
# ==========================================

fig, ax = plt.subplots(figsize=(9, 4.5))

y = np.arange(len(PAIRS))

left = np.zeros(len(PAIRS))

outcomes = [
    (
        "mapping_better_pct",
        "Mapping better",
        "#759BBF"
    ),

    (
        "equal_pct",
        "Equal correct bp",
        "#B8B8BD"
    ),

    (
        "alignment_better_pct",
        "Mapping + alignment better",
        "#C49B36"
    ),
]

for column, label, color in outcomes:

    values = locus_summary[column].to_numpy()

    ax.barh(
        y,
        values,
        left=left,
        height=0.55,
        color=color,
        label=label,
        edgecolor="white",
        linewidth=0.5
    )

    for i, value in enumerate(values):

        if value >= 5:

            ax.text(
                left[i] + value / 2,
                y[i],
                f"{value:.1f}%",
                ha="center",
                va="center",
                fontsize=10,
                color="#222222"
            )

    left += values

ax.set_yticks(y)

ax.set_yticklabels([
    f"{row.strategy} (n = {row.shared_loci})"
    for row in locus_summary.itertuples()
])

ax.invert_yaxis()

ax.set_xlim(0, 100)

ax.set_xlabel(
    "Proportion of shared biological ARG loci (%)"
)

add_double_header(fig, "Effect of alignment on individual ARG loci")

ax.legend(
    loc="lower center",
    bbox_to_anchor=(0.5, 1.02),
    ncol=3,
    frameon=False
)

fig.tight_layout(rect=[0, 0, 1, 0.85])

save_figure(
    fig,
    "paired_locus_outcomes"
)


# ==========================================
# SUMMARY OF SEQUENCE CORRECTNESS
# ==========================================

correctness_results = []

for name, (mapping, align) in PAIRS.items():

    available = paired_samples[name]

    for strategy in [mapping, align]:

        subset = data[
            (data["strategy"] == strategy)
            & data["sample"].isin(available)
        ]

        raw = subset["raw_bp_scored_loci"].sum()

        exact = subset["exact_bp_scored_loci"].sum()

        placed = subset["placed_bp_scored_loci"].sum()

        correctness_results.append({
            "strategy": name,

            "recruitment_method": (
                "Mapping"
                if strategy == mapping
                else "Mapping + alignment"
            ),

            "n_samples": len(available),

            "scored_loci":
                subset["scored_biological_loci"].sum(),

            "raw_bp": raw,

            "correct_bp": placed,

            "placed_bp": placed,

            "exact_bp": exact,

            "unplaced_bp": raw - placed,

            "placed_not_exact_bp": placed - exact,

            "correct_fraction_pct":
                100 * placed / raw
                if raw > 0 else np.nan,

            "nucleotide_accuracy_pct":
                100 * exact / placed
                if placed > 0 else np.nan,

            "exact_fraction_of_raw_pct":
                100 * exact / raw
                if raw > 0 else np.nan
        })

correctness_summary = pd.DataFrame(
    correctness_results
)


# ==========================================
# EXPORT UNDERLYING DATA
# ==========================================

data.to_csv(
    OUTPUT / "plot_data.tsv",
    sep="\t",
    index=False
)

relative_data.to_csv(
    OUTPUT / "relative_change_per_sample.tsv",
    sep="\t",
    index=False
)

overall_data.to_csv(
    OUTPUT / "overall_relative_change.tsv",
    sep="\t",
    index=False
)

locus_summary.to_csv(
    OUTPUT / "paired_locus_summary.tsv",
    sep="\t",
    index=False
)

paired_data.to_csv(
    OUTPUT / "paired_locus_data.tsv",
    sep="\t",
    index=False
)

correctness_summary.to_csv(
    OUTPUT / "correctness_summary.tsv",
    sep="\t",
    index=False
)


# ==========================================
# PRINT RESULTS
# ==========================================

print("\n=== Overall effect of alignment ===")

print(
    overall_data.round(3).to_string(index=False)
)

print("\n=== Paired locus outcomes ===")

print(
    locus_summary.round(3).to_string(index=False)
)

print("\n=== Sequence correctness ===")

print(
    correctness_summary.round(3).to_string(index=False)
)

print("\nAll plots generated successfully.")

print(f"Output directory: {OUTPUT}")
