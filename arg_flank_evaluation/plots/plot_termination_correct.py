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

ROOT = SCRIPT_DIR.parent / "termination_evaluation"

INPUT_FILE = ROOT / "scored" / "combined_flank_summary.tsv"

OUTPUT = SCRIPT_DIR / "figures" / "termination"

SAMPLES = [0, 2, 3, 4, 6, 12, 15, 18]

STRATEGIES = [
    "A-scaffold-r15",
    "A-scaffold-final",
    "B-graph-r15",
    "B-graph-final",
]

LABELS = {
    "A-scaffold-r15": "A scaffold (round 15)",
    "A-scaffold-final": "A scaffold (min-growth 2%)",
    "B-graph-r15": "B graph (round 15)",
    "B-graph-final": "B graph (min-growth 2%)",
}

COLORS = {
    "A-scaffold-r15":   "#A3BAD5",
    "A-scaffold-final": "#759BBF",
    "B-graph-r15":      "#E6A4C9",
    "B-graph-final":    "#D878AD",
}

METRIC = "placed_bp_scored_loci"

FILENAME = "correct_flank_bp_round15_vs_final"

OUTPUT.mkdir(parents=True, exist_ok=True)

sample_order = [f"sample_{n}" for n in SAMPLES]


# ==========================================
# LOAD DATA
# ==========================================

if not INPUT_FILE.is_file():
    raise FileNotFoundError(
        f"Missing evaluation file: {INPUT_FILE}"
    )

data = pd.read_csv(INPUT_FILE, sep="\t")

data = data[
    (data["arg_class"] == "all")
    & data["strategy"].isin(STRATEGIES)
    & data["sample"].isin(sample_order)
].copy()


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
        f"Missing or duplicated configurations:\n{counts}"
    )

if METRIC not in data.columns:
    raise ValueError(f"Missing metric: {METRIC}")

if not np.isfinite(data[METRIC]).all():
    raise ValueError(
        f"Missing or invalid values in {METRIC}"
    )

if (data[METRIC] < 0).any():
    raise ValueError(
        f"Negative values in {METRIC}"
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
# PREPARE DATA
# ==========================================

pivot = data.pivot(
    index="sample",
    columns="strategy",
    values=METRIC
).reindex(
    index=sample_order,
    columns=STRATEGIES
)


# ==========================================
# CREATE GROUPED BAR PLOT
# ==========================================

fig, ax = plt.subplots(figsize=(12, 5))

for i, strategy in enumerate(STRATEGIES):

    offset = (
        i - (len(STRATEGIES) - 1) / 2
    ) * width

    values = pivot[strategy] / 1e6

    ax.bar(
        x + offset,
        values,
        width=width,
        label=LABELS[strategy],
        color=COLORS[strategy],
        edgecolor="white",
        linewidth=0.4,
        zorder=3,
    )


# ------------------------------------------
# Axes
# ------------------------------------------

ax.set_xticks(x)
ax.set_xticklabels(SAMPLES)

ax.set_xlabel("CAMI sample")
ax.set_ylabel("Correct flank recovery (Mbp)")

ax.set_xlim(-0.5, len(SAMPLES) - 0.5)
ax.set_ylim(bottom=0)


# ------------------------------------------
# Grid
# ------------------------------------------

ax.set_axisbelow(True)

ax.grid(
    axis="y",
    linestyle="--",
    linewidth=0.6,
    alpha=0.25
)


# ------------------------------------------
# Header
# ------------------------------------------

fig.suptitle(
    "Correct flank recovery across CAMI samples",
    fontsize=16,
    fontweight="normal",
    y=0.97
)

fig.text(
    0.5,
    0.90,
    "Round 15 and final recruitment round",
    ha="center",
    va="center",
    fontsize=11,
    color="#555555"
)


# ------------------------------------------
# Legend
# ------------------------------------------

handles, labels = ax.get_legend_handles_labels()

fig.legend(
    handles,
    labels,
    loc="upper center",
    bbox_to_anchor=(0.5, 0.86),
    ncol=4,
    frameon=False,
    columnspacing=1.5
)


# ------------------------------------------
# Figure layout
# ------------------------------------------

fig.subplots_adjust(
    left=0.09,
    right=0.98,
    bottom=0.12,
    top=0.79
)


# ------------------------------------------
# Save figures
# ------------------------------------------

fig.savefig(
    OUTPUT / f"{FILENAME}.png",
    dpi=300,
    bbox_inches="tight"
)

fig.savefig(
    OUTPUT / f"{FILENAME}.pdf",
    bbox_inches="tight"
)

plt.close(fig)

print(f"\nSaved: {FILENAME}.png")
print(f"Saved: {FILENAME}.pdf")


# ==========================================
# PER-SAMPLE CORRECT FLANK RECOVERY
# ==========================================

print("\n=== CORRECT FLANK RECOVERY (BP) ===")

print(pivot.to_string())


# ==========================================
# PER-SAMPLE IMPROVEMENT
# ==========================================

improvements = pd.DataFrame(index=sample_order)

for strategy in ["A-scaffold", "B-graph"]:

    before = pivot[f"{strategy}-r15"]
    after = pivot[f"{strategy}-final"]

    improvements[f"{strategy}_gain_bp"] = (
        after - before
    )

    improvements[f"{strategy}_gain_pct"] = (
        100 * (after / before.replace(0, np.nan) - 1)
    )

print("\n=== ADDITIONAL CORRECT FLANK RECOVERY ===")

print(improvements.round(2).to_string())


# ==========================================
# OVERALL FLANK RECOVERY SUMMARY
# ==========================================

summary = data.groupby("strategy")[
    [
        "raw_bp_scored_loci",
        "placed_bp_scored_loci",
        "exact_bp_scored_loci",
        "scored_biological_loci",
    ]
].sum().reindex(STRATEGIES)

summary["placed_fraction_pct"] = (
    100
    * summary["placed_bp_scored_loci"]
    / summary["raw_bp_scored_loci"].replace(0, np.nan)
)

summary["nucleotide_accuracy_pct"] = (
    100
    * summary["exact_bp_scored_loci"]
    / summary["placed_bp_scored_loci"].replace(0, np.nan)
)

print("\n=== OVERALL FLANK RECOVERY SUMMARY ===")

print(summary.round(4).to_string())


# ==========================================
# PAIRWISE DESCRIPTIVE COMPARISONS
# ==========================================

COMPARISONS = [
    (
        "A-scaffold-r15",
        "A-scaffold-final",
    ),
    (
        "B-graph-r15",
        "B-graph-final",
    ),
    (
        "A-scaffold-r15",
        "B-graph-r15",
    ),
    (
        "A-scaffold-final",
        "B-graph-final",
    ),
]

comparison_rows = []

print("\n=== CORRECT FLANK RECOVERY COMPARISONS ===")

for baseline, alternative in COMPARISONS:

    before = pivot[baseline]
    after = pivot[alternative]

    differences = after - before

    total_before = before.sum()
    total_after = after.sum()

    total_difference = total_after - total_before

    relative_change = (
        100 * (total_after / total_before - 1)
        if total_before > 0 else np.nan
    )

    print(f"\n--- {LABELS[alternative]} "
          f"vs. {LABELS[baseline]} ---")

    print(f"Baseline: {total_before:,.0f} bp")
    print(f"Alternative: {total_after:,.0f} bp")

    print(
        f"Total difference: "
        f"{total_difference:+,.0f} bp"
    )

    print(
        f"Relative change: "
        f"{relative_change:+.2f}%"
    )

    print(
        f"Samples improved: "
        f"{(differences > 0).sum()}/{len(SAMPLES)}"
    )

    print(
        f"Samples reduced: "
        f"{(differences < 0).sum()}/{len(SAMPLES)}"
    )

    print(
        f"Samples unchanged: "
        f"{(differences == 0).sum()}/{len(SAMPLES)}"
    )

    comparison_rows.append({
        "baseline": baseline,
        "alternative": alternative,
        "baseline_placed_bp": total_before,
        "alternative_placed_bp": total_after,
        "difference_bp": total_difference,
        "relative_change_pct": relative_change,
        "samples_improved": int((differences > 0).sum()),
        "samples_reduced": int((differences < 0).sum()),
        "samples_unchanged": int((differences == 0).sum()),
    })


# ==========================================
# SAVE SUMMARY TABLES
# ==========================================

data.to_csv(
    OUTPUT / "termination_correct_flank_plot_data.tsv",
    sep="\t",
    index=False
)

pivot.to_csv(
    OUTPUT / "termination_correct_flank_per_sample.tsv",
    sep="\t"
)

improvements.to_csv(
    OUTPUT / "termination_correct_flank_improvements.tsv",
    sep="\t"
)

summary.to_csv(
    OUTPUT / "termination_correct_flank_summary.tsv",
    sep="\t"
)

pd.DataFrame(comparison_rows).to_csv(
    OUTPUT / "termination_correct_flank_comparisons.tsv",
    sep="\t",
    index=False
)

print("\nAll results saved to:", OUTPUT)
