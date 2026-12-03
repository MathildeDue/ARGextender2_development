from pathlib import Path

import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ==========================================
# CONFIGURATION
# ==========================================

# ==========================================
# CONFIGURATION
# ==========================================

SCRIPT_DIR = Path(__file__).resolve().parent

BASE = Path(
    "/hpc/projects/2026/unseenbio/ARGextender"
    "/cami_pilot/termination_analysis"
)

PER_ROUND = BASE / "per_round.tsv"
PER_SAMPLE = BASE / "per_sample.tsv"

OUTPUT = SCRIPT_DIR / "figures" / "termination"
OUTPUT.mkdir(parents=True, exist_ok=True)

SAMPLE_TO_PLOT = 0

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

# ==========================================
# LOAD DATA
# ==========================================

round_data = pd.read_csv(PER_ROUND, sep="\t")
sample_data = pd.read_csv(PER_SAMPLE, sep="\t")

# ------------------------------------------
# Normalize sample naming if needed
# ------------------------------------------

def normalize_sample(value):
    s = str(value)
    if s.startswith("sample_"):
        return int(s.split("_")[1])
    return int(s)

round_data["sample_num"] = round_data["sample"].map(normalize_sample)
sample_data["sample_num"] = sample_data["sample"].map(normalize_sample)

# ==========================================
# VALIDATE REQUIRED COLUMNS
# ==========================================

required_round_cols = {
    "strategy",
    "sample",
    "round",
    "flank_bp",
    "flank_growth_pct",
}

required_sample_cols = {
    "strategy",
    "sample",
    "rounds",
}

missing_round = required_round_cols - set(round_data.columns)
missing_sample = required_sample_cols - set(sample_data.columns)

if missing_round:
    raise ValueError(f"Missing columns in per_round.tsv: {missing_round}")

if missing_sample:
    raise ValueError(f"Missing columns in per_sample.tsv: {missing_sample}")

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

# ==========================================
# FILTER SAMPLE 0
# ==========================================

sample0 = round_data[
    round_data["sample_num"] == SAMPLE_TO_PLOT
].copy()

sample0 = sample0[
    sample0["strategy"].isin(STRATEGIES)
].copy()

# ==========================================
# 1. FLANK BP ACROSS ROUNDS
# ==========================================

fig, ax = plt.subplots(figsize=(8, 5))

for strategy in STRATEGIES:
    df = (
        sample0[sample0["strategy"] == strategy]
        .dropna(subset=["flank_bp"])
        .sort_values("round")
    )

    ax.plot(
        df["round"],
        df["flank_bp"] / 1e6,
        marker="o",
        linewidth=2,
        markersize=4,
        color=COLORS[strategy],
        label=LABELS[strategy],
    )

ax.set_xlabel("Recruitment round")
ax.set_ylabel("Total flank recovery (Mbp)")

fig.suptitle(
    "Total flank recovery across recruitment rounds",
    fontsize=16,
    y=0.97
)

fig.text(
    0.5, 0.90,
    "CAMI sample 0",
    ha="center",
    va="center",
    fontsize=11,
    color="#555555"
)

ax.grid(axis="y", linestyle="--", linewidth=0.6, alpha=0.25)
ax.set_axisbelow(True)
handles, labels = ax.get_legend_handles_labels()

fig.legend(
    handles,
    labels,
    loc="upper center",
    bbox_to_anchor=(0.5, 0.86),
    ncol=len(labels),
    frameon=False,
    columnspacing=1.5
)

ax.set_xlim(0.5, 21.5)
ax.set_xticks(np.arange(1, 22, 2))
ax.set_ylim(bottom=0)

fig.subplots_adjust(
    left=0.12,
    right=0.98,
    bottom=0.12,
    top=0.79
)

fig.savefig(OUTPUT / "sample0_flank_bp_across_rounds.png", dpi=300, bbox_inches="tight")
fig.savefig(OUTPUT / "sample0_flank_bp_across_rounds.pdf", bbox_inches="tight")
plt.close(fig)

# ==========================================
# 2. FLANK GROWTH ACROSS ROUNDS
# ==========================================

fig, ax = plt.subplots(figsize=(8, 5))

for strategy in STRATEGIES:
    df = sample0[sample0["strategy"] == strategy].sort_values("round").copy()

    # Remove missing growth values
    df = df[pd.notna(df["flank_growth_pct"])]

    ax.plot(
        df["round"],
        df["flank_growth_pct"],
        marker="o",
        linewidth=2,
        markersize=4,
        color=COLORS[strategy],
        label=LABELS[strategy],
    )

ax.axhline(
    2,
    linestyle="--",
    linewidth=1.2,
    color="#666666",
    label="Growth threshold (2%)"
)

ax.set_xlabel("Recruitment round")
ax.set_ylabel("Flank growth per recruitment round (%)")

ax.set_xlim(0.5, 21.5)
ax.set_xticks(np.arange(1, 22, 2))
ax.set_ylim(bottom=0)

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
    "Relative flank growth across recruitment rounds",
    fontsize=16,
    y=0.97
)

fig.text(
    0.5, 0.90,
    "CAMI sample 0",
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
    ncol=3,
    frameon=False,
    columnspacing=1.5
)

# ------------------------------------------
# Layout
# ------------------------------------------

fig.subplots_adjust(
    left=0.12,
    right=0.98,
    bottom=0.12,
    top=0.76
)

fig.savefig(OUTPUT / "sample0_flank_growth_across_rounds.png", dpi=300, bbox_inches="tight")
fig.savefig(OUTPUT / "sample0_flank_growth_across_rounds.pdf", bbox_inches="tight")
plt.close(fig)

# ==========================================
# 3. TERMINATION ROUND ACROSS SAMPLES
# ==========================================

term = sample_data[
    sample_data["strategy"].isin(STRATEGIES)
].copy()

term = term.sort_values(["sample_num", "strategy"])

sample_order = sorted(term["sample_num"].unique())
sample_labels = [str(x) for x in sample_order]

pivot = term.pivot(
    index="sample_num",
    columns="strategy",
    values="rounds"
).reindex(index=sample_order, columns=STRATEGIES)

x = np.arange(len(sample_order))
width = 0.36

fig, ax = plt.subplots(figsize=(10, 5))

for i, strategy in enumerate(STRATEGIES):
    offset = (i - (len(STRATEGIES) - 1) / 2) * width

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

# ------------------------------------------
# Reference line
# ------------------------------------------

ax.axhline(
    15,
    linestyle="--",
    linewidth=1.2,
    color="#666666",
    label="Reference point: 15 rounds"
)

# ------------------------------------------
# Axes
# ------------------------------------------

ax.set_xticks(x)
ax.set_xticklabels(sample_labels)

ax.set_xlabel("CAMI sample")
ax.set_ylabel("Recruitment rounds before termination")

ax.set_xlim(-0.5, len(sample_order) - 0.5)
ax.set_ylim(0, 32)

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
    "Termination rounds across CAMI samples",
    fontsize=16,
    y=0.97
)

fig.text(
    0.5,
    0.90,
    "Growth threshold: 2% per recruitment round; maximum: 30 rounds",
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
    ncol=3,
    frameon=False,
    columnspacing=1.5
)

# ------------------------------------------
# Layout
# ------------------------------------------

fig.subplots_adjust(
    left=0.09,
    right=0.98,
    bottom=0.12,
    top=0.79
)
fig.savefig(OUTPUT / "termination_rounds_across_samples.png", dpi=300, bbox_inches="tight")
fig.savefig(OUTPUT / "termination_rounds_across_samples.pdf", bbox_inches="tight")
plt.close(fig)


# ==========================================
# 4. TOTAL FLANK RECOVERY ACROSS ALL SAMPLES
# ==========================================

fig, ax = plt.subplots(figsize=(12, 5))

sample_order = list(range(20))

PAIRS = [
    ("A-scaffold", "flank_bp_round15"),
    ("A-scaffold", "final_flank_bp"),
    ("B-graph", "flank_bp_round15"),
    ("B-graph", "final_flank_bp"),
]

BAR_COLORS = [
    "#A3BAD5",
    "#759BBF",
    "#E6A4C9",
    "#D878AD",
]

BAR_LABELS = [
    "A scaffold (round 15)",
    "A scaffold (min-growth 2%)",
    "B graph (round 15)",
    "B graph (min-growth 2%)",
]

x = np.arange(len(sample_order))
width = 0.19

for i, (strategy, metric) in enumerate(PAIRS):

    values = (
        sample_data[
            sample_data["strategy"] == strategy
        ]
        .set_index("sample_num")
        .reindex(sample_order)[metric]
    )

    if values.isna().any():
        raise ValueError(
            f"Missing values: {strategy}, {metric}"
        )

    offset = (i - 1.5) * width

    ax.bar(
        x + offset,
        values / 1e6,
        width=width,
        color=BAR_COLORS[i],
        label=BAR_LABELS[i],
        edgecolor="white",
        linewidth=0.4,
        zorder=3,
    )

# ------------------------------------------
# Axes
# ------------------------------------------

ax.set_xticks(x)
ax.set_xticklabels(sample_order)

ax.set_xlabel("CAMI sample")
ax.set_ylabel("Total flank recovery (Mbp)")

ax.set_xlim(-0.5, len(sample_order) - 0.5)
ax.set_ylim(bottom=0)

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
    "Total flank recovery across CAMI samples",
    fontsize=16,
    y=0.97
)

fig.text(
    0.5,
    0.90,
    "Comparison of round 15 and growth-based termination",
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
# Layout
# ------------------------------------------

fig.subplots_adjust(
    left=0.09,
    right=0.98,
    bottom=0.12,
    top=0.79
)

# ------------------------------------------
# Save
# ------------------------------------------

fig.savefig(
    OUTPUT / "total_flank_recovery_all_samples.png",
    dpi=300,
    bbox_inches="tight"
)

fig.savefig(
    OUTPUT / "total_flank_recovery_all_samples.pdf",
    bbox_inches="tight"
)

plt.close(fig)

print("Saved figures to:", OUTPUT)
