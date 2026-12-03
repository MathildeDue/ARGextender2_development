from pathlib import Path

import pandas as pd
import numpy as np

# ==========================================
# CONFIGURATION
# ==========================================

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent.parent

INPUT = (
    REPO_ROOT
    / "runs/cami/simple_toy_human_gut/simple.tsv"
)

OUTPUT = SCRIPT_DIR / "figures" / "extension_strategies"

SAMPLES = [0, 2, 3, 4, 6, 12, 15, 18]

STRATEGIES = [
    "A-scaffold",
    "A-scaffold-sasm-k25",
    "B3-graph-bandage",
    "B3-graph-bandage-sasm-k25",
    "C",
    "C-sasm-k25",
]

LABELS = {
    "A-scaffold":
        "A scaffold (mapping + alignment)",

    "A-scaffold-sasm-k25":
        "A scaffold (mapping)",

    "B3-graph-bandage":
        "B3 graph (mapping + alignment)",

    "B3-graph-bandage-sasm-k25":
        "B3 graph (mapping)",

    "C":
        "C (mapping + alignment)",

    "C-sasm-k25":
        "C (mapping)",
}

OUTPUT.mkdir(parents=True, exist_ok=True)

# ==========================================
# LOAD DATA
# ==========================================

INPUT_TRUSTED = (
    REPO_ROOT
    / "runs/cami/trusted_contigs_plot/"
    "simple_metrics_with_B3_corrected.tsv"
)

df = pd.read_csv(INPUT, sep="\t")
df_trusted = pd.read_csv(INPUT_TRUSTED, sep="\t")

# Keep successful runs from the initial experiments
df = df[df["status"] == "ok"].copy()

df["source"] = "Initial extension experiments"

# Extract A-scaffold mapping-only measurements
a_scaffold_mapping = df_trusted[
    df_trusted["strategy"] == "A-scaffold-sasm-k25"
].copy()

a_scaffold_mapping["source"] = (
    "Trusted-contigs experiments"
)

print("\n=== A-scaffold mapping measurements ===")

print(
    a_scaffold_mapping[
        ["sample", "strategy", "recruitment",
         "wall_h", "peak_gb", "status"]
    ].to_string(index=False)
)

# Combine the two datasets
df = pd.concat(
    [df, a_scaffold_mapping],
    ignore_index=True
)

sample_order = [
    f"sample_{n}" for n in SAMPLES
]

data = df[
    df["strategy"].isin(STRATEGIES)
    & df["sample"].isin(sample_order)
].copy()

# Validate runtime measurements
data["wall_h"] = pd.to_numeric(
    data["wall_h"],
    errors="coerce"
)

invalid = (
    ~np.isfinite(data["wall_h"])
    | (data["wall_h"] <= 0)
)

if invalid.any():
    raise ValueError(
        "Invalid runtime measurements:\n"
        + data.loc[invalid].to_string()
    )

# Check for duplicated measurements
duplicates = data.duplicated(
    subset=["sample", "strategy"],
    keep=False
)

if duplicates.any():
    raise ValueError(
        "Duplicated measurements:\n"
        + data.loc[duplicates].to_string()
    )
# ==========================================
# CHECK AVAILABLE CONFIGURATIONS
# ==========================================

print("\n=== Available configurations ===")

counts = data.groupby("strategy")["sample"].nunique()

print(
    counts.reindex(
        STRATEGIES,
        fill_value=0
    ).to_string()
)

for strategy in STRATEGIES:

    if strategy not in data["strategy"].values:

        print(f"\nWARNING: Missing {strategy}")

# ==========================================
# SAMPLE-LEVEL RUNTIME TABLE
# ==========================================

runtime = data.pivot(
    index="sample",
    columns="strategy",
    values="wall_h"
).reindex(
    index=sample_order,
    columns=STRATEGIES
)

runtime = runtime.rename(columns=LABELS)

print("\n=== Wall-clock time per sample (h) ===\n")

print(
    runtime.round(2).to_string(
        na_rep="Missing"
    )
)

# ==========================================
# SUMMARY STATISTICS
# ==========================================

summary = data.groupby("strategy").agg(
    n_samples=("sample", "nunique"),
    median_wall_h=("wall_h", "median"),
    mean_wall_h=("wall_h", "mean"),
    min_wall_h=("wall_h", "min"),
    max_wall_h=("wall_h", "max"),
    median_peak_gb=("peak_gb", "median"),
).reindex(STRATEGIES)

summary = summary.rename(index=LABELS)

print("\n=== Descriptive runtime summary ===\n")

print(
    summary.round(2).to_string(
        na_rep="Missing"
    )
)

# ==========================================
# MATCHED RECRUITMENT COMPARISONS
# ==========================================

COMPARISONS = [
    (
        "A scaffold",
        "A-scaffold-sasm-k25",
        "A-scaffold"
    ),
    (
        "B3 graph",
        "B3-graph-bandage-sasm-k25",
        "B3-graph-bandage"
    ),
    (
        "C",
        "C-sasm-k25",
        "C"
    ),
]

for name, mapping, alignment in COMPARISONS:

    print(f"\n=== {name}: shared samples ===")

    paired = data[
        data["strategy"].isin([
            mapping,
            alignment
        ])
    ].pivot(
        index="sample",
        columns="strategy",
        values="wall_h"
    ).reindex(
        index=sample_order,
        columns=[mapping, alignment]
    ).dropna()

    if paired.empty:

        print("No matched runtime measurements available.")
        continue

    paired.columns = [
        "Mapping",
        "Mapping + alignment"
    ]

    print(paired.round(2).to_string())

    print(f"\nShared samples: {len(paired)}")

    print(
        f"Median mapping: "
        f"{paired['Mapping'].median():.2f} h"
    )

    print(
        f"Median mapping + alignment: "
        f"{paired['Mapping + alignment'].median():.2f} h"
    )

# ==========================================
# EXPORT RESULTS
# ==========================================

runtime.to_csv(
    OUTPUT / "descriptive_runtime_per_sample.tsv",
    sep="\t",
    na_rep="NA"
)

summary.to_csv(
    OUTPUT / "descriptive_runtime_summary.tsv",
    sep="\t",
    na_rep="NA"
)

print(f"\nResults saved to: {OUTPUT}")