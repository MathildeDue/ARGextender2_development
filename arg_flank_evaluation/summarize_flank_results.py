#!/usr/bin/env python3

import pandas as pd

INPUT = "dev_flank_evaluation/summary.tsv"
OUTPUT = "dev_flank_evaluation/strategy_comparison.tsv"

df = pd.read_csv(INPUT, sep="\t")

# Calculate mean flank length per accepted ARG hit
df["mean_flank_per_hit"] = (
    df["all_total_bp"] / df["hits_all"].replace(0, float("nan"))
)

# Fraction of accepted hits classified as complete
df["complete_fraction"] = (
    df["hits_complete"] / df["hits_all"].replace(0, float("nan"))
)

summary = (
    df.groupby("strategy")
    .agg(
        samples=("sample", "nunique"),
        median_total_flank_bp=("all_total_bp", "median"),
        median_flank_per_hit_bp=("mean_flank_per_hit", "median"),
        median_arg_hits=("hits_all", "median"),
        median_complete_fraction=("complete_fraction", "median"),
    )
    .reset_index()
    .sort_values("median_total_flank_bp", ascending=False)
)

summary.to_csv(OUTPUT, sep="\t", index=False)

print(summary.to_string(index=False, float_format=lambda x: f"{x:,.1f}"))
print(f"\nSaved: {OUTPUT}")
