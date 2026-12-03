from pathlib import Path
from itertools import product

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt

from scipy.stats import (
    ttest_1samp,
    rankdata,
    shapiro,
    probplot,
    t
)

# ==========================================
# CONFIGURATION
# ==========================================

SCRIPT_DIR = Path(__file__).resolve().parent

INPUT = (
    SCRIPT_DIR.parent.parent
    / "runs"
    / "cami"
    / "perl_vs_ascaffold_timing_20261125"
    / "per_run.tsv"
)

OUTPUT = (
    SCRIPT_DIR / "results" / "perl_vs_python"
)

OUTPUT.mkdir(parents=True, exist_ok=True)

SAMPLES = [0, 2, 3, 4, 6, 12, 15, 18]

STRATEGIES = [
    "Perl-fixed15",
    "A-scaffold"
]

sample_order = [
    f"sample_{n}" for n in SAMPLES
]

# ==========================================
# STATISTICAL FUNCTIONS
# ==========================================

def exact_wilcoxon(differences):

    d = np.asarray(differences, dtype=float)
    d = d[d != 0]

    if len(d) == 0:
        return 1.0

    ranks = rankdata(np.abs(d))

    observed = abs(
        np.sum(ranks * np.sign(d))
    )

    distribution = np.array([
        abs(np.dot(ranks, signs))
        for signs in product(
            [-1, 1], repeat=len(d)
        )
    ])

    return np.mean(
        distribution >= observed - 1e-12
    )


def paired_t_test(differences):

    d = np.asarray(differences, dtype=float)

    n = len(d)
    mean = np.mean(d)
    sd = np.std(d, ddof=1)

    if sd == 0:

        if mean == 0:
            return 1.0, 0.0, 0.0

        return np.nan, np.nan, np.nan

    se = sd / np.sqrt(n)

    p = ttest_1samp(
        d, popmean=0
    ).pvalue

    margin = t.ppf(
        0.975, df=n - 1
    ) * se

    return p, mean - margin, mean + margin


# ==========================================
# LOAD DATA
# ==========================================

data = pd.read_csv(INPUT, sep="\t")

data = data[
    data["sample"].isin(sample_order)
    & data["strategy"].isin(STRATEGIES)
].copy()

# ==========================================
# VALIDATE DATA
# ==========================================

if not (data["exit_status"] == 0).all():
    raise ValueError("Failed benchmark runs found")

keys = [
    "sample",
    "strategy",
    "replicate"
]

if data.duplicated(keys).any():
    raise ValueError("Duplicate technical replicates")

expected = pd.MultiIndex.from_product(
    [sample_order, STRATEGIES, ["rep1", "rep2"]],
    names=keys
)

actual = pd.MultiIndex.from_frame(data[keys])

if set(actual) != set(expected):
    raise ValueError(
        "Missing or unexpected timing replicates"
    )

for column in ["user_seconds", "system_seconds"]:

    data[column] = pd.to_numeric(
        data[column], errors="raise"
    )

    if not np.isfinite(data[column]).all():
        raise ValueError(f"Invalid values in {column}")

    if (data[column] < 0).any():
        raise ValueError(f"Negative values in {column}")

# ==========================================
# CALCULATE CPU TIME
# ==========================================

data["cpu_minutes"] = (
    data["user_seconds"]
    + data["system_seconds"]
) / 60

# Average the technical replicates within
# each sample and implementation.

sample_means = (
    data.groupby(["sample", "strategy"])
    ["cpu_minutes"]
    .mean()
    .unstack()
    .reindex(
        index=sample_order,
        columns=STRATEGIES
    )
)

perl = sample_means["Perl-fixed15"]

python = sample_means["A-scaffold"]

# Positive difference = higher CPU time
# for the Python implementation.

differences = python - perl

sample_means["difference_min"] = differences

sample_means["relative_change_pct"] = (
    100 * differences / perl
)

# ==========================================
# STATISTICAL TESTS
# ==========================================

shapiro_stat, shapiro_p = shapiro(
    differences
)

t_p, ci_low, ci_high = paired_t_test(
    differences
)

wilcoxon_p = exact_wilcoxon(
    differences
)

# ==========================================
# SUMMARIZE RESULTS
# ==========================================

results = pd.DataFrame([{

    "comparison": "Perl vs Python",

    "n_samples": len(differences),

    "mean_cpu_min_perl":
        perl.mean(),

    "mean_cpu_min_python":
        python.mean(),

    "relative_change_pct":
        100 * (python.mean() - perl.mean())
        / perl.mean(),

    "mean_paired_difference_min":
        differences.mean(),

    "median_paired_difference_min":
        differences.median(),

    "ci95_lower_min": ci_low,

    "ci95_upper_min": ci_high,

    "positive_samples":
        int((differences > 0).sum()),

    "negative_samples":
        int((differences < 0).sum()),

    "zero_samples":
        int((differences == 0).sum()),

    "shapiro_statistic": shapiro_stat,

    "shapiro_p": shapiro_p,

    "t_test_p": t_p,

    "wilcoxon_p": wilcoxon_p,

}])

# ==========================================
# Q-Q PLOT
# ==========================================

fig, ax = plt.subplots(figsize=(5, 5))

probplot(
    differences,
    dist="norm",
    plot=ax
)

ax.set_title(
    "Q–Q plot of paired CPU time differences"
)

ax.set_xlabel(
    "Theoretical normal quantiles"
)

ax.set_ylabel(
    "Observed paired differences (min)"
)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

fig.tight_layout()

fig.savefig(
    OUTPUT / "cpu_qq_plot.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

# ==========================================
# SAVE RESULTS
# ==========================================

sample_means.to_csv(
    OUTPUT / "cpu_per_sample.tsv",
    sep="\t"
)

results.to_csv(
    OUTPUT / "cpu_statistics.tsv",
    sep="\t",
    index=False
)

# ==========================================
# PRINT RESULTS
# ==========================================

print("\n=== SAMPLE-LEVEL CPU TIME ===")

print(
    sample_means.round(4).to_string()
)

print("\n=== STATISTICAL RESULTS ===")

print(
    results.T.round(6).to_string(header=False)
)

print(f"\nResults saved to: {OUTPUT}")
