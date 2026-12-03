from pathlib import Path
import pandas as pd
import numpy as np

from scipy.stats import (
    ttest_rel,
    ttest_1samp,
    wilcoxon,
    t
)

# ==========================================
# CONFIGURATION
# ==========================================

SCRIPT_DIR = Path(__file__).resolve().parent

ROOT = SCRIPT_DIR.parent / "correct_flank_all_strategies"
OUTPUT = SCRIPT_DIR / "results"

SAMPLES = [0, 2, 3, 4, 6, 12, 15, 18]

METRIC = "total_exact_bp"

# Strategy A - Strategy B
# Positive difference = improvement using A

COMPARISONS = {
    "graph_vs_scaffold_mapping": (
        "A-graph-bandage_mapping-k25",
        "A-scaffold_mapping-k25"
    ),

    "graph_vs_scaffold_align": (
        "A-graph-bandage_align",
        "A-scaffold_align"
    ),

    "recruitment_scaffold": (
        "A-scaffold_align",
        "A-scaffold_mapping-k25"
    ),

    "recruitment_A_graph": (
        "A-graph-bandage_align",
        "A-graph-bandage_mapping-k25"
    ),

    "recruitment_B3_graph": (
        "B3-graph-bandage_align",
        "B3-graph-bandage_mapping-k25"
    ),

    "B3_vs_A_mapping": (
        "B3-graph-bandage_mapping-k25",
        "A-graph-bandage_mapping-k25"
    ),

    "B3_vs_A_align": (
        "B3-graph-bandage_align",
        "A-graph-bandage_align"
    ),
    
    "python_vs_perl": (
        "A-scaffold_align",
        "Perl-fixed15_align"
    ),
}

OUTPUT.mkdir(parents=True, exist_ok=True)

# ==========================================
# LOAD DATA
# ==========================================

frames = []

for n in SAMPLES:

    path = ROOT / f"sample_{n}" / "per_locus.tsv"

    if not path.is_file():
        raise FileNotFoundError(path)

    df = pd.read_csv(path, sep="\t")
    frames.append(df)

data = pd.concat(frames, ignore_index=True)

required_strategies = {
    strategy
    for pair in COMPARISONS.values()
    for strategy in pair
}

data = data[
    data["strategy"].isin(required_strategies)
].copy()

# ==========================================
# VALIDATE DATA
# ==========================================

keys = [
    "sample",
    "strategy",
    "biological_locus"
]

if data.duplicated(keys).any():
    raise ValueError("Duplicate biological loci found")

if data[METRIC].isna().any():
    raise ValueError("Missing flank bp values")

if not np.isfinite(data[METRIC]).all():
    raise ValueError("Non-finite flank bp values")

if (data[METRIC] < 0).any():
    raise ValueError("Negative flank bp values")

if not (data["assignment_status"] == "matched").all():
    raise ValueError("Unmatched locus assignments found")

expected = [f"sample_{n}" for n in SAMPLES]

counts = pd.crosstab(
    data["sample"],
    data["strategy"]
).reindex(
    index=expected,
    columns=sorted(required_strategies),
    fill_value=0
)

if (counts == 0).any().any():
    raise ValueError(
        f"Missing strategy/sample combinations:\n{counts}"
    )

# ==========================================
# HELPER FUNCTIONS
# ==========================================

def confidence_interval(d):

    d = np.asarray(d, dtype=float)

    n = len(d)
    mean = d.mean()
    sd = d.std(ddof=1)
    se = sd / np.sqrt(n)

    margin = t.ppf(0.975, df=n - 1) * se

    return mean - margin, mean + margin


def holm_adjust(pvalues):

    pvalues = np.asarray(pvalues, dtype=float)

    adjusted = np.full(len(pvalues), np.nan)

    valid = np.flatnonzero(np.isfinite(pvalues))
    order = valid[np.argsort(pvalues[valid])]

    m = len(order)
    previous = 0

    for rank, idx in enumerate(order):

        value = min(
            1.0,
            (m - rank) * pvalues[idx]
        )

        previous = max(previous, value)
        adjusted[idx] = previous

    return adjusted


# ==========================================
# PERFORM COMPARISONS
# ==========================================

results = []
sample_results = []

for name, (strategy_a, strategy_b) in COMPARISONS.items():

    print("\n" + "=" * 65)
    print(name)
    print("=" * 65)

    a = data[data["strategy"] == strategy_a]
    b = data[data["strategy"] == strategy_b]

    # --------------------------------------
    # Pair biological loci
    # --------------------------------------

    paired = a.merge(
        b,
        on=["sample", "biological_locus"],
        how="outer",
        suffixes=("_A", "_B"),
        indicator=True,
        validate="one_to_one"
    )

    shared = paired[
        paired["_merge"] == "both"
    ].copy()

    a_only = paired[
        paired["_merge"] == "left_only"
    ]

    b_only = paired[
        paired["_merge"] == "right_only"
    ]

    if set(shared["sample"]) != set(expected):
        raise ValueError(
            f"Missing shared loci for a sample: {name}"
        )

    shared["difference_bp"] = (
        shared[f"{METRIC}_A"]
        - shared[f"{METRIC}_B"]
    )

    d = shared["difference_bp"]

    # --------------------------------------
    # Overall recovery
    # --------------------------------------

    total_a = a[METRIC].sum()
    total_b = b[METRIC].sum()

    overall_difference = total_a - total_b

    relative_difference = (
        100 * overall_difference / total_b
        if total_b > 0 else np.nan
    )

    # --------------------------------------
    # Locus-level paired t-test
    # --------------------------------------

    locus_test = ttest_rel(
        shared[f"{METRIC}_A"],
        shared[f"{METRIC}_B"]
    )

    locus_ci_low, locus_ci_high = (
        confidence_interval(d)
    )

    sd = d.std(ddof=1)

    cohens_dz = (
        d.mean() / sd
        if sd > 0 else np.nan
    )

    # --------------------------------------
    # Sample-level mean locus differences
    # --------------------------------------

    sample_means = (
        shared.groupby("sample")["difference_bp"]
        .mean()
        .reindex(expected)
    )

    # Equivalent to a paired t-test on
    # mean recovery within each sample.

    sample_test = ttest_1samp(
        sample_means,
        popmean=0
    )

    sample_ci_low, sample_ci_high = (
        confidence_interval(sample_means)
    )

    # --------------------------------------
    # Wilcoxon sensitivity analysis
    # --------------------------------------

    if np.all(sample_means == 0):
        wilcoxon_p = 1.0
    else:
        wilcoxon_p = wilcoxon(
            sample_means,
            alternative="two-sided"
        ).pvalue

    # --------------------------------------
    # Save sample-level differences
    # --------------------------------------

    for sample, difference in sample_means.items():

        sample_results.append({
            "comparison": name,
            "sample": sample,
            "mean_locus_difference_bp": difference
        })

    # --------------------------------------
    # Summarize results
    # --------------------------------------

    results.append({

        "comparison": name,

        "strategy_A": strategy_a,
        "strategy_B": strategy_b,

        "total_correct_bp_A": total_a,
        "total_correct_bp_B": total_b,

        "overall_difference_bp":
            overall_difference,

        "overall_difference_pct":
            relative_difference,

        "shared_loci": len(shared),
        "A_only_loci": len(a_only),
        "B_only_loci": len(b_only),

        "A_better_loci": int((d > 0).sum()),
        "B_better_loci": int((d < 0).sum()),
        "equal_loci": int((d == 0).sum()),

        "mean_locus_difference_bp":
            d.mean(),

        "median_locus_difference_bp":
            d.median(),

        "sd_locus_difference_bp":
            sd,

        "cohens_dz":
            cohens_dz,

        "locus_t_statistic":
            locus_test.statistic,

        "locus_t_pvalue":
            locus_test.pvalue,

        "locus_ci_lower_bp":
            locus_ci_low,

        "locus_ci_upper_bp":
            locus_ci_high,

        "n_samples":
            len(sample_means),

        "mean_sample_difference_bp":
            sample_means.mean(),

        "samples_favouring_A":
            int((sample_means > 0).sum()),

        "samples_favouring_B":
            int((sample_means < 0).sum()),

        "sample_t_statistic":
            sample_test.statistic,

        "sample_t_pvalue":
            sample_test.pvalue,

        "sample_ci_lower_bp":
            sample_ci_low,

        "sample_ci_upper_bp":
            sample_ci_high,

        "sample_wilcoxon_pvalue":
            wilcoxon_p,

    })

    # --------------------------------------
    # Print results
    # --------------------------------------

    print(f"Shared loci: {len(shared)}")
    print(f"A only: {len(a_only)}")
    print(f"B only: {len(b_only)}")

    print(f"\nOverall difference: "
          f"{relative_difference:+.3f}%")

    print(f"Mean paired difference: "
          f"{d.mean():+.3f} bp")

    print(f"Median paired difference: "
          f"{d.median():+.3f} bp")

    print(f"\nA better: {(d > 0).sum()}")
    print(f"B better: {(d < 0).sum()}")
    print(f"Equal: {(d == 0).sum()}")

    print("\nLocus-level paired t-test")
    print(f"t = {locus_test.statistic:.4f}")
    print(f"p = {locus_test.pvalue:.6g}")

    print("\nSample-level t-test")
    print(f"t = {sample_test.statistic:.4f}")
    print(f"p = {sample_test.pvalue:.6g}")

    print("\nSample-level Wilcoxon")
    print(f"p = {wilcoxon_p:.6g}")

# ==========================================
# MULTIPLE TESTING CORRECTION
# ==========================================

results = pd.DataFrame(results)

for column in [
    "locus_t_pvalue",
    "sample_t_pvalue",
    "sample_wilcoxon_pvalue"
]:

    results[f"{column}_holm"] = holm_adjust(
        results[column]
    )

# ==========================================
# SAVE RESULTS
# ==========================================

results.to_csv(
    OUTPUT / "pairwise_statistics.tsv",
    sep="\t",
    index=False
)

pd.DataFrame(sample_results).to_csv(
    OUTPUT / "sample_mean_differences.tsv",
    sep="\t",
    index=False
)

# ==========================================
# PRINT FINAL SUMMARY
# ==========================================

columns = [
    "comparison",
    "shared_loci",
    "overall_difference_pct",
    "mean_locus_difference_bp",
    "locus_t_pvalue",
    "locus_t_pvalue_holm",
    "sample_t_pvalue",
    "sample_t_pvalue_holm",
    "sample_wilcoxon_pvalue"
]

print("\n=== FINAL STATISTICAL SUMMARY ===")

print(
    results[columns]
    .round(5)
    .to_string(index=False)
)

print(f"\nResults saved to: {OUTPUT}")
