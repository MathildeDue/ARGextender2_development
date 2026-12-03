from pathlib import Path
from itertools import product

import numpy as np
import pandas as pd

from scipy.stats import ttest_1samp, rankdata, t, shapiro


# ==========================================
# CONFIGURATION
# ==========================================

SCRIPT_DIR = Path(__file__).resolve().parent

ROOT = SCRIPT_DIR.parent / "correct_flank_all_strategies"

OUTPUT = SCRIPT_DIR / "results" / "all_strategies_placed"

OUTPUT.mkdir(parents=True, exist_ok=True)

SAMPLES = [0, 2, 3, 4, 6, 12, 15, 18]

AS_MAP = "A-scaffold_mapping-k25"
AS_ALIGN = "A-scaffold_align"

AG_MAP = "A-graph-bandage_mapping-k25"
AG_ALIGN = "A-graph-bandage_align"

B3_MAP = "B3-graph-bandage_mapping-k25"
B3_ALIGN = "B3-graph-bandage_align"

C_MAP = "C_mapping-k25"
C_ALIGN = "C_align"

PERL = "Perl-fixed15_align"

T_WHOLE_MAP = "T-whole-contigs_mapping-k25"
T_END_MAP = "T-contigs_mapping-k25"

STRATEGIES = [
    AS_MAP, AS_ALIGN,
    AG_MAP, AG_ALIGN,
    B3_MAP, B3_ALIGN,
    C_MAP, C_ALIGN,
    PERL,
    T_WHOLE_MAP,
    T_END_MAP,
]


# ==========================================
# COMPARISONS
# ==========================================

# Difference = alternative - baseline

COMPARISONS = {

    "Target selection": [

        ("Scaffold vs graph (mapping)",
         AS_MAP, AG_MAP),

        ("Scaffold vs graph (alignment)",
         AS_ALIGN, AG_ALIGN),
    ],

    "Extension strategy": [

        ("A-scaffold vs B3 (mapping)",
        AS_MAP, B3_MAP),

        ("A-scaffold vs B3 (alignment)",
        AS_ALIGN, B3_ALIGN),

        ("A-scaffold vs C (mapping)",
        AS_MAP, C_MAP),

        ("A-scaffold vs C (alignment)",
        AS_ALIGN, C_ALIGN),

        ("B3 vs C (mapping)",
        B3_MAP, C_MAP),

        ("B3 vs C (alignment)",
        B3_ALIGN, C_ALIGN),
    ],

    "Read recruitment": [

        ("Mapping vs alignment (A scaffold)",
         AS_MAP, AS_ALIGN),

        ("Mapping vs alignment (A graph)",
         AG_MAP, AG_ALIGN),

        ("Mapping vs alignment (B3)",
         B3_MAP, B3_ALIGN),

        ("Mapping vs alignment (C)",
         C_MAP, C_ALIGN),
    ],
        "Baseline comparison": [

        ("Perl vs Python",
         PERL, AS_ALIGN),

    ],
        
    "Trusted-contigs assembly": [

        ("A scaffold vs T-whole-contigs (mapping)",
         AS_MAP, T_WHOLE_MAP),

        ("A scaffold vs T-contigs (mapping)",
         AS_MAP, T_END_MAP),

        ("T-contigs vs T-whole-contigs (mapping)",
         T_END_MAP, T_WHOLE_MAP),
    ],
}


# ==========================================
# STATISTICAL FUNCTIONS
# ==========================================

def exact_wilcoxon(differences):
    """
    Exact two-sided Wilcoxon signed-rank test.
    Zero differences are excluded and ties
    receive average ranks.
    """

    d = np.asarray(differences, dtype=float)
    d = d[d != 0]

    if len(d) == 0:
        return 1.0

    ranks = rankdata(np.abs(d))

    observed = abs(np.sum(ranks * np.sign(d)))

    distribution = np.array([
        abs(np.dot(ranks, signs))
        for signs in product([-1, 1], repeat=len(d))
    ])

    return np.mean(distribution >= observed - 1e-12)


def paired_t_test(differences):
    """
    One-sample t-test of paired differences
    against zero, with a pointwise 95% CI.
    """

    d = np.asarray(differences, dtype=float)

    n = len(d)
    mean = np.mean(d)
    sd = np.std(d, ddof=1)

    if sd == 0:

        if mean == 0:
            return 1.0, 0.0, 0.0

        # Variance cannot be estimated reliably.
        return np.nan, np.nan, np.nan

    se = sd / np.sqrt(n)

    p = ttest_1samp(d, popmean=0).pvalue

    margin = t.ppf(0.975, df=n - 1) * se

    return p, mean - margin, mean + margin


def holm_correction(p_values):
    """
    Holm correction for multiple comparisons.
    """

    p = np.asarray(p_values, dtype=float)

    adjusted = np.full(len(p), np.nan)

    valid = np.flatnonzero(np.isfinite(p))

    order = valid[np.argsort(p[valid])]

    m = len(p)

    corrected = np.maximum.accumulate(
        p[order] * (m - np.arange(len(order)))
    )

    adjusted[order] = np.minimum(corrected, 1.0)

    return adjusted


# ==========================================
# LOAD DATA
# ==========================================

summary_frames = []
locus_frames = []

for sample in SAMPLES:

    folder = ROOT / f"sample_{sample}"

    summary = pd.read_csv(
        folder / "combined_flank_summary.tsv",
        sep="\t"
    )

    summary = summary[
        (summary["arg_class"] == "all")
        & summary["strategy"].isin(STRATEGIES)
    ].copy()

    summary["sample"] = sample

    summary_frames.append(summary)

    loci = pd.read_csv(
        folder / "per_locus.tsv",
        sep="\t"
    )

    loci = loci[
        loci["strategy"].isin(STRATEGIES)
        & (loci["assignment_status"] == "matched")
    ].copy()

    loci["sample"] = sample

    locus_frames.append(loci)

summary = pd.concat(
    summary_frames, ignore_index=True
)

loci = pd.concat(
    locus_frames, ignore_index=True
)


# ==========================================
# VALIDATE DATA
# ==========================================

summary_keys = ["sample", "strategy"]

locus_keys = [
    "sample", "strategy", "biological_locus"
]

if summary.duplicated(summary_keys).any():
    raise ValueError("Duplicate summary rows")

if loci.duplicated(locus_keys).any():
    raise ValueError("Duplicate biological loci")

if loci["biological_locus"].isna().any():
    raise ValueError("Missing biological locus ID")

for frame, column in [
    (summary, "placed_bp_scored_loci"),
    (loci, "total_placed_bp")
]:

    frame[column] = pd.to_numeric(
        frame[column], errors="raise"
    )

    if not np.isfinite(frame[column]).all():
        raise ValueError(f"Invalid values in {column}")

    if (frame[column] < 0).any():
        raise ValueError(f"Negative values in {column}")


# Check agreement between summary and locus data.

locus_totals = (
    loci.groupby(summary_keys)["total_placed_bp"]
    .sum()
    .rename("locus_total")
    .reset_index()
)

check = summary.merge(
    locus_totals,
    on=summary_keys,
    how="outer",
    validate="one_to_one"
)

check["locus_total"] = check["locus_total"].fillna(0)

if not (
    check["placed_bp_scored_loci"]
    == check["locus_total"]
).all():

    raise ValueError(
        "Summary and per-locus totals disagree"
    )


# Check available sample coverage.

for strategy in STRATEGIES:

    expected = (
        [0, 2, 12, 15, 18]
        if strategy == C_ALIGN
        else SAMPLES
    )

    actual = sorted(
        summary.loc[
            summary["strategy"] == strategy,
            "sample"
        ].unique()
    )

    if actual != expected:

        raise ValueError(
            f"Unexpected samples for {strategy}: {actual}"
        )


# ==========================================
# RUN COMPARISONS
# ==========================================

results = []
sample_results = []

for group, comparisons in COMPARISONS.items():

    for name, baseline, alternative in comparisons:

        # ----------------------------------
        # Identify paired samples
        # ----------------------------------

        a_summary = summary[
            summary["strategy"] == baseline
        ].set_index("sample")

        b_summary = summary[
            summary["strategy"] == alternative
        ].set_index("sample")

        samples = sorted(
            set(a_summary.index)
            & set(b_summary.index)
        )

        # ----------------------------------
        # Overall correct flank recovery
        # ----------------------------------

        total_a = a_summary.loc[
            samples, "placed_bp_scored_loci"
        ].sum()

        total_b = b_summary.loc[
            samples, "placed_bp_scored_loci"
        ].sum()

        relative_change = (
            100 * (total_b - total_a) / total_a
            if total_a > 0 else np.nan
        )

        # ----------------------------------
        # Pair biological ARG loci
        # ----------------------------------

        a = loci[
            (loci["strategy"] == baseline)
            & loci["sample"].isin(samples)
        ][[
            "sample",
            "biological_locus",
            "total_placed_bp"
        ]]

        b = loci[
            (loci["strategy"] == alternative)
            & loci["sample"].isin(samples)
        ][[
            "sample",
            "biological_locus",
            "total_placed_bp"
        ]]

        paired = a.merge(
            b,
            on=["sample", "biological_locus"],
            suffixes=("_baseline", "_alternative"),
            how="outer",
            indicator=True,
            validate="one_to_one"
        )

        shared = paired[
            paired["_merge"] == "both"
        ].copy()

        shared["difference_bp"] = (
            shared["total_placed_bp_alternative"]
            - shared["total_placed_bp_baseline"]
        )

        d = shared["difference_bp"]

        # ----------------------------------
        # Sample-level mean differences
        # ----------------------------------

        sample_means = (
            shared.groupby("sample")["difference_bp"]
            .mean()
            .reindex(samples)
        )

        if sample_means.isna().any():
            raise ValueError(
                f"Missing paired loci for {name}"
            )

        for sample in samples:

            sample_results.append({
                "comparison": name,
                "sample": sample,
                "mean_paired_difference_bp":
                    sample_means.loc[sample]
            })

        # ----------------------------------
        # Statistical tests
        # ----------------------------------

        # assess normality of sample-level differences
        shapiro_stat, shapiro_p = shapiro(sample_means)

        t_p, ci_low, ci_high = paired_t_test(
            sample_means
        )

        wilcoxon_p = exact_wilcoxon(
            sample_means
        )

        # ----------------------------------
        # Store results
        # ----------------------------------

        results.append({

            "group": group,
            "comparison": name,

            "n_samples": len(samples),
            "samples": ",".join(map(str, samples)),

            "baseline_correct_bp": total_a,
            "alternative_correct_bp": total_b,

            "absolute_change_bp": total_b - total_a,
            "relative_change_pct": relative_change,

            "shared_loci": len(shared),

            "baseline_only_loci": int(
                (paired["_merge"] == "left_only").sum()
            ),

            "alternative_only_loci": int(
                (paired["_merge"] == "right_only").sum()
            ),

            "improved_loci_pct":
                100 * (d > 0).mean(),

            "equal_loci_pct":
                100 * (d == 0).mean(),

            "worsened_loci_pct":
                100 * (d < 0).mean(),

            "mean_locus_difference_bp": d.mean(),

            "median_locus_difference_bp": d.median(),

            "mean_sample_difference_bp":
                sample_means.mean(),

            "median_sample_difference_bp":
                sample_means.median(),

            "ci95_lower_bp": ci_low,

            "ci95_upper_bp": ci_high,

            "positive_samples":
                int((sample_means > 0).sum()),

            "negative_samples":
                int((sample_means < 0).sum()),

            "zero_samples":
                int((sample_means == 0).sum()),

            "t_test_p": t_p,

            "wilcoxon_p": wilcoxon_p,
            "shapiro_statistic": shapiro_stat,
            "shapiro_p": shapiro_p,
        })


# ==========================================
# MULTIPLE TESTING CORRECTION
# ==========================================

results = pd.DataFrame(results)

# Apply Holm correction separately within each
# comparison group and for each statistical test.

results["t_test_p_holm"] = (
    results.groupby("group")["t_test_p"]
    .transform(holm_correction)
)

results["wilcoxon_p_holm"] = (
    results.groupby("group")["wilcoxon_p"]
    .transform(holm_correction)
)


# ==========================================
# SAVE RESULTS
# ==========================================

results.to_csv(
    OUTPUT / "statistical_results.tsv",
    sep="\t",
    index=False
)

pd.DataFrame(sample_results).to_csv(
    OUTPUT / "sample_level_differences.tsv",
    sep="\t",
    index=False
)


# ==========================================
# PRINT RESULTS
# ==========================================

COLUMNS = [

    "comparison",
    "n_samples",
    "shared_loci",
    "relative_change_pct",
    "mean_sample_difference_bp",
    "ci95_lower_bp",
    "ci95_upper_bp",
    "shapiro_p",
    "t_test_p",
    "t_test_p_holm",
    "wilcoxon_p",
    "wilcoxon_p_holm",
]

for group in COMPARISONS:

    print(f"\n=== {group.upper()} ===")

    subset = results[
        results["group"] == group
    ]

    print(
        subset[COLUMNS]
        .round(5)
        .to_string(index=False)
    )


print("\n=== LOCUS-LEVEL OUTCOMES ===")

print(
    results[[
        "comparison",
        "improved_loci_pct",
        "equal_loci_pct",
        "worsened_loci_pct",
        "positive_samples",
        "negative_samples",
        "zero_samples"
    ]]
    .round(2)
    .to_string(index=False)
)

print(f"\nResults saved to: {OUTPUT}")
