#!/usr/bin/env python3

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats.contingency import odds_ratio


# ============================================================
# INPUT AND OUTPUT
# ============================================================

SOURCE = Path(
    "results/statistics/module36/marker_associations.tsv"
)

OUT = Path(
    "results/statistics/revision1/comment04"
)

OUT.mkdir(parents=True, exist_ok=True)


# ============================================================
# LOAD ORIGINAL RESULTS
# ============================================================

df = pd.read_csv(
    SOURCE,
    sep="\t",
    na_values=["NA"]
)

if len(df) != 420:
    raise ValueError("Expected 420 marker pairs.")

counts = ["n11", "n10", "n01", "n00"]

if not df[counts].sum(axis=1).eq(638).all():
    raise ValueError("Invalid contingency table totals.")

if df.duplicated(
    ["marker_matrix", "marker_metal"]
).any():
    raise ValueError("Duplicated marker pairs.")


# ============================================================
# TESTABILITY AND OVERLAP
# ============================================================

global_testable = df["p_fisher"].notna()

conditional_testable = (
    df["p_conditional_species"].notna()
)

global_significant = df["q_fisher_bh"].lt(0.05)

conditional_significant = (
    df["q_conditional_bh"].lt(0.05)
)

assert global_testable.sum() == 189
assert conditional_testable.sum() == 78
assert global_significant.sum() == 87
assert conditional_significant.sum() == 0

assert not (
    conditional_testable & ~global_testable
).any()

df["global_testable"] = global_testable

df["conditional_testable"] = conditional_testable


# ============================================================
# REASONS FOR NON-TESTABILITY
# ============================================================

matrix_positive = df["n11"] + df["n10"]
matrix_negative = df["n01"] + df["n00"]

metal_positive = df["n11"] + df["n01"]
metal_negative = df["n10"] + df["n00"]

matrix_invariant = (
    matrix_positive.eq(0)
    | matrix_negative.eq(0)
)

metal_invariant = (
    metal_positive.eq(0)
    | metal_negative.eq(0)
)

df["global_testability_reason"] = np.select(
    [
        matrix_invariant & metal_invariant,
        matrix_invariant,
        metal_invariant
    ],
    [
        "Both markers invariant",
        "Matrix marker invariant",
        "Metal marker invariant"
    ],
    default="Both markers variable"
)

df["conditional_testability_reason"] = np.select(
    [
        ~global_testable,
        global_testable & ~conditional_testable
    ],
    [
        "At least one globally invariant marker",
        "No species with variation in both markers"
    ],
    default="At least one informative species"
)

assert (
    global_testable
    == ~(matrix_invariant | metal_invariant)
).all()

assert (
    conditional_testable
    == df["informative_species"].gt(0)
).all()


# ============================================================
# EXACT CONDITIONAL ODDS RATIOS AND CONFIDENCE INTERVALS
# ============================================================

df["odds_ratio_conditional_exact"] = np.nan
df["or_exact_ci95_lower"] = np.nan
df["or_exact_ci95_upper"] = np.nan

for idx, row in df.loc[global_testable].iterrows():

    table = np.array(
        [
            [row["n11"], row["n10"]],
            [row["n01"], row["n00"]]
        ],
        dtype=int
    )

    result = odds_ratio(
        table,
        kind="conditional"
    )

    ci = result.confidence_interval(
        confidence_level=0.95
    )

    df.loc[
        idx, "odds_ratio_conditional_exact"
    ] = result.statistic

    df.loc[
        idx, "or_exact_ci95_lower"
    ] = ci.low

    df.loc[
        idx, "or_exact_ci95_upper"
    ] = ci.high


# ============================================================
# SPECIES-CONDITIONED DESCRIPTIVE EFFECT
# ============================================================

df["codetection_difference_percentage_points"] = (
    100 * df["observed_minus_expected"] / 638
)

df.loc[
    ~conditional_testable,
    "codetection_difference_percentage_points"
] = np.nan


# ============================================================
# SUMMARY
# ============================================================

informative = df.loc[
    conditional_testable,
    "informative_species"
]

exact_or = df.loc[
    global_testable,
    "odds_ratio_conditional_exact"
]

ci_lower = df.loc[
    global_testable,
    "or_exact_ci95_lower"
]

ci_upper = df.loc[
    global_testable,
    "or_exact_ci95_upper"
]

summary = {
    "status": "PASS",

    "total_pairs": int(len(df)),

    "globally_testable": int(
        global_testable.sum()
    ),

    "globally_non_testable": int(
        (~global_testable).sum()
    ),

    "conditionally_testable": int(
        conditional_testable.sum()
    ),

    "conditionally_non_testable": int(
        (~conditional_testable).sum()
    ),

    "testable_in_both_analyses": int(
        (global_testable & conditional_testable).sum()
    ),

    "testable_only_globally": int(
        (global_testable & ~conditional_testable).sum()
    ),

    "testable_in_neither_analysis": int(
        (~global_testable & ~conditional_testable).sum()
    ),

    "globally_significant": int(
        global_significant.sum()
    ),

    "globally_significant_and_conditionally_testable": int(
        (global_significant & conditional_testable).sum()
    ),

    "globally_significant_but_conditionally_non_testable": int(
        (global_significant & ~conditional_testable).sum()
    ),

    "conditionally_significant": int(
        conditional_significant.sum()
    ),

    "global_testability_reasons": {
        str(k): int(v)
        for k, v in df[
            "global_testability_reason"
        ].value_counts().items()
    },

    "conditional_testability_reasons": {
        str(k): int(v)
        for k, v in df[
            "conditional_testability_reason"
        ].value_counts().items()
    },

    "informative_species_min": int(
        informative.min()
    ),

    "informative_species_median": float(
        informative.median()
    ),

    "informative_species_max": int(
        informative.max()
    ),

    "pairs_with_one_informative_species": int(
        informative.eq(1).sum()
    ),

    "informative_species_distribution": {
        str(k): int(v)
        for k, v in informative.value_counts()
        .sort_index().items()
    },

    "exact_odds_ratios_available": int(
        exact_or.notna().sum()
    ),

    "exact_odds_ratios_zero": int(
        exact_or.eq(0).sum()
    ),

    "exact_odds_ratios_infinite": int(
        np.isinf(exact_or).sum()
    ),

    "exact_confidence_intervals_available": int(
        (ci_lower.notna() & ci_upper.notna()).sum()
    ),

    "confidence_intervals_with_infinite_upper_bound": int(
        np.isinf(ci_upper).sum()
    ),

    "confidence_intervals_with_zero_lower_bound": int(
        ci_lower.eq(0).sum()
    ),

    "conditional_difference_min": float(
        df.loc[
            conditional_testable,
            "observed_minus_expected"
        ].min()
    ),

    "conditional_difference_max": float(
        df.loc[
            conditional_testable,
            "observed_minus_expected"
        ].max()
    ),

    "conditional_absolute_difference_median": float(
        df.loc[
            conditional_testable,
            "observed_minus_expected"
        ].abs().median()
    )
}


# ============================================================
# EXPORT RESULTS
# ============================================================

df.to_csv(
    OUT / "marker_associations_extended.tsv",
    sep="\t",
    index=False,
    na_rep="NA"
)

df.to_csv(
    OUT / "marker_associations_extended.csv",
    index=False,
    na_rep="NA"
)

df.loc[
    global_significant & conditional_testable
].to_csv(
    OUT / "global_significant_conditionally_testable.tsv",
    sep="\t",
    index=False,
    na_rep="NA"
)

(
    OUT / "association_audit_summary.json"
).write_text(
    json.dumps(summary, indent=2) + "\n",
    encoding="utf-8"
)

print(json.dumps(summary, indent=2))

print("\n=== ASSOCIATIONS WITH THE LOWEST GLOBAL Q-VALUES ===")

columns = [
    "marker_matrix",
    "marker_metal",
    "odds_ratio_global",
    "odds_ratio_conditional_exact",
    "or_exact_ci95_lower",
    "or_exact_ci95_upper",
    "q_fisher_bh",
    "informative_species",
    "observed_minus_expected",
    "q_conditional_bh"
]

print(
    df.loc[global_significant]
    .sort_values("q_fisher_bh")
    [columns]
    .head(10)
    .to_string(index=False)
)

print("\nSTATUS: PASS")
print(f"Results: {OUT.resolve()}")
