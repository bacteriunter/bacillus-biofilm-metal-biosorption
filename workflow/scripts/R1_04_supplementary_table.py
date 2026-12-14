#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
import numpy as np

# Input
SOURCE = Path(
    "results/statistics/revision1/comment04/"
    "marker_associations_extended.tsv"
)

# Output
OUT = Path(
    "results/functional/revision1/supplementary"
)

OUT.mkdir(parents=True, exist_ok=True)

# Load results
df = pd.read_csv(SOURCE, sep="\t")

assert len(df) == 420
assert not df.duplicated(
    ["marker_matrix", "marker_metal"]
).any()

# Separate functional categories and marker names
df[["Matrix category", "Matrix marker"]] = (
    df["marker_matrix"].str.split(
        "::", n=1, expand=True
    )
)

df[["Metal category", "Metal marker"]] = (
    df["marker_metal"].str.split(
        "::", n=1, expand=True
    )
)

# Functional category labels
categories = {
    "eps_matrix": "EPS matrix",
    "protein_matrix": "Protein matrix",
    "poly_gamma_glutamate": "Poly-gamma-glutamate",
    "cell_wall_polymers": "Cell-wall polymers",
    "metal_homeostasis_not_biosorption":
        "Metal homeostasis"
}

df["Matrix category"] = (
    df["Matrix category"].replace(categories)
)

df["Metal category"] = (
    df["Metal category"].replace(categories)
)

# Non-evaluable conditioned comparisons
# must not be interpreted as zero effects
df.loc[
    ~df["conditional_testable"],
    "observed_minus_expected"
] = np.nan

# Significance status
df["Global significance"] = np.where(
    ~df["global_testable"],
    "NA",
    np.where(
        df["q_fisher_bh"] < 0.05,
        "Significant",
        "NS"
    )
)

df["Species-conditioned significance"] = np.where(
    ~df["conditional_testable"],
    "NA",
    np.where(
        df["q_conditional_bh"] < 0.05,
        "Significant",
        "NS"
    )
)

# Publication-ready column names
columns = {
    "Matrix category": "Matrix category",
    "Matrix marker": "Matrix marker",
    "Metal category": "Metal category",
    "Metal marker": "Metal marker",
    "n11": "Both markers detected",
    "n10": "Matrix marker only",
    "n01": "Metal marker only",
    "n00": "Neither marker detected",
    "global_testable": "Global test evaluable",
    "global_testability_reason":
        "Global evaluability reason",
    "odds_ratio_global": "Global sample OR",
    "odds_ratio_conditional_exact":
        "Global exact conditional OR",
    "or_exact_ci95_lower": "OR 95% CI lower",
    "or_exact_ci95_upper": "OR 95% CI upper",
    "p_fisher": "Global p-value",
    "q_fisher_bh": "Global BH q-value",
    "Global significance": "Global significance",
    "conditional_testable":
        "Species-conditioned test evaluable",
    "conditional_testability_reason":
        "Species-conditioned evaluability reason",
    "informative_species": "Informative species",
    "expected_codetection_species":
        "Species-conditioned expected codetection",
    "observed_minus_expected":
        "Observed minus expected codetection",
    "p_conditional_species":
        "Species-conditioned p-value",
    "q_conditional_bh":
        "Species-conditioned BH q-value",
    "Species-conditioned significance":
        "Species-conditioned significance"
}

table = df[list(columns)].rename(columns=columns)

# Replace Boolean labels
for col in [
    "Global test evaluable",
    "Species-conditioned test evaluable"
]:
    table[col] = table[col].map({
        True: "Yes",
        False: "No"
    })

# Sort by functional category and marker
table = table.sort_values([
    "Matrix category",
    "Matrix marker",
    "Metal marker"
])

# Export without losing numerical precision
filename = "Table_S8_marker_associations"

table.to_csv(
    OUT / f"{filename}.tsv",
    sep="\t",
    index=False,
    na_rep="NA"
)

table.to_csv(
    OUT / f"{filename}.csv",
    index=False,
    na_rep="NA"
)

# Final validation
assert len(table) == 420

assert table["Global significance"].eq(
    "Significant"
).sum() == 87

assert table["Species-conditioned significance"].eq(
    "Significant"
).sum() == 0

print("STATUS: PASS")
print("Rows:", len(table))
print("Columns:", len(table.columns))
print("Output:", OUT.resolve())
print("Files:")
print(f"{filename}.tsv")
print(f"{filename}.csv")
