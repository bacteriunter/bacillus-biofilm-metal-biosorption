#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
import numpy as np

# Input and output paths
INPUT = Path("results/functional/module28/filtered_hits.tsv")
OUTDIR = Path("results/functional/revision2/comment01")

OUTDIR.mkdir(parents=True, exist_ok=True)

EXPECTED_HITS = 269658

# Read retained alignment records
df = pd.read_csv(
    INPUT,
    sep="\t",
    usecols=["pident", "qcov", "evalue", "passes_filter"]
)

# Validate record count
if len(df) != EXPECTED_HITS:
    raise ValueError(
        f"Expected {EXPECTED_HITS} records, found {len(df)}"
    )

# Validate filtering status
if not df["passes_filter"].eq(1).all():
    raise ValueError("Records not passing the original filter detected.")

# Validate numerical columns
for col in ["pident", "qcov", "evalue"]:
    df[col] = pd.to_numeric(df[col], errors="raise")

    if not np.isfinite(df[col]).all():
        raise ValueError(f"Invalid numerical values in {col}")

# Validate original detection criteria
if not df["pident"].between(0, 100).all():
    raise ValueError("Invalid percentage identity values.")

if not df["qcov"].between(0.70, 1.0).all():
    raise ValueError("Query coverage outside original criteria.")

if not df["evalue"].between(0, 1e-5).all():
    raise ValueError("E-values outside original criteria.")

# Convert query coverage to percentage
df["qcov_pct"] = df["qcov"] * 100

# Descriptive statistics
summary = pd.DataFrame({
    "Statistic": [
        "Number of retained hits",
        "Minimum",
        "First quartile (Q1)",
        "Median",
        "Third quartile (Q3)",
        "Maximum"
    ]
})

variables = {
    "Percentage identity (%)": "pident",
    "Query coverage (%)": "qcov_pct",
    "E-value": "evalue"
}

for label, col in variables.items():
    values = df[col]

    summary[label] = [
        len(values),
        values.min(),
        values.quantile(0.25),
        values.median(),
        values.quantile(0.75),
        values.max()
    ]

# Format results for publication
for col in ["Percentage identity (%)", "Query coverage (%)"]:
    summary[col] = [
        str(int(value)) if i == 0 else f"{value:.4f}"
        for i, value in enumerate(summary[col])
    ]

summary["E-value"] = [
    str(int(value)) if i == 0 else f"{value:.4e}"
    for i, value in enumerate(summary["E-value"])
]

# Export results
summary.to_csv(
    OUTDIR / "retained_hits_descriptive_statistics.tsv",
    sep="\t",
    index=False
)

summary.to_csv(
    OUTDIR / "retained_hits_descriptive_statistics.csv",
    index=False
)

# Display results
print("\nRETAINED ALIGNMENT RECORDS")
print("=" * 85)
print(summary.to_string(index=False))

print("\nAdditional verification")
print(f"Retained records: {len(df)}")
print(f"Records with E-value equal to zero: {(df['evalue'] == 0).sum()}")
print("Original filtering criteria: PASSED")

print(f"\nResults saved in: {OUTDIR}")

