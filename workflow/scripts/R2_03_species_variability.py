#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

# Input files
COHORT = Path("data/processed/functional_cohort_638.tsv")
MATRIX = Path("results/functional/module28/gene_presence.tsv")

# Output directory
OUTDIR = Path("results/statistics/revision2/comment03")
OUTDIR.mkdir(parents=True, exist_ok=True)

# Load original datasets
cohort = pd.read_csv(COHORT, sep="\t")
matrix = pd.read_csv(MATRIX, sep="\t")

markers = [c for c in matrix.columns if c != "genome"]

# Validate original dataset
assert len(cohort) == 638
assert len(matrix) == 638
assert len(markers) == 53
assert cohort["species"].nunique() == 123

assert cohort["assembly_accession"].is_unique
assert matrix["genome"].is_unique

assert set(cohort["assembly_accession"]) == set(matrix["genome"])
assert matrix[markers].isin([0, 1]).all().all()

# Integrate species assignments and marker detection
df = cohort[["assembly_accession", "species"]].merge(
    matrix,
    left_on="assembly_accession",
    right_on="genome",
    how="inner",
    validate="one_to_one"
)

# Evaluate within-species marker variability
records = []

for species, group in df.groupby("species"):

    n_genomes = len(group)

    variable_markers = (
        group[markers].nunique() > 1
    )

    n_variable = int(variable_markers.sum())

    if n_genomes == 1:
        category = "Single genome"

    elif n_variable == 0:
        category = "Multiple genomes without variation"

    else:
        category = "Multiple genomes with variation"

    records.append({
        "species": species,
        "n_genomes": n_genomes,
        "markers_evaluated": len(markers),
        "variable_markers": n_variable,
        "invariant_markers": len(markers) - n_variable,
        "category": category
    })

results = pd.DataFrame(records)

# Summarize species categories
summary = (
    results.groupby("category")
    .agg(
        n_species=("species", "count"),
        n_genomes=("n_genomes", "sum")
    )
    .reset_index()
)

summary["species_percentage"] = (
    100 * summary["n_species"] / len(results)
)

summary["genomes_percentage"] = (
    100 * summary["n_genomes"] / len(df)
)

# Identify species with multiple genomes but no variation
no_variation = results[
    (results["n_genomes"] > 1) &
    (results["variable_markers"] == 0)
].copy()

# Identify species without any within-species variation
noninformative = results[
    results["variable_markers"] == 0
]

multiple = results[results["n_genomes"] > 1]

# Export results
results.to_csv(
    OUTDIR / "species_marker_variability.tsv",
    sep="\t",
    index=False
)

summary.to_csv(
    OUTDIR / "species_variability_summary.tsv",
    sep="\t",
    index=False,
    float_format="%.4f"
)

no_variation.to_csv(
    OUTDIR / "multiple_genome_species_without_variation.tsv",
    sep="\t",
    index=False
)

# Display results
print("\nSPECIES-LEVEL MARKER VARIABILITY")
print("=" * 90)

print(summary.to_string(
    index=False,
    float_format=lambda x: f"{x:.4f}"
))

print("\nGENERAL SUMMARY")
print(f"Total genomes: {len(df)}")
print(f"Total species: {len(results)}")
print(f"Markers evaluated: {len(markers)}")

print(f"Species with multiple genomes: {len(multiple)}")

print(
    "Multiple-genome species without variation: "
    f"{len(no_variation)}"
)

print(
    "Percentage among multiple-genome species: "
    f"{100 * len(no_variation) / len(multiple):.4f}%"
)

print(
    "Species without any within-species variation: "
    f"{len(noninformative)}"
)

print(
    "Percentage of total species without variation: "
    f"{100 * len(noninformative) / len(results):.4f}%"
)

print("\nMULTIPLE-GENOME SPECIES WITHOUT VARIATION")
print("=" * 90)

print(no_variation.to_string(index=False))

print(f"\nResults saved in: {OUTDIR}")

