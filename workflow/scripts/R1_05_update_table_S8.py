#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


# ============================================================
# 1. INPUT AND OUTPUT
# ============================================================

OUT = Path(
    "results/functional/revision1/supplementary"
)

TABLE_S8 = OUT / "Table_S8_marker_associations.tsv"

SOURCE = Path(
    "results/statistics/revision1/comment05/"
    "marker_associations_extended_sample_sizes.tsv"
)


# ============================================================
# 2. LOAD DATA
# ============================================================

table = pd.read_csv(
    TABLE_S8,
    sep="\t",
    dtype=str,
    keep_default_na=False
)

data = pd.read_csv(
    SOURCE,
    sep="\t"
)

assert len(table) == 420
assert len(data) == 420


# ============================================================
# 3. PREPARE MATCHING IDENTIFIERS
# ============================================================

categories = {
    "eps_matrix": "EPS matrix",
    "protein_matrix": "Protein matrix",
    "poly_gamma_glutamate": "Poly-gamma-glutamate",
    "cell_wall_polymers": "Cell-wall polymers",
    "metal_homeostasis_not_biosorption":
        "Metal homeostasis"
}

data[["Matrix category", "Matrix marker"]] = (
    data["marker_matrix"]
    .str.split("::", n=1, expand=True)
)

data[["Metal category", "Metal marker"]] = (
    data["marker_metal"]
    .str.split("::", n=1, expand=True)
)

data["Matrix category"] = (
    data["Matrix category"].replace(categories)
)

data["Metal category"] = (
    data["Metal category"].replace(categories)
)

keys = [
    "Matrix category",
    "Matrix marker",
    "Metal category",
    "Metal marker"
]

assert not table.duplicated(keys).any()
assert not data.duplicated(keys).any()


# ============================================================
# 4. PREPARE NEW COLUMNS
# ============================================================

additional = data[
    keys + [
        "informative_species",
        "genomes_in_informative_species",
        "informative_genome_percentage"
    ]
].copy()

additional = additional.rename(columns={
    "informative_species":
        "Informative species verification",
    "genomes_in_informative_species":
        "Genomes in informative species",
    "informative_genome_percentage":
        "Genomes in informative species (%)"
})


# ============================================================
# 5. UPDATE TABLE S8
# ============================================================

updated = table.merge(
    additional,
    on=keys,
    how="left",
    validate="one_to_one"
)

assert len(updated) == 420

assert updated[
    "Genomes in informative species"
].notna().all()

# Confirm agreement with original informative species

assert (
    pd.to_numeric(updated["Informative species"])
    == updated["Informative species verification"]
).all()

updated = updated.drop(
    columns=["Informative species verification"]
)

updated["Genomes in informative species"] = (
    updated["Genomes in informative species"]
    .astype(int)
)

updated["Genomes in informative species (%)"] = (
    updated["Genomes in informative species (%)"]
    .round(4)
)


# ============================================================
# 6. REORDER COLUMNS
# ============================================================

new_columns = [
    "Genomes in informative species",
    "Genomes in informative species (%)"
]

columns = [
    col for col in updated.columns
    if col not in new_columns
]

position = columns.index("Informative species") + 1

columns[position:position] = new_columns

updated = updated[columns]


# ============================================================
# 7. FINAL VALIDATION
# ============================================================

evaluable = updated[
    "Species-conditioned test evaluable"
].eq("Yes")

assert evaluable.sum() == 78

assert (
    updated.loc[
        ~evaluable,
        "Genomes in informative species"
    ] == 0
).all()

assert updated.loc[
    evaluable,
    "Genomes in informative species"
].median() == 18

assert updated.loc[
    evaluable,
    "Genomes in informative species"
].min() == 2

assert updated.loc[
    evaluable,
    "Genomes in informative species"
].max() == 116

assert updated["Global significance"].eq(
    "Significant"
).sum() == 87

assert updated["Species-conditioned significance"].eq(
    "Significant"
).sum() == 0


# ============================================================
# 8. EXPORT UPDATED TABLE
# ============================================================

filename = "Table_S8_marker_associations_updated"

updated.to_csv(
    OUT / f"{filename}.tsv",
    sep="\t",
    index=False,
    na_rep="NA"
)

updated.to_csv(
    OUT / f"{filename}.csv",
    index=False,
    na_rep="NA"
)

print("STATUS: PASS")
print("Rows:", len(updated))
print("Columns:", len(updated.columns))
print("Species-conditioned evaluable pairs:", evaluable.sum())

print(
    "Median informative genomes:",
    updated.loc[
        evaluable,
        "Genomes in informative species"
    ].median()
)

print("\nUpdated files:")
print(OUT / f"{filename}.tsv")
print(OUT / f"{filename}.csv")

print("\nOriginal Table S8 preserved.")
