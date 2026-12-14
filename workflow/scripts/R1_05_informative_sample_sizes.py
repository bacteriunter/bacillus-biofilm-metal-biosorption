#!/usr/bin/env python3

import json
from pathlib import Path

import numpy as np
import pandas as pd


# ============================================================
# 1. INPUT AND OUTPUT
# ============================================================

MATRIX = Path(
    "results/functional/module28/gene_presence.tsv"
)

METADATA = Path(
    "data/processed/functional_cohort_638.tsv"
)

ASSOCIATIONS = Path(
    "results/statistics/revision1/comment04/"
    "marker_associations_extended.tsv"
)

OUT = Path(
    "results/statistics/revision1/comment05"
)

OUT.mkdir(parents=True, exist_ok=True)


# ============================================================
# 2. LOAD DATA
# ============================================================

matrix = pd.read_csv(MATRIX, sep="\t")

metadata = pd.read_csv(
    METADATA, sep="\t", dtype=str
)

associations = pd.read_csv(
    ASSOCIATIONS, sep="\t"
)

assert len(matrix) == 638
assert len(metadata) == 638
assert len(associations) == 420

assert not matrix["genome"].duplicated().any()

assert not metadata[
    "assembly_accession"
].duplicated().any()

assert not associations.duplicated(
    ["marker_matrix", "marker_metal"]
).any()

matrix = matrix.set_index("genome")

metadata = metadata.set_index(
    "assembly_accession"
)

assert set(matrix.index) == set(metadata.index)

species = metadata.loc[
    matrix.index, "species"
]

assert species.notna().all()
assert species.nunique() == 123


# ============================================================
# 3. GENOMES PER SPECIES
# ============================================================

species_sizes = (
    species.value_counts()
    .rename_axis("species")
    .reset_index(name="genomes")
    .sort_values(
        ["genomes", "species"],
        ascending=[False, True]
    )
)

species_distribution = (
    species_sizes["genomes"]
    .value_counts()
    .sort_index()
    .rename_axis("genomes_per_species")
    .reset_index(name="number_of_species")
)

species_distribution["total_genomes"] = (
    species_distribution["genomes_per_species"]
    * species_distribution["number_of_species"]
)

species_distribution["species_percentage"] = (
    100
    * species_distribution["number_of_species"]
    / 123
)

species_distribution["genome_percentage"] = (
    100
    * species_distribution["total_genomes"]
    / 638
)

assert species_distribution[
    "number_of_species"
].sum() == 123

assert species_distribution[
    "total_genomes"
].sum() == 638


# ============================================================
# 4. INFORMATIVE SPECIES AND GENOMES
# ============================================================

groups = {
    name: np.flatnonzero(
        species.to_numpy() == name
    )
    for name in species.unique()
}

markers = sorted(
    set(associations["marker_matrix"])
    | set(associations["marker_metal"])
)

assert set(markers).issubset(matrix.columns)

assert matrix[markers].isin(
    [0, 1]
).all().all()

records = []

for row in associations.itertuples(index=False):

    a = matrix[
        row.marker_matrix
    ].to_numpy(dtype=int)

    b = matrix[
        row.marker_metal
    ].to_numpy(dtype=int)

    informative_species = 0
    informative_genomes = 0
    informative_names = []

    for name, idx in groups.items():

        n = len(idx)

        na = int(a[idx].sum())
        nb = int(b[idx].sum())

        # Same criterion used in module 36:
        # both markers must vary within the species.

        if 0 < na < n and 0 < nb < n:

            informative_species += 1
            informative_genomes += n
            informative_names.append(name)

    records.append({
        "marker_matrix": row.marker_matrix,
        "marker_metal": row.marker_metal,
        "informative_species_recalculated":
            informative_species,
        "genomes_in_informative_species":
            informative_genomes,
        "informative_genome_percentage":
            100 * informative_genomes / 638,
        "informative_species_names":
            "; ".join(sorted(informative_names))
    })

informative = pd.DataFrame(records)


# ============================================================
# 5. INTEGRATE WITH ORIGINAL ASSOCIATION RESULTS
# ============================================================

extended = associations.merge(
    informative,
    on=["marker_matrix", "marker_metal"],
    how="left",
    validate="one_to_one"
)

assert len(extended) == 420

# Verify agreement with module 36

assert (
    extended["informative_species"]
    == extended["informative_species_recalculated"]
).all()

assert (
    extended["p_conditional_species"].notna()
    == extended["informative_species"].gt(0)
).all()

assert (
    extended["genomes_in_informative_species"]
    >= 2 * extended["informative_species"]
).all()

assert extended[
    "genomes_in_informative_species"
].between(0, 638).all()

extended = extended.drop(
    columns=["informative_species_recalculated"]
)

evaluable = extended.loc[
    extended["p_conditional_species"].notna()
].copy()

assert len(evaluable) == 78

global_significant_evaluable = evaluable.loc[
    evaluable["q_fisher_bh"] < 0.05
].copy()

assert len(global_significant_evaluable) == 57


# ============================================================
# 6. DESCRIPTIVE SUMMARY
# ============================================================

def describe(values):

    return {
        "min": int(values.min()),
        "q1": float(values.quantile(0.25)),
        "median": float(values.median()),
        "mean": float(values.mean()),
        "q3": float(values.quantile(0.75)),
        "max": int(values.max())
    }


sizes = species_sizes["genomes"]

summary = {

    "status": "PASS",

    "total_genomes": 638,

    "total_species": 123,

    "genomes_per_species":
        describe(sizes),

    "species_with_one_genome":
        int(sizes.eq(1).sum()),

    "species_with_two_genomes":
        int(sizes.eq(2).sum()),

    "species_with_three_genomes":
        int(sizes.eq(3).sum()),

    "species_with_at_most_three_genomes":
        int(sizes.le(3).sum()),

    "species_with_at_most_five_genomes":
        int(sizes.le(5).sum()),

    "species_with_at_least_two_genomes":
        int(sizes.ge(2).sum()),

    "genomes_in_singleton_species":
        int(sizes.loc[sizes.eq(1)].sum()),

    "genomes_in_multi_genome_species":
        int(sizes.loc[sizes.ge(2)].sum()),

    "total_marker_pairs": 420,

    "globally_evaluable_pairs":
        int(extended["p_fisher"].notna().sum()),

    "genomes_per_global_comparison": 638,

    "species_conditionally_evaluable_pairs":
        int(len(evaluable)),

    "species_conditionally_non_evaluable_pairs":
        int(len(extended) - len(evaluable)),

    "informative_species_per_evaluable_pair":
        describe(evaluable["informative_species"]),

    "informative_genomes_per_evaluable_pair":
        describe(
            evaluable[
                "genomes_in_informative_species"
            ]
        ),

    "evaluable_pairs_with_one_informative_species":
        int(
            evaluable["informative_species"]
            .eq(1).sum()
        ),

    "evaluable_pairs_with_at_most_five_informative_genomes":
        int(
            evaluable[
                "genomes_in_informative_species"
            ].le(5).sum()
        ),

    "evaluable_pairs_with_at_most_ten_informative_genomes":
        int(
            evaluable[
                "genomes_in_informative_species"
            ].le(10).sum()
        ),

    "globally_significant_conditionally_evaluable_pairs":
        int(len(global_significant_evaluable)),

    "informative_genomes_per_globally_significant_evaluable_pair":
        describe(
            global_significant_evaluable[
                "genomes_in_informative_species"
            ]
        ),

    "significant_species_conditioned_associations":
        int(
            extended["q_conditional_bh"]
            .lt(0.05).sum()
        )
}


# ============================================================
# 7. EXPORT RESULTS
# ============================================================

species_sizes.to_csv(
    OUT / "genomes_per_species.tsv",
    sep="\t",
    index=False
)

species_distribution.to_csv(
    OUT / "species_sample_size_distribution.tsv",
    sep="\t",
    index=False
)

informative.to_csv(
    OUT / "informative_sample_sizes.tsv",
    sep="\t",
    index=False
)

extended.to_csv(
    OUT / "marker_associations_extended_sample_sizes.tsv",
    sep="\t",
    index=False,
    na_rep="NA"
)

extended.to_csv(
    OUT / "marker_associations_extended_sample_sizes.csv",
    index=False,
    na_rep="NA"
)

(
    OUT / "informative_sample_sizes_summary.json"
).write_text(
    json.dumps(summary, indent=2) + "\n",
    encoding="utf-8"
)


# ============================================================
# 8. PRINT RESULTS
# ============================================================

print(json.dumps(summary, indent=2))

print("\n=== SPECIES SAMPLE SIZE DISTRIBUTION ===")

print(
    species_distribution.round(4)
    .to_string(index=False)
)

print("\n=== INFORMATIVE GENOME DISTRIBUTION ===")

print(
    evaluable["genomes_in_informative_species"]
    .value_counts()
    .sort_index()
    .rename_axis("informative_genomes")
    .reset_index(name="marker_pairs")
    .to_string(index=False)
)

print("\nSTATUS: PASS")

print(f"Results: {OUT.resolve()}")
