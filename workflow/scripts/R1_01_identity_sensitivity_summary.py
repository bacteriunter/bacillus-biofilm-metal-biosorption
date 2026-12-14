#!/usr/bin/env python3

"""
Reviewer 1 - Major Comment 1
Sequence identity threshold sensitivity analysis.

Consolidates existing results.
No new alignments or statistical hypothesis tests.
"""

import json
from pathlib import Path

import pandas as pd

# ==========================================================
# 1. PATHS
# ==========================================================

ROOT = Path("results/functional")

OUT = ROOT / "revision1/supplementary"
OUT.mkdir(parents=True, exist_ok=True)

SCENARIOS = {
    "Original": {
        "identity": 0,
        "m28": ROOT / "module28",
        "m31": ROOT / "module31",
        "m32": ROOT / "module32",
        "m36": Path("results/statistics/module36"),
    },
    "Identity_30": {
        "identity": 30,
        "m28": ROOT / "revision1/identity30",
        "m31": ROOT / "revision1/identity30/module31",
        "m32": ROOT / "revision1/identity30/module32",
        "m36": ROOT / "revision1/identity30/module36",
    },
    "Identity_50": {
        "identity": 50,
        "m28": ROOT / "revision1/identity50",
        "m31": ROOT / "revision1/identity50/module31",
        "m32": ROOT / "revision1/identity50/module32",
        "m36": ROOT / "revision1/identity50/module36",
    },
}

GROUP_NAMES = {
    "biofilm_regulation": "Biofilm regulation",
    "cell_wall_polymers": "Cell wall polymers",
    "eps_matrix": "EPS matrix",
    "metal_homeostasis_not_biosorption": "Metal homeostasis",
    "poly_gamma_glutamate": "Poly-gamma-glutamate",
    "protein_matrix": "Protein matrix",
}

# ==========================================================
# 2. FUNCTIONS
# ==========================================================

def read_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def read_tsv(path):
    return pd.read_csv(path, sep="\t")


def percentage(numerator, denominator):
    if denominator == 0:
        return float("nan")
    return 100 * numerator / denominator


# ==========================================================
# 3. VALIDATE INPUT FILES
# ==========================================================

for scenario, paths in SCENARIOS.items():

    required = [
        paths["m28"] / "summary.json",
        paths["m28"] / "gene_presence.tsv",
        paths["m31"] / "summary.json",
        paths["m31"] / "gene_global_prevalence.tsv",
        paths["m32"] / "gene_variance_partition.tsv",
        paths["m36"] / "summary.json",
    ]

    for path in required:
        if not path.is_file():
            raise FileNotFoundError(
                f"{scenario}: missing file {path}"
            )

# ==========================================================
# 4. ORIGINAL BASELINE
# ==========================================================

baseline = SCENARIOS["Original"]

baseline_matrix = read_tsv(
    baseline["m28"] / "gene_presence.tsv"
).set_index("genome")

assert baseline_matrix.shape == (638, 53)
assert baseline_matrix.index.is_unique
assert baseline_matrix.columns.is_unique
assert baseline_matrix.isin([0, 1]).all().all()

baseline_detections = int(
    baseline_matrix.to_numpy().sum()
)

baseline_hits = read_json(
    baseline["m28"] / "summary.json"
)["filtered_annotated_hits"]

# ==========================================================
# 5. CONSOLIDATE SCENARIOS
# ==========================================================

records = {}

for scenario, paths in SCENARIOS.items():

    s28 = read_json(paths["m28"] / "summary.json")
    s31 = read_json(paths["m31"] / "summary.json")
    s36 = read_json(paths["m36"] / "summary.json")

    matrix = read_tsv(
        paths["m28"] / "gene_presence.tsv"
    ).set_index("genome")

    prevalence = read_tsv(
        paths["m31"] / "gene_global_prevalence.tsv"
    )

    variance = read_tsv(
        paths["m32"] / "gene_variance_partition.tsv"
    )

    # Verify that all scenarios use the same genomes
    # and functional markers.

    assert matrix.shape == baseline_matrix.shape
    assert matrix.index.is_unique
    assert matrix.columns.is_unique
    assert set(matrix.index) == set(baseline_matrix.index)
    assert set(matrix.columns) == set(baseline_matrix.columns)
    assert matrix.isin([0, 1]).all().all()

    matrix = matrix.loc[
        baseline_matrix.index,
        baseline_matrix.columns
    ]

    # More restrictive thresholds must not introduce
    # detections absent from the original matrix.

    assert (matrix <= baseline_matrix).all().all()

    assert s28["status"] == "PASS"
    assert s31["status"] == "PASS"
    assert s31["genomes"] == 638
    assert s31["species"] == 123
    assert s36["genomes"] == 638
    assert s36["species"] == 123
    assert s36["tested_pairs"] == 420
    assert s36["permutations"] == 9999
    assert s36["seed"] == 20261026

    assert s28["filter"]["min_percent_identity"] == paths["identity"]
    assert s28["filter"]["max_evalue"] == 1e-5
    assert s28["filter"]["min_query_coverage"] == 0.7

    detections = int(matrix.to_numpy().sum())

    variance["group"] = (
        variance["label"].str.split("::", n=1).str[0]
    )

    # Invariant markers have zero total variance.
    # Their variance fractions are undefined and excluded.

    variable = variance.loc[
        variance["total_binary_variance"] > 0
    ].copy()

    result = {
        "Minimum sequence identity (%)": paths["identity"],
        "Genomes": s31["genomes"],
        "Species": s31["species"],
        "Reference sequences": s28["reference_sequences"],
        "Functional markers": s31["gene_group_labels"],
        "Filtered annotated hits": s28["filtered_annotated_hits"],
        "Retained annotated hits (%)": percentage(
            s28["filtered_annotated_hits"], baseline_hits
        ),
        "Genome-marker detections": detections,
        "Retained genome-marker detections (%)": percentage(
            detections, baseline_detections
        ),
        "Universal markers": s31["universal_labels"],
        "Variable markers": s31["variable_labels"],
        "Undetected markers": s31["undetected_labels"],
        "Median marker prevalence (%)": (
            100 * prevalence["genome_prevalence"].median()
        ),
        "Median between-species variance fraction (%)": (
            100 * variable["between_fraction_of_total"].median()
        ),
        "Median within-species variance fraction (%)": (
            100 * variable["within_fraction_of_total"].median()
        ),
        "Total marker pairs": s36["tested_pairs"],
        "Globally testable pairs": s36["globally_testable_pairs"],
        "Significant global associations": s36[
            "significant_global_fdr05"
        ],
        "Significant global associations among testable pairs (%)":
            percentage(
                s36["significant_global_fdr05"],
                s36["globally_testable_pairs"]
            ),
        "Species-conditioned testable pairs": s36[
            "conditionally_testable_pairs"
        ],
        "Significant species-conditioned associations": s36[
            "significant_conditional_fdr05"
        ],
        "Monte Carlo simulations": s36["permutations"],
    }

    # Category-specific descriptive results.

    for group, name in GROUP_NAMES.items():

        p = prevalence.loc[
            prevalence["group"] == group
        ]

        v = variable.loc[
            variable["group"] == group
        ]

        result[f"{name}: median prevalence (%)"] = (
            100 * p["genome_prevalence"].median()
        )

        result[f"{name}: variable markers"] = len(v)

        result[f"{name}: median between-species variance (%)"] = (
            100 * v["between_fraction_of_total"].median()
        )

        result[f"{name}: median within-species variance (%)"] = (
            100 * v["within_fraction_of_total"].median()
        )

    records[scenario] = result

# ==========================================================
# 6. EXPORT SUPPLEMENTARY TABLE
# ==========================================================

table = pd.DataFrame(records)

table.index.name = "Metric"

table.to_csv(
    OUT / "Table_S_identity_sensitivity.tsv",
    sep="\t",
    float_format="%.4f",
    na_rep="NA"
)

table.to_csv(
    OUT / "Table_S_identity_sensitivity.csv",
    float_format="%.4f",
    na_rep="NA"
)

print("\n=== SEQUENCE IDENTITY SENSITIVITY ANALYSIS ===\n")

print(table.to_string(
    float_format=lambda x: f"{x:.4f}",
    na_rep="NA"
))

print("\nResults saved in:")
print(OUT.resolve())

print("\nSTATUS: PASS")

