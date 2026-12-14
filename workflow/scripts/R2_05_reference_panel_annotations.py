#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

# Input files
CATALOG = Path(
    "data/reference/functional_panel/reference_catalog.tsv"
)

TABLE_S9 = Path(
    "results/functional/revision1/supplementary/"
    "Table_S9_reference_protein_panel.tsv"
)

OUTDIR = Path("results/functional/revision2/comment05")
OUTDIR.mkdir(parents=True, exist_ok=True)

# Load original data
catalog = pd.read_csv(CATALOG, sep="\t")
table = pd.read_csv(TABLE_S9, sep="\t")

# Select original protein annotations
annotations = catalog[
    [
        "uniprot_accession",
        "protein_name",
        "protein_existence",
        "sequence_sha256"
    ]
].copy()

annotations = annotations.rename(columns={
    "uniprot_accession": "UniProt accession",
    "protein_name": "Protein functional annotation",
    "protein_existence": "Protein existence evidence",
    "sequence_sha256": "Sequence SHA-256"
})

annotations = annotations.drop_duplicates()

# Validate accession and sequence correspondence
assert len(table) == 99
assert table["UniProt accession"].is_unique

# Integrate annotations
updated = table.merge(
    annotations,
    on=["UniProt accession", "Sequence SHA-256"],
    how="left",
    validate="one_to_one"
)

# Validate final table
assert len(updated) == 99
assert updated["Protein functional annotation"].notna().all()
assert updated["Protein existence evidence"].notna().all()

# Organize columns
columns = [
    "Functional category",
    "Marker",
    "UniProt accession",
    "Source organism",
    "Protein functional annotation",
    "Protein existence evidence",
    "Review status",
    "Sequence length (aa)",
    "Source catalog",
    "UniProt URL",
    "Sequence SHA-256"
]

updated = updated[columns]

# Export updated supplementary table
updated.to_csv(
    OUTDIR / "Table_S9_reference_protein_panel_annotated.tsv",
    sep="\t",
    index=False
)

updated.to_csv(
    OUTDIR / "Table_S9_reference_protein_panel_annotated.csv",
    index=False
)

# Report
print("\nREFERENCE PANEL ANNOTATION SUMMARY")
print("=" * 70)

print(f"Original supplementary records: {len(table)}")
print(f"Updated supplementary records: {len(updated)}")
print(f"Unique accessions: {updated['UniProt accession'].nunique()}")
print(f"Functional markers: {updated['Marker'].nunique()}")
print(f"Functional categories: {updated['Functional category'].nunique()}")

print(
    "Missing protein annotations:",
    updated["Protein functional annotation"].isna().sum()
)

print(
    "Missing protein existence evidence:",
    updated["Protein existence evidence"].isna().sum()
)

print("\nPROTEIN EXISTENCE EVIDENCE")
print(updated["Protein existence evidence"].value_counts())

print("\nANNOTATION EXAMPLES")
print(updated[
    [
        "Marker",
        "UniProt accession",
        "Protein functional annotation"
    ]
].head(5).to_string(index=False))

print(f"\nResults saved in: {OUTDIR}")

