#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

ROOT = Path("results/functional/revision2/comment05")

INPUT = ROOT / "Table_S9_reference_protein_panel_bibliography.tsv"

df = pd.read_csv(INPUT, sep="\t", dtype=str)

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
    "Sequence SHA-256",
    "Function evidence codes",
    "Function-linked PMID",
    "Function-linked DOI",
    "Bibliographic evidence status"
]

final = df[columns].copy()

# Validate panel composition
assert len(final) == 99
assert final["UniProt accession"].is_unique
assert final["Marker"].nunique() == 53
assert final["Functional category"].nunique() == 6
assert final["Protein functional annotation"].notna().all()

# Validate bibliographic evidence
supported = final[
    "Bibliographic evidence status"
] == "Explicit function-linked publication"

assert supported.sum() == 37

assert (
    final.loc[supported, "Function-linked PMID"].notna()
    | final.loc[supported, "Function-linked DOI"].notna()
).all()

# Explicitly identify unavailable bibliographic information
for col in [
    "Function-linked PMID",
    "Function-linked DOI"
]:
    final[col] = final[col].fillna("Not available")

# Export final supplementary table
final.to_csv(
    ROOT / "Table_S9_reference_protein_panel_final.tsv",
    sep="\t",
    index=False
)

final.to_csv(
    ROOT / "Table_S9_reference_protein_panel_final.csv",
    index=False
)

# Summary
print("\nFINAL SUPPLEMENTARY TABLE S9")
print("=" * 60)

print("Records:", len(final))
print("Columns:", len(final.columns))
print("Unique accessions:", final["UniProt accession"].nunique())
print("Functional markers:", final["Marker"].nunique())
print("Functional categories:", final["Functional category"].nunique())

print("\nBIBLIOGRAPHIC EVIDENCE STATUS")
print(final["Bibliographic evidence status"].value_counts())

print("\nMissing cells:", final.isna().sum().sum())

print("\nFinal files:")
print(ROOT / "Table_S9_reference_protein_panel_final.tsv")
print(ROOT / "Table_S9_reference_protein_panel_final.csv")

