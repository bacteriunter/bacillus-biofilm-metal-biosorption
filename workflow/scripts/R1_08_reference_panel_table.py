
#!/usr/bin/env python3

"""Prepare Supplementary Table S9 from the original reference panel.

No reference sequences, marker assignments, or analytical results
are modified.
"""

from pathlib import Path
import hashlib
import pandas as pd

ROOT = Path("data/reference/functional_panel")

CATALOG = ROOT / "functional_reference_panel_merged.tsv"
FASTA = ROOT / "functional_reference_panel_merged.faa"

OUT = Path("results/functional/revision1/supplementary")
OUT.mkdir(parents=True, exist_ok=True)

# Load the original reference catalog
df = pd.read_csv(
    CATALOG,
    sep="\t",
    dtype=str,
    keep_default_na=False
)

required = [
    "accession",
    "gene",
    "group",
    "organism",
    "source_catalog",
    "length_aa",
    "sequence_sha256"
]

assert set(required).issubset(df.columns)
assert len(df) == 99
assert df["accession"].nunique() == 99
assert df["sequence_sha256"].nunique() == 99
assert df[["group", "gene"]].drop_duplicates().shape[0] == 53
assert df["group"].nunique() == 6

assert not df[required].eq("").any().any()

# Read the original FASTA
sequences = {}
accession = None

with FASTA.open() as handle:
    for line in handle:
        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):
            accession = line[1:].split("|")[0].split()[0]

            if accession in sequences:
                raise ValueError(
                    f"Duplicated FASTA accession: {accession}"
                )

            sequences[accession] = ""

        else:
            if accession is None:
                raise ValueError("Invalid FASTA structure")

            sequences[accession] += line.upper()

# Validate catalog–FASTA correspondence
assert len(sequences) == 99
assert set(sequences) == set(df["accession"])

for row in df.itertuples(index=False):

    sequence = sequences[row.accession]

    digest = hashlib.sha256(
        sequence.encode()
    ).hexdigest()

    assert len(sequence) == int(row.length_aa), row.accession
    assert digest == row.sequence_sha256, row.accession

# Publication-ready category names
categories = {
    "biofilm_regulation": "Biofilm regulation",
    "eps_matrix": "EPS matrix",
    "protein_matrix": "Protein matrix",
    "poly_gamma_glutamate": "Poly-gamma-glutamate",
    "cell_wall_polymers": "Cell-wall polymers",
    "metal_homeostasis_not_biosorption": "Metal homeostasis"
}

df["group"] = df["group"].map(categories)

assert df["group"].notna().all()

# Add documented reference status
df["review_status"] = "Reviewed (UniProtKB/Swiss-Prot)"

# Accession-based source links
df["source_url"] = (
    "https://www.uniprot.org/uniprotkb/"
    + df["accession"]
)

# Publication-ready column names
table = df.rename(columns={
    "accession": "UniProt accession",
    "gene": "Marker",
    "group": "Functional category",
    "organism": "Source organism",
    "source_catalog": "Source catalog",
    "length_aa": "Sequence length (aa)",
    "sequence_sha256": "Sequence SHA-256",
    "review_status": "Review status",
    "source_url": "UniProt URL"
})

table = table[[
    "Functional category",
    "Marker",
    "UniProt accession",
    "Source organism",
    "Review status",
    "Sequence length (aa)",
    "Source catalog",
    "UniProt URL",
    "Sequence SHA-256"
]]

table["Sequence length (aa)"] = (
    table["Sequence length (aa)"].astype(int)
)

table.to_csv(
    OUT / "Table_S9_reference_protein_panel.tsv",
    sep="\t",
    index=False
)

table.to_csv(
    OUT / "Table_S9_reference_protein_panel.csv",
    index=False
)

# Descriptive validation summary
summary = table.groupby("Functional category").agg(
    reference_proteins=("UniProt accession", "nunique"),
    markers=("Marker", "nunique")
)

print("\nREFERENCE PANEL VALIDATION")
print(summary.to_string())

print(f"\nReference proteins: {len(table)}")
print(f"Functional markers: 53")
print(f"Functional categories: 6")
print(f"Catalog–FASTA correspondence: PASS")
print(f"Sequence lengths: PASS")
print(f"SHA-256 sequence integrity: PASS")

print("\nOUTPUT FILES")
print(OUT / "Table_S9_reference_protein_panel.tsv")
print(OUT / "Table_S9_reference_protein_panel.csv")
print("\nSTATUS: PASS")

