
#!/usr/bin/env python3

"""
Taxonomic nomenclature audit of the original 638-genome cohort.

This script does not modify the original species assignments,
genomic matrices, or statistical analyses.
"""

from pathlib import Path
from collections import defaultdict
import json
import pandas as pd

ROOT = Path("results/taxonomy/revision1")

INPUT = ROOT / "original_species.tsv"
NAMES = ROOT / "names.dmp"
NODES = ROOT / "nodes.dmp"

# --------------------------------------------------
# 1. Load original species inventory
# --------------------------------------------------

original = pd.read_csv(INPUT, sep="\t")

assert len(original) == 123
assert original["species"].nunique() == 123
assert original["genomes"].sum() == 638

original_names = set(original["species"])

matches = defaultdict(list)

accepted_classes = {
    "scientific name",
    "synonym",
    "equivalent name",
    "genbank synonym"
}

def parse_dmp(line):
    return [
        field.strip()
        for field in line.rstrip("\n").split("|")[:-1]
    ]

# --------------------------------------------------
# 2. Find original names in NCBI Taxonomy
# --------------------------------------------------

print("Searching original species names...")

with NAMES.open(encoding="utf-8") as handle:

    for line in handle:

        taxid, name, unique_name, name_class = parse_dmp(line)

        if name in original_names:
            if name_class in accepted_classes:

                matches[name].append({
                    "taxid": taxid,
                    "name_class": name_class
                })

candidate_taxids = {
    hit["taxid"]
    for hits in matches.values()
    for hit in hits
}

# --------------------------------------------------
# 3. Retrieve taxonomic nodes
# --------------------------------------------------

print("Retrieving taxonomic hierarchy...")

# Bacterial taxonomic hierarchies are shallow.
# Repeated sequential passes avoid loading all nodes.

nodes = {}
pending = set(candidate_taxids)

while pending:

    requested = pending - set(nodes)

    if not requested:
        break

    with NODES.open(encoding="utf-8") as handle:

        for line in handle:

            fields = parse_dmp(line)

            taxid = fields[0]

            if taxid in requested:

                nodes[taxid] = {
                    "parent": fields[1],
                    "rank": fields[2]
                }

    pending = {
        nodes[taxid]["parent"]
        for taxid in requested
        if taxid in nodes
        and nodes[taxid]["parent"] != taxid
        and nodes[taxid]["rank"] != "genus"
    }

# --------------------------------------------------
# 4. Identify species and genus ancestors
# --------------------------------------------------

def ancestor_at_rank(taxid, rank):

    visited = set()

    while taxid in nodes and taxid not in visited:

        visited.add(taxid)

        node = nodes[taxid]

        if node["rank"] == rank:
            return taxid

        taxid = node["parent"]

    return None

required_taxids = set(candidate_taxids)

for taxid in candidate_taxids:

    for rank in ("species", "genus"):

        ancestor = ancestor_at_rank(taxid, rank)

        if ancestor:
            required_taxids.add(ancestor)

# --------------------------------------------------
# 5. Retrieve current scientific names
# --------------------------------------------------

print("Retrieving current scientific names...")

scientific_names = {}

with NAMES.open(encoding="utf-8") as handle:

    for line in handle:

        taxid, name, unique_name, name_class = parse_dmp(line)

        if taxid in required_taxids:
            if name_class == "scientific name":

                scientific_names[taxid] = name

# --------------------------------------------------
# 6. Audit each original species
# --------------------------------------------------

rows = []

for row in original.itertuples(index=False):

    name = row.species
    hits = matches.get(name, [])

    taxids = sorted({
        hit["taxid"]
        for hit in hits
    })

    record = {
        "original_species": name,
        "genomes": int(row.genomes),
        "matched_taxid": "",
        "matched_name_class": "",
        "matched_rank": "",
        "current_species_taxid": "",
        "current_species": "",
        "current_genus": "",
        "status": ""
    }

    if not taxids:

        record["status"] = "NO_MATCH"

    elif len(taxids) > 1:

        record["matched_taxid"] = ";".join(taxids)
        record["status"] = "AMBIGUOUS_MATCH"

    else:

        taxid = taxids[0]

        species_id = ancestor_at_rank(taxid, "species")
        genus_id = ancestor_at_rank(taxid, "genus")

        current_species = scientific_names.get(
            species_id, ""
        )

        current_genus = scientific_names.get(
            genus_id, ""
        )

        record.update({
            "matched_taxid": taxid,
            "matched_name_class": ";".join(sorted({
                hit["name_class"]
                for hit in hits
            })),
            "matched_rank": nodes.get(
                taxid, {}
            ).get("rank", ""),
            "current_species_taxid": species_id or "",
            "current_species": current_species,
            "current_genus": current_genus
        })

        if not current_species or not current_genus:

            record["status"] = "UNRESOLVED_LINEAGE"

        elif record["matched_rank"] != "species":

            record["status"] = "RANK_REVIEW_REQUIRED"

        elif current_genus != "Bacillus":

            record["status"] = "GENUS_CHANGED"

        elif current_species != name:

            record["status"] = "SPECIES_NAME_CHANGED"

        else:

            record["status"] = "UNCHANGED"

    rows.append(record)

audit = pd.DataFrame(rows)

# --------------------------------------------------
# 7. Identify potential synonym collisions
# --------------------------------------------------

resolved = audit[
    audit["current_species_taxid"] != ""
].copy()

collision_ids = (
    resolved.groupby("current_species_taxid")
    ["original_species"]
    .nunique()
)

collision_ids = collision_ids[
    collision_ids > 1
].index

audit["potential_species_merge"] = (
    audit["current_species_taxid"]
    .isin(collision_ids)
)

collisions = audit[
    audit["potential_species_merge"]
].copy()

review = audit[
    (audit["status"] != "UNCHANGED")
    | audit["potential_species_merge"]
].copy()

# --------------------------------------------------
# 8. Save outputs
# --------------------------------------------------

audit.to_csv(
    ROOT / "taxonomy_audit_123_species.tsv",
    sep="\t",
    index=False
)

review.to_csv(
    ROOT / "taxonomy_cases_for_review.tsv",
    sep="\t",
    index=False
)

collisions.to_csv(
    ROOT / "potential_species_merges.tsv",
    sep="\t",
    index=False
)

summary_table = (
    audit.groupby("status")
    .agg(
        original_species=("original_species", "count"),
        genomes=("genomes", "sum")
    )
    .reset_index()
)

summary_table.to_csv(
    ROOT / "taxonomy_status_summary.tsv",
    sep="\t",
    index=False
)

summary = {
    "original_species": int(len(audit)),
    "original_genomes": int(audit["genomes"].sum()),
    "species_requiring_review": int(len(review)),
    "potential_species_merge_groups": int(len(collision_ids)),
    "original_names_in_merge_groups": int(len(collisions)),
    "genomes_in_merge_groups": int(collisions["genomes"].sum()),
    "status_summary": summary_table.to_dict(orient="records"),
    "original_assignments_modified": False,
    "taxonomy_source": "NCBI Taxonomy taxdump",
    "status": "PASS"
}

with (ROOT / "taxonomy_audit_summary.json").open("w") as handle:

    json.dump(summary, handle, indent=2)

# --------------------------------------------------
# 9. Display results
# --------------------------------------------------

print("\nTAXONOMIC AUDIT SUMMARY")
print(summary_table.to_string(index=False))

print("\nCASES REQUIRING REVIEW")

columns = [
    "original_species",
    "genomes",
    "current_species",
    "current_genus",
    "status",
    "potential_species_merge"
]

if review.empty:

    print("No cases identified.")

else:

    print(review[columns].to_string(index=False))

print("\nPOTENTIAL SPECIES MERGES")

if collisions.empty:

    print("No potential species merges identified.")

else:

    print(collisions[columns].to_string(index=False))

print("\nOUTPUT FILES")
print(ROOT / "taxonomy_audit_123_species.tsv")
print(ROOT / "taxonomy_cases_for_review.tsv")
print(ROOT / "potential_species_merges.tsv")
print(ROOT / "taxonomy_status_summary.tsv")
print(ROOT / "taxonomy_audit_summary.json")

print("\nSTATUS: PASS")
