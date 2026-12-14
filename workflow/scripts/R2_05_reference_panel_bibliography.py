#!/usr/bin/env python3

from pathlib import Path
from urllib.request import Request, urlopen
import json
import time
import pandas as pd

# ==========================================================
# INPUT AND OUTPUT
# ==========================================================

ROOT = Path("results/functional/revision2/comment05")

INPUT = ROOT / "Table_S9_reference_protein_panel_annotated.tsv"

CACHE = ROOT / "uniprot_json"
CACHE.mkdir(parents=True, exist_ok=True)

BASE_URL = "https://rest.uniprot.org/uniprotkb"

table = pd.read_csv(INPUT, sep="\t")

assert len(table) == 99
assert table["UniProt accession"].is_unique

# ==========================================================
# RETRIEVE UNIPROT RECORDS
# ==========================================================

def fetch_record(accession):

    cache_file = CACHE / f"{accession}.json"

    if cache_file.exists():
        return json.loads(
            cache_file.read_text(encoding="utf-8")
        )

    url = f"{BASE_URL}/{accession}.json"

    request = Request(
        url,
        headers={
            "User-Agent": "bmetal-reference-panel/1.0",
            "Accept": "application/json"
        }
    )

    for attempt in range(4):

        try:

            with urlopen(request, timeout=60) as response:
                record = json.load(response)

            cache_file.write_text(
                json.dumps(record, indent=2, ensure_ascii=False),
                encoding="utf-8"
            )

            time.sleep(0.5)

            return record

        except Exception as exc:

            if attempt == 3:
                raise RuntimeError(
                    f"Failed retrieval: {accession}"
                ) from exc

            time.sleep(2 ** (attempt + 1))

# ==========================================================
# EXTRACT FUNCTION-LINKED EVIDENCE
# ==========================================================

reference_rows = []
annotation_rows = []
summary_rows = []

for i, row in table.iterrows():

    accession = row["UniProt accession"]
    marker = row["Marker"]

    print(
        f"[{i + 1:03d}/99] {accession} - {marker}",
        flush=True
    )

    record = fetch_record(accession)

    if record.get("primaryAccession") != accession:
        raise ValueError(
            f"Accession mismatch: {accession}"
        )

    # Index references by citation identifiers
    reference_index = {}

    for ref in record.get("references", []):

        citation = ref.get("citation", {})

        crossrefs = citation.get(
            "citationCrossReferences", []
        )

        for crossref in crossrefs:

            database = crossref.get("database", "")
            identifier = str(crossref.get("id", ""))

            if database and identifier:

                reference_index[
                    (database.lower(), identifier)
                ] = ref

    # Extract FUNCTION comments only
    function_comments = [
        comment
        for comment in record.get("comments", [])
        if comment.get("commentType") == "FUNCTION"
    ]

    functions = []
    evidence_codes = set()
    linked_pmids = set()
    linked_dois = set()
    linked_references = set()
    linked_publications = set()

    for comment in function_comments:

        for item in comment.get("texts", []):

            function_text = item.get("value", "")

            if function_text:
                functions.append(function_text)

            evidences = item.get("evidences", [])

            if not evidences:

                annotation_rows.append({
                    "UniProt accession": accession,
                    "Marker": marker,
                    "Function annotation": function_text,
                    "Evidence code": "",
                    "Evidence source": "",
                    "Evidence identifier": ""
                })

            for evidence in evidences:

                code = evidence.get("evidenceCode", "")
                source = evidence.get("source", "")
                identifier = str(evidence.get("id", ""))

                if code:
                    evidence_codes.add(code)

                annotation_rows.append({
                    "UniProt accession": accession,
                    "Marker": marker,
                    "Function annotation": function_text,
                    "Evidence code": code,
                    "Evidence source": source,
                    "Evidence identifier": identifier
                })

                # Only explicit bibliographic links
                if source.lower() not in ("pubmed", "doi"):
                    continue

                if not identifier:
                    continue

                linked_publications.add(
                    (source.lower(), identifier)
                )

                if source.lower() == "pubmed":
                    linked_pmids.add(identifier)

                if source.lower() == "doi":
                    linked_dois.add(identifier)

                ref = reference_index.get(
                    (source.lower(), identifier), {}
                )

                citation = ref.get("citation", {})

                authors = "; ".join(
                    citation.get("authors", [])
                )

                title = citation.get("title", "")
                year = citation.get("publicationDate", "")
                journal = citation.get("journal", "")

                pmid = (
                    identifier
                    if source.lower() == "pubmed"
                    else ""
                )

                doi = (
                    identifier
                    if source.lower() == "doi"
                    else ""
                )

                for crossref in citation.get(
                    "citationCrossReferences", []
                ):

                    database = crossref.get(
                        "database", ""
                    ).lower()

                    value = str(crossref.get("id", ""))

                    if database == "pubmed":
                        pmid = value

                    elif database == "doi":
                        doi = value

                if pmid:
                    linked_pmids.add(pmid)

                if doi:
                    linked_dois.add(doi)

                if title:

                    formatted_reference = (
                        f"{authors} ({year}). "
                        f"{title}. {journal}."
                    )

                else:

                    formatted_reference = (
                        f"{source}: {identifier}"
                    )

                linked_references.add(
                    formatted_reference
                )

                reference_rows.append({
                    "UniProt accession": accession,
                    "Marker": marker,
                    "Function annotation": function_text,
                    "Evidence code": code,
                    "Evidence source": source,
                    "Evidence identifier": identifier,
                    "Authors": authors,
                    "Publication date": year,
                    "Title": title,
                    "Journal": journal,
                    "PMID": pmid,
                    "DOI": doi,
                    "Reference metadata resolved": (
                        "Yes" if title else "No"
                    )
                })

    if not functions:

        status = "No FUNCTION annotation"

    elif linked_publications:

        status = "Explicit function-linked publication"

    else:

        status = "No explicit function-linked publication"

    summary_rows.append({
        "UniProt accession": accession,
        "Marker": marker,
        "UniProt FUNCTION annotation": " | ".join(
            dict.fromkeys(functions)
        ),
        "Function evidence codes": "; ".join(
            sorted(evidence_codes)
        ),
        "Function-linked PMID": "; ".join(
            sorted(linked_pmids)
        ),
        "Function-linked DOI": "; ".join(
            sorted(linked_dois)
        ),
        "Function-linked references": " | ".join(
            sorted(linked_references)
        ),
        "Bibliographic evidence status": status
    })

# ==========================================================
# EXPORT RESULTS
# ==========================================================

summary = pd.DataFrame(summary_rows)

annotations = pd.DataFrame(
    annotation_rows,
    columns=[
        "UniProt accession",
        "Marker",
        "Function annotation",
        "Evidence code",
        "Evidence source",
        "Evidence identifier"
    ]
).drop_duplicates()

references = pd.DataFrame(
    reference_rows,
    columns=[
        "UniProt accession",
        "Marker",
        "Function annotation",
        "Evidence code",
        "Evidence source",
        "Evidence identifier",
        "Authors",
        "Publication date",
        "Title",
        "Journal",
        "PMID",
        "DOI",
        "Reference metadata resolved"
    ]
).drop_duplicates()

updated = table.merge(
    summary.drop(columns=["Marker"]),
    on="UniProt accession",
    how="left",
    validate="one_to_one"
)

assert len(updated) == 99
assert updated["Marker"].nunique() == 53
assert updated["Functional category"].nunique() == 6

summary.to_csv(
    ROOT / "reference_bibliography_summary.tsv",
    sep="\t",
    index=False
)

annotations.to_csv(
    ROOT / "uniprot_function_evidence.tsv",
    sep="\t",
    index=False
)

references.to_csv(
    ROOT / "uniprot_function_linked_references.tsv",
    sep="\t",
    index=False
)

updated.to_csv(
    ROOT / "Table_S9_reference_protein_panel_bibliography.tsv",
    sep="\t",
    index=False
)

updated.to_csv(
    ROOT / "Table_S9_reference_protein_panel_bibliography.csv",
    index=False
)

# ==========================================================
# REPORT
# ==========================================================

print("\nBIBLIOGRAPHIC EVIDENCE SUMMARY")
print("=" * 70)

print(f"Reference proteins: {len(updated)}")
print(f"Functional markers: {updated['Marker'].nunique()}")
print(f"Functional categories: {updated['Functional category'].nunique()}")

print("\nBIBLIOGRAPHIC EVIDENCE STATUS")

print(
    summary["Bibliographic evidence status"]
    .value_counts()
    .to_string()
)

print("\nFUNCTION-LINKED REFERENCES")

print(f"Reference-evidence records: {len(references)}")

print(
    "Unique PubMed identifiers:",
    references.loc[
        references["PMID"] != "", "PMID"
    ].nunique()
)

print(
    "Unique DOI identifiers:",
    references.loc[
        references["DOI"] != "", "DOI"
    ].nunique()
)

print(
    "Records with unresolved citation metadata:",
    (
        references["Reference metadata resolved"] == "No"
    ).sum()
)

print("\nMARKERS WITH FUNCTION-LINKED PUBLICATIONS")

supported = summary[
    summary["Bibliographic evidence status"]
    == "Explicit function-linked publication"
]

print(
    f"{supported['Marker'].nunique()} "
    f"of {summary['Marker'].nunique()} markers"
)

print("\nEVIDENCE CODES")

print(
    annotations.loc[
        annotations["Evidence code"] != "",
        "Evidence code"
    ].value_counts().to_string()
)

print("\nMARKERS WITHOUT FUNCTION-LINKED PUBLICATIONS")

unsupported = sorted(
    set(summary["Marker"]) - set(supported["Marker"])
)

print(", ".join(unsupported) if unsupported else "None")

print(f"\nResults saved in: {ROOT}")

