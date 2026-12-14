# Revision workflow — Version 1.1.0

This document identifies the additional analytical scripts
and derived datasets prepared during peer review.

The original analytical workflow and genomic cohort
remain unchanged.

## Reviewer 1

| Script | Purpose |
|---|---|
| R1_01_identity_sensitivity_summary.py | Summarize sequence identity sensitivity analyses |
| R1_04_association_effect_sizes.py | Calculate global association effect sizes and confidence intervals |
| R1_04_supplementary_table.py | Generate supplementary association results |
| R1_05_informative_sample_sizes.py | Characterize informative species and genome counts |
| R1_05_update_table_S8.py | Update Supplementary Table S8 |
| R1_08_reference_panel_table.py | Document the functional reference protein panel |
| R1_minor01_taxonomic_audit.py | Verify species-level taxonomic nomenclature |
| R1_minor04_supplementary_heatmap.py | Generate the enlarged supplementary heatmap |

## Reviewer 2

| Script | Purpose |
|---|---|
| R2_01_retained_hits_summary.py | Summarize sequence identity, query coverage, and E-values |
| R2_03_species_variability.py | Characterize within-species marker variability |
| R2_05_reference_panel_annotations.py | Incorporate protein annotations and protein existence evidence |
| R2_05_reference_panel_bibliography.py | Retrieve function-linked bibliographic evidence from UniProtKB |
| R2_05_finalize_table_S9.py | Generate the final Supplementary Table S9 |

## Script location

All scripts are available in `workflow/scripts/`.

## Analytical outputs

- `results/functional/revision1/`
- `results/functional/revision2/`
- `results/statistics/revision1/`
- `results/statistics/revision2/`
- `results/taxonomy/revision1/`
- `results/figures/revision1/`

## Final supplementary datasets

The definitive supplementary files added or updated
during peer review are available in `results/supplementary/`.

Earlier analytical outputs are retained for traceability.

## External dependencies and reproducibility

Raw genome assemblies, large alignment collections,
NCBI taxonomy dumps, and cached UniProt API responses
are not included in this lightweight public release.

Scripts requiring these inputs depend on their recovery
or regeneration using the documented analytical workflow.

Taxonomic and bibliographic database records may change
over time. Published derived tables preserve the results
obtained during the manuscript revision.

The additional scripts have not been independently
validated as a complete end-to-end workflow.

No original analytical results or scripts were removed
during preparation of this release.
