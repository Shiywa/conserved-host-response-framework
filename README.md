# CRRM452 manuscript reproducibility

Reader package [`v0.3.1`](https://github.com/Shiywa/conserved-host-response-framework/releases/tag/v0.3.1).

This package groups the analysis and figure source by the six Results sections
of Pathogens manuscript `pathogens-4765442`. The frozen module contains 452 genes,
including 328 upregulated and 124 downregulated genes.

## Read the source in manuscript order

| Results section | Figures | Tables | Source |
| --- | --- | --- | --- |
| 3.1 Discovery | Figure 1, S1, S8 | S1, S10, S11 | [Result 1 source](results/01_discovery.md) |
| 3.2 External evaluation | Figure 2, S2 | S2 | [Result 2 source](results/02_external_evaluation.md) |
| 3.3 Clinical associations | Figure 3, S3, S4 | Table 2, S3, S4 | [Result 3 source](results/03_clinical_associations.md) |
| 3.4 Cellular localization | Figure 4, S5 | S5 | [Result 4 source](results/04_cellular_localization.md) |
| 3.5 Cross-virus comparisons | Figure 5, S6 | S6 | [Result 5 source](results/05_cross_virus.md) |
| 3.6 Host perturbations | Figure 6, S7 | S7 | [Result 6 source](results/06_host_perturbations.md) |

The [shared workflows](Shared_workflows.md) include the analysis drivers and the
script that assembles Tables S1–S8. The [manuscript data workbook](data/manuscript_table_sources.xlsx)
contains the source values for Tables 1, 2, and S9. The
[frozen gene table](data/CRRM452_members_and_evidence.tsv) records the member
identities and directions. The [technical reference](Technical_reference.md)
contains input sources, access conditions, environment pins, and replay checks.

## Run a workflow

From the package directory, restore the verified source files into a new
working directory using Python.

```bash
python prepare_workflows.py replay-source
cd replay-source
python workflows/verify_definition.py
```

Use the recorded figure environment to render Figure S8.

```bash
python workflows/render_figures.py S8 --output figure-s8
```

The restored README lists commands for refitting discovery models, replaying
the downstream analyses, and rendering all figures with the corresponding
prepared inputs. The hamster workbook and individual-level covariates are
obtained under the access terms in the input guide.

The source analysis is frozen at tag `v0.3.0`, commit
`bcb2067cb623f08df47a705c018100314bacdba3`. [Source release](https://github.com/Shiywa/conserved-host-response-framework/releases/tag/v0.3.0)
· [Source version DOI](https://doi.org/10.5281/zenodo.25039495)
