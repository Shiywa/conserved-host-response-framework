# Supplementary analysis workflows

The stage scripts accept the input paths listed below. [supplementary_input_manifest.tsv](supplementary_input_manifest.tsv) pins the recorded original or prepared files. The v0.2.0 tag documents the source-specific input preparation reused by the revision.

| Output | Executable | Required input stage |
| --- | --- | --- |
| Functional enrichment and gene annotations | `replay_functional_atlas.R` | Place under the functional workflow's `scripts/` directory. Supply the archived analysis plan, the 452 panel, the 9,394 tested genes, and the Reactome 98 and Hallmark 2026.1 annotations under the documented functional work layout. |
| Primary airway comparisons | `compare_primary_epithelium.R REVISION_INPUT_ROOT PANEL_WORK_ROOT` | The prepared GSE231666, GSE270463 and GSE309353 count matrices, sample manifests and original annotation reference. The panel work directory contains `452/core.csv` and `452/sets.json` with the direction-coded module and annotation sets. |
| Cotton-rat time sensitivity | `fit_timepoint_sensitivity.R ATLAS_ROOT REVISION_INPUT_ROOT UNIFIED_DE CRRM452_MEMBERS OUTPUT` | Published GSE297903 count matrix and manifest for 36 libraries, unified native A549 and mouse fits, and the frozen member evidence file. |
| Two-model sensitivity pool | `rebuild_two_model_sensitivity.py RECOUNT_ROOT REVISION_INPUT_ROOT REPLAY_ROOT OUTPUT` and `score_two_model_sensitivity.R` | Source mappings and the saved native model evidence. The resulting 2,153-member pool is supplied under `frozen/`. |
| IFN-only airway responses | `score_airway_interferon.py SETS MEMBERS BACKGROUND INPUT_DIR OUTPUT` | Deposited GSE209727 array profiles and probe annotation, GSE342661 series metadata and count/TPM matrix, and the Gaudet IFN catalog. Use the frozen 452 score definitions. |
| Full granule-score prediction comparisons | `compare_granule_leave_one_profile_out.py INCREMENTAL_REANALYSIS SETS OUTPUT` | The complete clinical conditional stage and the frozen 24-member Reactome-annotated score. |
| Revised supporting tables | `write_table_s10.R`, `write_table_s11.R`, `export_crrm452_review.R` | Stage outputs from time sensitivity, IFN-only scoring, and the processed study-level result tables. |

## Verified supplemental entry points

The working directories below are new directories outside the Git checkout. Copy the frozen
`analysis/external/parameters/frozen_CRRM388.csv` to `EPITHELIAL/452/core.csv`.
Copy the equivalent frozen scoring parameter JSON in `analysis/external/parameters/`
to `EPITHELIAL/452/sets.json`. Its legacy total-score key is retained for compatibility.

```sh
Rscript --vanilla supplements/compare_primary_epithelium.R REVISION_INPUT_ROOT EPITHELIAL
Rscript --vanilla supplements/fit_timepoint_sensitivity.R PROJECT_INPUT_ROOT REVISION_INPUT_ROOT REFIT/reanalysis/de frozen/CRRM452_members_and_evidence.tsv TIMING
python supplements/score_airway_interferon.py frozen/CRRM452_score_sets.json frozen/CRRM452_members_and_evidence.tsv frozen/joint_tested_background.csv IFN_INPUTS IFN_OUTPUT
python supplements/compare_granule_leave_one_profile_out.py REPLAY/clinical_incremental frozen/CRRM452_score_sets.json GRANULE_OUTPUT
```

For the primary-airway check, place the count and selected-pair files in
`phase06_external_validation_figure1/data/processed/` under the revision input root.
The GSE231666 preparation uses
`phase05_mapping_corrected_reconstruction/validation/GSE231666/parameters/human_validation_v2.json`.
Point its `inputs.counts.path` and `inputs.manifest.path` to the separate deposited count file
and frozen pair manifest. The script also reads the original `15_IFN_component_summary.csv`
under the functional comparison stage. The revised tests recompute the 452-gene score.

For time sensitivity, the R script identifies the deposited GSE297903 count matrix,
GEO family SOFT file and archived gene mapping by their explicit paths relative to the
project and revision input roots. Use the three-model refit for the saved A549 and
mouse effects. The cotton-rat time sensitivity has its own published 36-library
setting, distinct from the 24-library discovery contrast.

For the IFN-only analysis, get the exact GEO/platform inputs and the Gaudet supplemental
workbook in the supplementary input manifest. Save the official full GPL21185 annotation
as `GPL21185_full.txt`. Use the workbook's `Table S2 - Interferome Genes` sheet for the
2,201-symbol catalog. The extraction command below uses openpyxl from the figure environment.

```sh
python supplements/prepare_ifn_catalog.py IFN_INPUTS/Gaudet_Supplementary_File_S1.xlsx IFN_INPUTS/Gaudet_2026_IFN_types_I_II.tsv
```

The full-granule prediction comparison starts from the recorded clinical comparator stage
and reads the frozen 24-member score. The two model variants use the same leave-one-profile
partitions and reference models.

For functional annotation, obtain the Hallmark release and the exact Reactome 98 files
listed in [supplements/annotation_source_files.json](supplements/annotation_source_files.json).
The URLs describe the source used for the original snapshot. For endpoints pointing to
a moving release, retrieve the provider's matching archive and verify its digest.
The wrapper stages the fixed 452 panel and 9,394-gene testable background and calls
the original ontology and enrichment code.

```sh
python supplements/run_functional_atlas.py --inputs ANNOTATION_INPUTS --workspace functional-run
```
