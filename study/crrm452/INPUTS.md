# CRRM452 input contract

[data_sources.tsv](data_sources.tsv) catalogs the study records and populations used for the
revision. [prepared_input_sources.tsv](prepared_input_sources.tsv) maps each expected file to
its accession or provider, access status, expected bytes and SHA-256. The manuscript uses
Table 1 for the study-source inventory. [prepared_source_layout.tsv](prepared_source_layout.tsv)
records the relative layout of the analysis stages that produced the verified files.

## Directory layout and checks

Place files you have obtained or prepared under your own `INPUTS/SECTION/` using the exact
`analysis_path` from [prepared_input_manifest.tsv](prepared_input_manifest.tsv). Expression
CSV files are gzip-compressed feature-by-sample tables with identifiers in the first column.
Use the corresponding metadata CSV for that same sample set and order. The clinical design
CSVs carry the fixed cohort rows and model specification. Native-profile NPZs and Parquet files
retain the gene, profile and cell-row keys expected by the cellular scripts. The schemas and
selection rules are implemented in the relevant `analysis/SECTION/scripts/` files.

`run_scoring.py` checks bytes and SHA-256 before copying inputs to a new working directory.
The full replay consumes 97 prepared files. The other 23 entries document the inputs to the
original clinical declaration. `prepare_inputs.py --section SECTION` links files from named
source roots for the selected stage and dependencies. With that option omitted, it checks all
120 files. Readers who already have the expected layout can pass it directly to
`run_scoring.py --input-bundle`. Hashes identify the exact artifacts tested. Regenerated gzip
metadata or alternate public processing can produce a different byte stream.

## Discovery counts and host annotation

[discovery/inputs/discovery_libraries.tsv](discovery/inputs/discovery_libraries.tsv) identifies
the 36 public GEO/SRA libraries and matching read checksums. The assembly and software
versions are in [environment/ENVIRONMENT.md](environment/ENVIRONMENT.md). The host recount
scripts in `discovery/scripts/` accept a separate working root for the sample manifest, host
references, and reads. Supply the exact count matrices at the three paths in
[discovery/count_matrix_manifest.tsv](discovery/count_matrix_manifest.tsv). The Ensembl
110 human GTF is also needed for the refit. Its source and recorded byte digest are in
[supplementary_input_manifest.tsv](supplementary_input_manifest.tsv). The refit accepts a
plain or gzip GTF and extracts the gene records. The independent validation starts from
preserved integer count matrices, which remain separate from this release. Genome indexes,
the cotton-rat annotation preparation and read acquisition are upstream of that check.

## External bulk expression

Obtain the GEO series data and the platform files in the source map. The upstream reader
and column-selection logic are in the
[v0.2.0 external preparation script](https://github.com/Shiywa/conserved-host-response-framework/blob/v0.2.0/study/native/phase18_Result2_external_response_20261112/scripts/01_prepare_external_inputs.R).
It documents the per-source processing and uses the earlier declaration and 388-gene panel.
For the 452 replay, use the full eligible projection matrices and the CRRM452 prepared
inputs listed here. In particular, the challenge inputs use the coalesced study family
GSE155237/GSE166161 and the paired participant changes. The exact combined metadata and
larger prepared matrices come from the revision input stage.

### Hamster data workflow

The analysis used `All_compare_for_DEGs.xlsx` from restricted Zenodo record 15953852. Use
the record's access-request option where enabled and obtain the workbook with permission
from the depositor. The unlogged public API exposes the record metadata and omits the
restricted files. Workbook SHA-256 is in [supplementary_input_manifest.tsv](supplementary_input_manifest.tsv).
After access is granted, extract raw counts by author gene ID, the gene annotation, and the
sample sheet. The external preparation code uses the lung and whole-blood count rows for
the `NC` and `MOCK` groups, applies edgeR TMM log CPM and a unique author-symbol projection.
The resulting count-derived log-expression and metadata files occupy the
`external/data/processed/PRJNA1271255_*` paths. The SRA BioProject is an alternate source of
reads. The verified run used the author's workbook. [Zenodo source](https://zenodo.org/records/15953852)
· [BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1271255).

## Pediatric clinical datasets

The three GEO records supply the original expression and phenotype records. See the
[clinical raw-preparation reader](https://github.com/Shiywa/conserved-host-response-framework/blob/v0.2.0/study/native/phase20_Result3_clinical_analysis_20261112/scripts/02_prepare_clinical_inputs.R)
and `analysis/clinical/parameters/clinical_analysis_plan_v1.json` for cohort, unit, and
design definitions. Put the four prepared expression matrices and matching metadata
under `clinical/data/processed/`. The two GSE246622 views use the same author-defined
otherwise-healthy cohort. Use the fixed numeric design tables and the verified acute–recovery
pair table under `clinical/models/` and `clinical/tables/`. Some source phenotypes are
public. The assembled individual-level covariate, design and visit-link files remain separate
from this code release. A public accession alone does not identify the exact joined input.

## Clinical comparators

Use the declared gene/feature mappings, the published neutrophil list, the two score variants
and the Hallmark reference recorded in the plan. Retrieve the MSigDB files under its access
conditions. The CyTOF and author-trait source files are pinned to the author repository commit
in the source map. Join them to the matching GSE246622 clinical cohort using the recorded
population and subject-to-profile rules. The analysis-ready crosswalk, composition and
clinical tables are kept outside the release. `clinical_incremental` requires the clinical
scoring stage. The declaration-only source hashes document provenance, while the runner uses
the recorded prepared matrices and comparator-coverage table.

## Cellular inputs

Recreate or obtain the matching curated resource and prepared profiles from the listed
GEO, Zenodo and atlas sources. The code uses preserved cell-row and gene availability
mapping, native mean-expression profiles, pseudobulks and study-level group definitions.
The preparation entry points in the previous release's [cellular workflow](https://github.com/Shiywa/conserved-host-response-framework/blob/v0.2.0/study/WORKFLOWS.md)
and the 452 archive describe the required projections and profile schema. For example, the
infant PBMC age and sex covariates come from the deposited GSE283746 fields. The scoring
shape uses `analysis_unit`, `age_months` and `sex`; the recorded file also maps these to
accessions and participant keys. The actual joined table remains separate. Distinguish that
public origin from permission to redistribute the combined metadata.

[curated_resource_manifest.tsv](curated_resource_manifest.tsv) identifies the extra files
and exact paths under `--resource-root` used by scoring or the Figure S5 source-subset check.
Its SHA-256 values are for the curated files. Study downloads must be prepared to that
schema and mapped to the same gene and cell axes. The full local curated atlas, including
the author-reviewed participant/row crosswalk and detailed phenotype fields, is a separate
prerequisite. Exact precomputed pseudobulk arrays are listed under `Result4_analysis/data/`.
The optional extraction paths also use the corresponding source H5AD with feature metadata.
Source downloads alone are insufficient to reproduce those curated inputs byte for byte.

## Whole-blood virus comparisons

Use GSE38900/GPL6884 and GSE42026. See
[the array preparation code](https://github.com/Shiywa/conserved-host-response-framework/blob/v0.2.0/study/native/Result5_analysis/scripts/01_prepare_arrays.R)
for platform matching and source groups. Supply the gene-by-sample matrices and clinical
manifests in `Result5_analysis/data/`. The infant PBMC and dendritic cell computations also
use the Result4 profiles and the recorded cross-study case/unit alignment.

## Host perturbations

GSE179353 supplies the deposited culture abundance matrix and sample-group assignments.
Supply the verified human TPM matrix and sample manifest in `Result6_analysis/data/`.
GSE291797 supplies the mouse perturbation study. The curated mouse host expression, cell-row
annotations, per-profile means and feature metadata are needed for its exact replay and
the composition sensitivity. Refer to the prepared and curated input manifests for paths.

## Figure source tables

[figure_input_manifest.tsv](figure_input_manifest.tsv) lists each file read by the final
graphics drivers, with sizes and hashes. Place these under `FIGURE_INPUTS/FAMILY/RELATIVE_PATH`.
The figure identifier configuration and the fixed gene definition included with the code
are used directly from the archive. The remaining figure inputs come from the matching
analysis and manuscript assembly stages. Sample-level plot tables are separate prerequisites.
`figures/preparation/` retains the assembly-stage scripts and their explicit roots. The
runner accepts prepared figure tables without the original project directory structure.
Figure S8 uses only the bundled gene membership and annotation sets.
