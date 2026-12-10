# Input and replay reference

The analysis was replayed with R 4.2.0, edgeR 3.38.4, limma 3.54.2, Python
3.8.17, and SciPy 1.7.3. Figure assembly used a separate Python 3.8.16
environment with Matplotlib 3.6.3. The exact environment and inputs are
preserved below. The verification receipt records 452 member identities and
directions, 21 result tables, 14 figures, and 10 supplementary workbooks.

The prepared-input inventory gives source access conditions and SHA-256
checksums. Use Zenodo record 15953852 to request the hamster count workbook.

## README.md

<!-- source-file {"path":"README.md","bytes":3468,"sha256":"70ae993687d01d294588c12b424c30797042662ef7259df0040efd1564ac8ed5"} -->
~~~~~~~~markdown
# CRRM452 manuscript reproducibility

This package follows the six Results sections of Pathogens manuscript
`pathogens-4765442`. The fixed CRRM contains 452 genes, including 328 upregulated and
124 downregulated. The manuscript's co-first authors are Jing Liu, Zhenhui Gu,
and Ru Xue. [Reader release v0.3.2](https://github.com/Shiywa/conserved-host-response-framework/releases/tag/v0.3.2).

## Find the script by result or figure

| Results section | Figure scripts | Tables |
| --- | --- | --- |
| [3.1 Discovery](results/01_discovery/) | [Figure 1 and S1](results/01_discovery/figures/figure_01_and_s01.py), [Figure S8](results/01_discovery/figures/figure_s08.py) | [Table S1](workflows/build_manuscript_tables.py), [S10](results/01_discovery/supplements/write_table_s10.R), [S11](results/01_discovery/supplements/write_table_s11.R) |
| [3.2 External evaluation](results/02_external_evaluation/) | [Figure 2 and S2](results/02_external_evaluation/figures/figure_02_and_s02.py) | [Table S2](workflows/build_manuscript_tables.py) |
| [3.3 Clinical associations](results/03_clinical_associations/) | [Figure 3 and S3](results/03_clinical_associations/figures/figure_03_and_s03.py), [Figure S4](results/03_clinical_associations/figures/figure_s04.py) | [Table 2 source values](data/manuscript_table_sources.xlsx), [S3 and S4](workflows/build_manuscript_tables.py) |
| [3.4 Cellular localization](results/04_cellular_localization/) | [Figure 4 and S5](results/04_cellular_localization/figures/figure_04_and_s05.py) | [Table S5](workflows/build_manuscript_tables.py) |
| [3.5 Cross-virus comparisons](results/05_cross_virus/) | [Figure 5 and S6](results/05_cross_virus/figures/figure_05_and_s06.py) | [Table S6](workflows/build_manuscript_tables.py) |
| [3.6 Host perturbations](results/06_host_perturbations/) | [Figure 6 and S7](results/06_host_perturbations/figures/figure_06_and_s07.py) | [Table S7](workflows/build_manuscript_tables.py) |

Table 1 is in the [source workbook](data/manuscript_table_sources.xlsx) with accessions linked in the [study-source inventory](docs/inputs/study_sources.tsv).
The [shared table script](workflows/build_manuscript_tables.py) assembles
Tables S1–S8. The [source workbook](data/manuscript_table_sources.xlsx)
also contains both Table 2 panels and the Table S9 gene-evidence values.

## Start the analysis

From this directory, use the [analysis environment](docs/environment/ENVIRONMENT.md)
to check the fixed definition with the included gene-level evidence.

```bash
python workflows/verify_definition.py
```

In the figure environment, reproduce the seven-subset intersections.

```bash
python workflows/render_figures.py S8 --output figure-s8
```

The [input guide](docs/INPUTS.md) gives the checksummed file paths, acquisition
routes, and access conditions. Refit the three discovery models from the
recorded integer counts. Run the downstream analyses with the matching prepared
inputs, then render the figures using the figure inputs. The supplemental
scripts and table commands are indexed in the
[supplementary workflow guide](docs/SUPPLEMENTARY_WORKFLOWS.md).

- [Frozen 452-gene evidence](data/CRRM452_members_and_evidence.tsv)
- [Prepared input manifest](docs/inputs/prepared_inputs.tsv)
- [Verification of 452 genes, 21 result tables, 14 figures, and 10 workbooks](docs/verification/compact_replay.json)
- [Software citation](CITATION.cff) · [MIT license](LICENSE) · [Source notices](docs/THIRD_PARTY_NOTICES.md)
~~~~~~~~

## docs/INPUTS.md

<!-- source-file {"path":"docs/INPUTS.md","bytes":10387,"sha256":"66d1883f6e0892f29f1ee3c8dc74fd93244a2df633fc58497810bac2cd59666f"} -->
~~~~~~~~markdown
# CRRM452 inputs

The [study inventory](inputs/study_sources.tsv) records the cohorts and repositories in Table 1. For each file, the [prepared-input manifest](inputs/prepared_inputs.tsv) gives the accession, access status, file layout, size and SHA-256 used in the manuscript replay.

## Directory layout and checks

Place files you have obtained or prepared under your own `INPUTS/SECTION/` using the exact
`analysis_path` from [prepared input manifest](inputs/prepared_inputs.tsv). Expression
CSV files are gzip-compressed feature-by-sample tables with identifiers in the first column.
Use the corresponding metadata CSV for that same sample set and order. The clinical design
CSVs carry the fixed cohort rows and model specification. Native-profile NPZs and Parquet files
retain the gene, profile and cell-row keys expected by the cellular scripts. The schemas and
selection rules are implemented in the scripts indexed under each Results section in the [README](../README.md).

`run_scoring.py` checks bytes and SHA-256 before copying inputs to a new working directory.
The full replay consumes 97 prepared files. The other 23 entries document the inputs to the
original clinical declaration. `prepare_inputs.py --section SECTION` links files from named
source roots for the selected stage and dependencies. With that option omitted, it checks all
120 files. Readers who already have the expected layout can pass it directly to
`run_scoring.py --input-bundle`. Hashes identify the exact artifacts tested. Regenerated gzip
metadata or alternate public processing can produce a different byte stream.

## Run the workflows

Run these commands from the package root with the [recorded software environment](environment/ENVIRONMENT.md).

```bash
python workflows/refit_discovery.py --counts-root COUNTS --human-gtf GRCh38.110.gtf --workspace refit-run
python workflows/run_scoring.py all --input-bundle INPUTS --resource-root CURATED_RESOURCE --workspace replay-run
python workflows/render_figures.py all --inputs FIGURE_INPUTS --output figure-run
```

Section options in `run_scoring.py --help` and `render_figures.py --help` let readers replay one Results section. Result 3 runs `clinical` followed by `clinical_incremental`, and Result 4 uses the two cellular stages. The shared definitions in `data/` are staged into each isolated replay directory with their original runtime paths and score labels. This preserves the numerical analysis and output schema.

## Discovery counts and host annotation

[discovery library manifest](../data/discovery_libraries.tsv) identifies
the 36 public GEO/SRA libraries and matching read checksums. The assembly and software
versions are in [environment/ENVIRONMENT.md](environment/ENVIRONMENT.md). The host recount
scripts in [Result 1](../results/01_discovery/discovery/scripts/) accept a separate working root for the sample manifest, host
references, and reads. Supply the exact count matrices at the three paths in
[count-matrix manifest](inputs/discovery_count_matrices.tsv). The Ensembl
110 human GTF is also needed for the refit. Its source and recorded byte digest are in
[supplementary input manifest](inputs/supplementary_inputs.tsv). The refit accepts a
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
restricted files. Workbook SHA-256 is in [supplementary input manifest](inputs/supplementary_inputs.tsv).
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
and [clinical analysis plan](../results/03_clinical_associations/analysis/clinical/parameters/clinical_analysis_plan_v1.json) for cohort, unit, and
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

[curated resource manifest](inputs/curated_resources.tsv) identifies the extra files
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

[figure input manifest](inputs/figure_inputs.tsv) lists each file read by the final
graphics drivers, with sizes and hashes. Place these under `FIGURE_INPUTS/FAMILY/RELATIVE_PATH`.
The figure identifier configuration and the fixed gene definition included with the code
are used directly from the archive. The remaining figure inputs come from the matching
analysis and manuscript assembly stages. Sample-level plot tables are separate prerequisites.
The [discovery figure preparation scripts](../results/01_discovery/figures/preparation/) and [cross-result figure staging script](../workflows/setup_plots.py) retain the assembly-stage inputs. The
runner accepts prepared figure tables without the original project directory structure.
Figure S8 uses only the bundled gene membership and annotation sets.
~~~~~~~~

## docs/SUPPLEMENTARY_WORKFLOWS.md

<!-- source-file {"path":"docs/SUPPLEMENTARY_WORKFLOWS.md","bytes":6851,"sha256":"83aa54c646148bba1863f262feeb5d5b446dd6f5f04126aa2454e2b7837e5d6b"} -->
~~~~~~~~markdown
# Supplementary analysis workflows

The stage scripts accept the input paths listed below. [supplementary input manifest](inputs/supplementary_inputs.tsv) pins the recorded original or prepared files. The [input guide](INPUTS.md) records the versions of the source-preparation scripts.

| Output | Executable | Required input stage |
| --- | --- | --- |
| Functional enrichment and gene annotations | `replay_functional_atlas.R` | Place under the functional workflow's `scripts/` directory. Supply the archived analysis plan, the 452 panel, the 9,394 tested genes, and the Reactome 98 and Hallmark 2026.1 annotations under the documented functional work layout. |
| Primary airway comparisons | `compare_primary_epithelium.R REVISION_INPUT_ROOT PANEL_WORK_ROOT` | The prepared GSE231666, GSE270463 and GSE309353 count matrices, sample manifests and original annotation reference. The panel work directory contains `452/core.csv` and `452/sets.json` with the direction-coded module and annotation sets. |
| Cotton-rat time sensitivity | `fit_timepoint_sensitivity.R ATLAS_ROOT REVISION_INPUT_ROOT UNIFIED_DE CRRM452_MEMBERS OUTPUT` | Published GSE297903 count matrix and manifest for 36 libraries, unified native A549 and mouse fits, and the frozen member evidence file. |
| Two-model sensitivity pool | `rebuild_two_model_sensitivity.py RECOUNT_ROOT REVISION_INPUT_ROOT REPLAY_ROOT OUTPUT` and `score_two_model_sensitivity.R` | Source mappings and the saved native model evidence. The resulting 2,153-member pool is supplied under `data/`. |
| IFN-only airway responses | `score_airway_interferon.py SETS MEMBERS BACKGROUND INPUT_DIR OUTPUT` | Deposited GSE209727 array profiles and probe annotation, GSE342661 series metadata and count/TPM matrix, and the Gaudet IFN catalog. Use the frozen 452 score definitions. |
| Full granule-score prediction comparisons | `compare_granule_leave_one_profile_out.py INCREMENTAL_REANALYSIS SETS OUTPUT` | The complete clinical conditional stage and the frozen 24-member Reactome-annotated score. |
| Revised supporting tables | `write_table_s10.R`, `write_table_s11.R`, `export_crrm452_review.R` | Stage outputs from time sensitivity, IFN-only scoring, and the processed study-level result tables. |

## Verified supplemental entry points

Run these commands from the package root. Prepare the primary-airway
score inputs in an empty working directory using the packaged definitions.

```bash
mkdir -p EPITHELIAL/452
cp data/CRRM452_directional_members.csv EPITHELIAL/452/core.csv
python - <<'PY'
from pathlib import Path
sets = Path("data/CRRM452_score_sets.json").read_bytes()
Path("EPITHELIAL/452/sets.json").write_bytes(sets.replace(b'"CRRM452":', b'"CRRM388":', 1))
PY
```

The R script reads the original total-score key from its temporary input.

```sh
Rscript --vanilla results/01_discovery/supplements/compare_primary_epithelium.R REVISION_INPUT_ROOT EPITHELIAL
Rscript --vanilla results/01_discovery/supplements/fit_timepoint_sensitivity.R PROJECT_INPUT_ROOT REVISION_INPUT_ROOT REFIT/reanalysis/de data/CRRM452_members_and_evidence.tsv TIMING
python results/01_discovery/supplements/score_airway_interferon.py data/CRRM452_score_sets.json data/CRRM452_members_and_evidence.tsv data/joint_tested_background.csv IFN_INPUTS IFN_OUTPUT
python results/03_clinical_associations/supplements/compare_granule_leave_one_profile_out.py REPLAY/clinical_incremental data/CRRM452_score_sets.json GRANULE_OUTPUT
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
python results/01_discovery/supplements/prepare_ifn_catalog.py IFN_INPUTS/Gaudet_Supplementary_File_S1.xlsx IFN_INPUTS/Gaudet_2026_IFN_types_I_II.tsv
```

The full-granule prediction comparison starts from the recorded clinical comparator stage
and reads the frozen 24-member score. The two model variants use the same leave-one-profile
partitions and reference models.

For functional annotation, obtain the Hallmark release and the exact Reactome 98 files
listed in [annotation source manifest](../results/01_discovery/supplements/annotation_source_files.json).
The URLs describe the source used for the original snapshot. For endpoints pointing to
a moving release, retrieve the provider's matching archive and verify its digest.
The wrapper stages the fixed 452 panel and 9,394-gene testable background and calls
the original ontology and enrichment code.

```sh
python results/01_discovery/supplements/run_functional_atlas.py --inputs ANNOTATION_INPUTS --workspace functional-run
```


## Assemble manuscript tables

Tables S1–S8 are assembled by `workflows/build_manuscript_tables.py`. Run
the script from a working directory that contains `plots/discovery/tables/`
from the figure input stage. Its two positional arguments are the
CRRM452 replay root and the revision root. The revision root supplies the
analysis tables under `分析/Result*/` and the Table S8 workbook template under
`补充表/`. Workbooks are written to `delivery/补充表/` in the working directory.

Table S10 uses the time-sensitivity output and Table S11 uses the IFN-only
output with the [Hallmark comparison table](../data/TableS11_Hallmark_comparison.tsv). That source table contains the two aggregate rows displayed in Table S11. The manuscript source workbook preserves the visible Table 1, Table 2 and Table S9 cells from the revised submission materials. Their R writers reside in
[Result 1](../results/01_discovery/supplements/). Table 2 aggregate estimates
and the Table S9 gene evidence can be inspected in the
[manuscript source workbook](../data/manuscript_table_sources.xlsx).
~~~~~~~~

## docs/THIRD_PARTY_NOTICES.md

<!-- source-file {"path":"docs/THIRD_PARTY_NOTICES.md","bytes":1202,"sha256":"1ead97e7ddba59a4c821999a829b9ee9197b5c47b783e8d638f8db6dc7fae5ce"} -->
~~~~~~~~markdown
# Code and data provenance

The repository's MIT copyright notice covers the original software and
documentation distributed with this release. Jing Liu is listed in the [software citation](../CITATION.cff).
The manuscript's co-first authors are Jing Liu, Zhenhui Gu, and Ru Xue.

Frozen gene evidence, score definitions, and testing summaries are study
artifacts. The human–mouse projection derives from Igor Dolgalev's babelgene
22.9, distributed under MIT with its own copyright notice. The cotton-rat
projection derives from the stated NCBI/Ensembl host references and the study
orthology processing. Gene Ontology, Reactome and MSigDB source libraries
are obtained separately under their providers' terms. [babelgene package and license](https://cran.r-project.org/web/packages/babelgene/index.html)
· [MSigDB license terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp).

Gene-level regression fixtures contain discovery model estimates and tested
feature identifiers. The matrices, row mappings, clinical covariates,
raw reads, curated single-cell objects and restricted workbook are external
inputs. Use the source identifiers and access instructions in [INPUTS.md](INPUTS.md).
~~~~~~~~

## docs/environment/ENVIRONMENT.md

<!-- source-file {"path":"docs/environment/ENVIRONMENT.md","bytes":1770,"sha256":"7d1672b859db9ad8d375b656d833666cb02389e47366adf84c3df6421bcda2fd"} -->
~~~~~~~~markdown
# Replayed software environment

The isolated numerical replay used Linux x86_64, Python 3.8.17 and R 4.2.0. The Python dependencies used by the selected scripts are pinned in `requirements-replay.txt`. The replay used SciPy 1.7.3. Install the recorded R packages before fitting the discovery and supplementary models. The exact R session information for the native fits is recorded in `discovery-R-sessionInfo.txt`.

The manuscript graphics were assembled with Python 3.8.16, NumPy 1.21.6,
pandas 2.0.3, SciPy 1.9.3, and Matplotlib 3.6.3. The table assembly uses
openpyxl 3.1.2. These pins are in `requirements-figures.txt`. The source-subset
PBMC preparation used the archived PyArrow 8.0.0 environment. The Arial
typeface is a system dependency for matching the figure layout.

| R package | Version |
| --- | --- |
| edgeR | 3.38.4 |
| limma | 3.54.2 |
| jsonlite | 1.8.9 |
| Rcpp | 1.0.11 |
| locfit | 1.5-9.8 |
| statmod | 1.5.0 |
| AnnotationDbi | 1.60.2 |
| org.Hs.eg.db | 3.16.0 |
| GO.db | 3.16.0 |
| digest | 0.6.37 |
| openxlsx | 4.2.5.2 |

## Upstream host recount

The archived host counts used STAR 2.7.4a. Host-reference preparation and orthology code select the matching releases. Runtime executable overrides are `CRRM_STAR_BIN`, `CRRM_DIAMOND_BIN`, and `CRRM_MINIPROT_BIN`. The inspected DIAMOND executable was 2.0.15 and miniprot was 0.17-r279. Downloading the read files also requires curl. The biological inputs are identified by the public discovery manifest.

| Discovery model | Host reference |
| --- | --- |
| A549 | Human GRCh38.p14, Ensembl release 110 |
| Mouse lung | Mouse GRCm38.p6, Ensembl release 102 |
| Cotton-rat lung | NCBI GCA_041721565.1, with the recorded host annotation correction and frozen mouse-to-cotton-rat projection |

~~~~~~~~

## docs/environment/discovery-R-sessionInfo.txt

<!-- source-file {"path":"docs/environment/discovery-R-sessionInfo.txt","bytes":850,"sha256":"cad658a970f836efd24489810c1e57da9792b06988fc39ab71409cd46b789d50"} -->
~~~~~~~~text
R version 4.2.0 (2022-04-22)
Platform: x86_64-pc-linux-gnu (64-bit)
Running under: Ubuntu 20.04.6 LTS

Matrix products: default
BLAS/LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.8.so

locale:
 [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
 [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
 [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
[10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] jsonlite_1.8.9 edgeR_3.38.4   limma_3.54.2  

loaded via a namespace (and not attached):
[1] compiler_4.2.0  Rcpp_1.0.11     splines_4.2.0   grid_4.2.0     
[5] locfit_1.5-9.8  statmod_1.5.0   lattice_0.20-45
~~~~~~~~

## docs/environment/requirements-figures.txt

<!-- source-file {"path":"docs/environment/requirements-figures.txt","bytes":75,"sha256":"5569feaf5053d3c50d11b4f1df073c0ecb5df3715c4015dbe4f25237e6b63a27"} -->
~~~~~~~~text
numpy==1.21.6
pandas==2.0.3
scipy==1.9.3
matplotlib==3.6.3
openpyxl==3.1.2
~~~~~~~~

## docs/environment/requirements-replay.txt

<!-- source-file {"path":"docs/environment/requirements-replay.txt","bytes":68,"sha256":"2e2609b6bd684d77792278c2a44c05714405ac0bdc178f6795ccf4b212bb20c6"} -->
~~~~~~~~text
numpy==1.21.6
pandas==1.5.3
scipy==1.7.3
pyarrow==8.0.0
h5py==3.7.0
~~~~~~~~

## docs/inputs/curated_resources.tsv

<!-- source-file {"path":"docs/inputs/curated_resources.tsv","bytes":1975,"sha256":"57440b89fc1da80b40ee92f7d29989888760b2241ea9dc8f77bef2f91fff0bc5"} -->
~~~~~~~~tsv
resource_path	bytes	sha256	source_entry	used_for
CRRM_revision_work/Result4/data/atlas_cell_metadata.parquet	70389462	fa36682a8841efa8da07a527712fe1a32d8b7f7b58e9690cb42dcd71607740fe	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291797	scoring
DATA/curated_metadata/features/Berg_ALI_var.parquet	801357	9f799458c539052b07cee7f9da4af5e71215c3b1204c98d94d4acb5526a6f02a	https://zenodo.org/records/15705875	scoring
DATA/curated_metadata/features/CD1c_DC_var.parquet	735642	98254b4cc979286c2518e12dec57b9f6b49cb7527e2da231769c67b14633cf95	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417	scoring
DATA/curated_metadata/features/Infant_PBMC_var.parquet	860746	53a6eb181477db671aa499ea03011f0b57ee09d1dc876b8939ad6830584f9994	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746	scoring
DATA/curated_metadata/features/RelA_mouse_var.parquet	434030	baf64da74232973903819d8dc41e2ab8aa2346ef3f023d229a6b156993065934	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291797	scoring
DATA/curated_metadata/features/gene_availability/Berg_ALI.npz	156890	9d65657590efd4e805e285dbf8c0f7418b4a301f7ecf2958a593b94f9daae5df	https://zenodo.org/records/15705875	scoring
DATA/curated_metadata/features/gene_availability/CD1c_DC.npz	156999	3179da5dad9c3fd2eca9f9cf4a2b4a67c06075ff3f3492dc9f53b16eeed7ec47	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417	scoring
DATA/curated_metadata/features/gene_availability/Infant_PBMC.npz	171973	8e6eabd1756aa4c9f066017a01b324250355744d872473ca29532dbd6193b3e9	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746	scoring
DATA/expression/RelA_mouse.h5ad	363594563	1814a2749a8010a51b45a8f6a335e37aef5c87987beb46baaf1e2865ba1ff0ed	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291797	scoring
DATA/expression/Infant_PBMC.h5ad	2034387494	e00999b9f900f14cd7ed92bcb65490cc6f0f596a98034f8ee3fc980387b3a050	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746	Fig. S5 source-subset replay
~~~~~~~~

## docs/inputs/discovery_count_matrices.tsv

<!-- source-file {"path":"docs/inputs/discovery_count_matrices.tsv","bytes":342,"sha256":"57b14b0d1f1189b15a2de4e3e0aa554ff3be4b3dd6e5d84854e22e86a620b02e"} -->
~~~~~~~~tsv
model	path	sha256
A549	A549/host_integer_counts.tsv.gz	58c4b8e4c5c2406ded35f695427b0f900b1b07eb7e045395bb73eaf5084d2e07
mouse	mouse/host_integer_counts.tsv.gz	7963e21d50ea266e07364cfec88087fe757ed5adedc6ea896f8df3a88610a169
cotton_rat	cotton_rat/host_integer_counts.tsv.gz	d5c38666fe938c1a4a0217e3e49889a72b918c67af03d33e172c0a2af6c6f30b
~~~~~~~~

## docs/inputs/figure_inputs.tsv

<!-- source-file {"path":"docs/inputs/figure_inputs.tsv","bytes":12125,"sha256":"4881d9281e9ae230ff19030e1c4bb36b27b2e236053577798f1003ecca001de5"} -->
~~~~~~~~tsv
family	relative_path	bytes	sha256	bundled_path	origin
discovery	parameters/figure_identifier.json	286	f8bfaa45aa38b1ebe4c12a898843aa4c6916e4bb28df151b67ec2a200908bbdd	results/01_discovery/figures/parameters/figure_identifier.json	Bundled frozen definition or figure configuration
discovery	tables/Fig1C_terms.csv	9921	580951b1de27bd1a099273f30804af6dcefa5f902db70dbc3ffc53160940ecf7		Discovery and paired primary-airway preparation
discovery	tables/Fig1D_terms.csv	9167	5402f5faac9661ae4ae2ee8d6b8320f8db947e0ba9bb178c47d646c5a79ca4f9		Discovery and paired primary-airway preparation
discovery	tables/Fig1E_Wang_gene_comparison.csv	2882	85ae0ee1dbbc246c785bacc061d7dcdbff7f5d10e11b68620d66e24ea357742d		Discovery and paired primary-airway preparation
discovery	tables/Fig1G_epithelial_estimates.csv	1536	fdcf1447589502e6b5da4b397363192d4146804492e1777bf24f17f425ad6d9a		Discovery and paired primary-airway preparation
discovery	tables/FigS1C_terms.csv	6628	401e2b1ff8f6d11c65510b02b66f2d37d2bcfa342ceadc12228911b09fd4a50b		Discovery and paired primary-airway preparation
discovery	tables/FigS1D_annotation_matrix.csv	16196	7f6e7f05ac8745cddb8e98c80a5a1a3cb4efff7649d017d660dfb69454fc73aa		Discovery and paired primary-airway preparation
discovery	tables/FigS1E_core_and_expanded.csv	1206	98869921b75ce96493bd767416695bf8ed6b1d0b7b4a88aed7c51ee701d9c597		Discovery and paired primary-airway preparation
discovery	tables/annotation_coverage.csv	371	10bef8fe32f6aae129eded6273bdd69c943335b3b86b64c22bfe15ba1f643538		Discovery and paired primary-airway preparation
discovery	tables/epithelial_paired_changes.csv	8562	cdab3ff5df866288d9b43da43213ac3aa1d7af6b1c4198e418e4a2c18e3ec103		Discovery and paired primary-airway preparation
discovery	tables/member_evidence.csv	3568036	1f8012aff1b2d9f5ab2b2f507f2089da3d977a72ea5fdfe06068451b11e10d74		Discovery and paired primary-airway preparation
discovery	tables/paired_epithelial_scores.csv	11799	36fa47f0c767b9dcc4531c2e7b7c7300853010a24755281f7f2ebd5e4d0b63fb		Discovery and paired primary-airway preparation
external	parameters/frozen_CRRM388.csv	13183	bc87e7f3aea88a325e7d89bfbaa74f7242d5d37503b50f493cb669e6c14d3810	data/CRRM452_directional_members.csv	Bundled frozen definition or figure configuration
external	tables/04_coverage_summary.csv	325	e6deca62f4cad98262c503cda31ac111d4408240aca743bf9f5538e073e91f73		CRRM452 analysis output
external	tables/06_functional_branch_coverage.csv	2751	8a776f609f017e262d5b66758099a188703192bda26d4e18c08352f46f461cb2		CRRM452 analysis output
external	tables/07_primary_response_effects.csv	2081	02510343c65464fb5c5cb7d5c9d901e2da1f750bd6e1e29145dae8efd7336730		CRRM452 analysis output
external	tables/08_primary_functional_effects.csv	11042	0ebf0d224dd03856eb7168727ddca478117e3df04b84c9a82d2f38b2d353d9ce		CRRM452 analysis output
external	tables/09_directional_component_effects.csv	3325	16e749ed3fc0f157af266329e85665873f53cd311130d2d13d2e655e52989450		CRRM452 analysis output
external	tables/10_external_gene_effects.csv	282860	6624e8f44f990c847e99e452bfe7b21e62d1284427fa3110a2e5397959451424		CRRM452 analysis output
external	tables/11_unit_deletion_influence.csv	16830	81c7cac7f81322b96aba3d444d90a7d79af62fb962ecc928d19e0c5e826f6bed		CRRM452 analysis output
external	tables/13_common_member_sensitivity.csv	1278	1bcc1858b90efbd8cfa729e0c15eb0a6cf06f8a020cdf0616f6ddf0e1da632b2		CRRM452 analysis output
external	tables/15_airway_time_effects.csv	1471	55a4d3694e9195aa7aa58a010e461adce2d83e5cf849a893e078a2fc91416460		CRRM452 analysis output
external	tables/16_airway_donor_changes.csv	1303	5b26addf1ea165d37a1466906f2c7e7782142ddd98a37d49f2e0986811e022ed		CRRM452 analysis output
external	tables/18_mouse_strain_time_effects.csv	1564	863f80b9fca16b0a3708c18290a8248e81a0eb13a9b6c4994f7bbf77026ffbd8		CRRM452 analysis output
external	tables/19_human_challenge_effects.csv	915	e4c5091c944d485707e9c070a3a7126b1f98012698887148fc14ada59574e782		CRRM452 analysis output
external	tables/20_human_challenge_donor_changes.csv	2240	f6630dc7361faa0e1ed01a92182163f8c03cecc17d403ae965fb9c339ec91568		CRRM452 analysis output
clinical	gene_relationship_summary.json	553	1842313abd94064eafde383cc4da202d121b2f49b31e97f6553bf66d32f71ff4		CRRM452 analysis output
clinical	tables/06_coverage_summary.csv	120	96d3fa7cf6af026a9bdac383cbc544f8bf501e1618fa904ff56c3adf1cfb1629		CRRM452 analysis output
clinical	tables/07_sample_scores.csv	323729	46c65989acb14433d7122a332346a8505ec5e3458809d90f1775724d21e6256f		CRRM452 analysis output
clinical	tables/08_functional_branch_coverage.csv	1420	5284a6e345c533fc81d2e4693c47017ce9b13ed959a1452373eb1a2a7d088fef		CRRM452 analysis output
clinical	tables/09_total_clinical_effects.csv	991	27b2ed1153163ba311bb3c9cb7df03ceee32629231f29366f664a5b56e71fec8		CRRM452 analysis output
clinical	tables/10_functional_clinical_effects.csv	5644	65e9f396d1be445789fcc2b80fcd964e2585018ee77a73ea6ec71efe23b894bf		CRRM452 analysis output
clinical	tables/11_directional_contributions.csv	1527	0fd314b6310dfd6e423510168fdaba1c5fb0c13fc50b710c0dc462035c6e49c5		CRRM452 analysis output
clinical	tables/13_patient_deletion_influence.csv	41203	3d9fa53163d5797dbcc7a02f27bd6c1e473e4f3bf3354972d02120b878b08f20		CRRM452 analysis output
clinical	tables/17_covariate_adjusted_effects.csv	747	30c0b3482132f6b0130aeac410471134d3c6ba7b7d8c72f3daacf0aa410b3e33		CRRM452 analysis output
clinical	tables/18_paired_recovery_values.csv	4603	38023d6d14cff161aab3349f50595fce5c1d6806dea4da392a46469ff437413f		CRRM452 analysis output
clinical	tables/19_paired_recovery_effects.csv	1669	5f8d74361c3f8067a51152065a0a09034b0feccbedcc94bc578043aaca7dd756		CRRM452 analysis output
clinical	tables/21_common_member_sensitivity.csv	845	a47ba66006cd77ea1bbba07f6c0b8ce7c143a87b8b3b6d672eb06f40aac9ac2a		CRRM452 analysis output
clinical	tables/24_hospitalization_study_strata.csv	340	fdf701e67456a5ac5e9808db70b015ee2df0b7766d8b170f93338822a1188cec		CRRM452 analysis output
clinical	tables/27_infection_severity_gene_map.csv	28593	e5522b537ac34c1f07bb275779943a1533c0de139f1d59b96cb8b9ca8d011a0a		CRRM452 analysis output
clinical	tables/28_patient_bootstrap_gene_map.csv	23383	7c0674465316e09e9ce8f4d9eb7c4c7bfe02e6e949495a1e7fc8217153d636ee		CRRM452 analysis output
clinical	tables/29_disjoint_Mild_split_sensitivity.csv	12451	7348eb929e28e6f011bc34efb8c696b3c0113828037f11ab4020ed60d70e316e		CRRM452 analysis output
clinical_incremental	tables/07_LCN2_ablation_effects.csv	2175	f758ac88b91ec23774f3b74cb28f5909603b3f89f74894819c3d2191b1a73d5a		CRRM452 analysis output
clinical_incremental	tables/08_conditional_clinical_models.csv	8045	973ef8165f03633f674569bd52e854651ec0cc6d7757f1f4d421196893c4f8b7		CRRM452 analysis output
clinical_incremental	tables/10_every_gene_omission_influence.csv	36403	b5a7d961a99a8262d050171e35b3e83ebacb7884b30742820b795a8f3a622973		CRRM452 analysis output
clinical_incremental	tables/14_paired_recovery_ablation.csv	776	42de24b35c0e2fd27e149abdd6d4fdabe01cdd571dd97e422af0efc4cd7563f5		CRRM452 analysis output
clinical_incremental	tables/17_measured_composition_models.csv	1531	c4886d3be0e1bb5ae6f661034082575a899aeacac007f9bc3d2ebcae3078bae8		CRRM452 analysis output
clinical_incremental	tables/20_descriptive_out_of_fold_comparison.csv	1071	d449f83c25f787432f9d05f609d0e4b85bee242c83f19916991d5a54d2941a6b		CRRM452 analysis output
clinical_incremental	tables/editorial_full_branch_models.csv	2956	881d3ea64f22d885fe8fac27c56238e732671456a4c2b635bfc815eca9c52673		CRRM452 analysis output
clinical_incremental	tables/explicit_granule_prediction.csv	2110	4412f220f7cba2d7e32a12dea8370d3d9fd8cc1b2cf378a3ef5078a5e01357df		Manuscript assembly CSV of full and LCN2-omitted prediction metrics
Result4_analysis	results/Berg_three_state_matched_profiles.csv	1446	402552498a630c31b85785950af27df3513bf9f047d3affd496bdcf882b0ca6c		CRRM452 analysis output
Result4_analysis	results/PBMC_author_scope_effects.csv	4016	6e078bffdb937826bb21d3d5b3d93186b490316e0dbbfdd4389dc73b4d5ad56f		Source-subset PBMC analysis from prepared cellular data
Result4_analysis	results/PBMC_composition_standardization.csv	15830	9e1d317b98333f75c4b0068571e3ea2013856ad0970a24b345786a967b55f80a		CRRM452 analysis output
Result4_analysis	results/PBMC_covariate_adjusted_effects.csv	18217	1ac5043101790078d89a6cb4dedbe637022589c38a4b5b44190e9d37a3cfe7dd		CRRM452 analysis output
Result4_analysis	results/atlas_human_lineage_footprint.csv	1424	b848f49b4e5dc26dedc5adbc0d836928035b358beb0351c57ededb215165a2ee		CRRM452 analysis output
Result4_analysis	results/atlas_source_relative_localization.csv	1334	0d03e5503f91121d76699b1cb9fcb5ac0b51c1ed27f827cf47bf0d1bc879ad0d		CRRM452 analysis output
Result4_analysis	results/fixed_gene_contributions.csv	515942	e888305302e2c2f891076232e5c5c32c0832aa3aeae9d93ae89a95e37d487099		CRRM452 analysis output
Result4_analysis	results/measurement_method_sensitivities.csv	26690	b37880af95a7a9811a0f996608d4e58b35df14e8220335e0d79fd01b42f82c62		CRRM452 analysis output
Result4_analysis	results/minimum_cell_sensitivities.csv	44088	bef411be14be4e2391dcda3317a63a18c6e892ae8fbe78e9394e7fce58da43d1		CRRM452 analysis output
Result4_analysis	results/primary_cellular_effects.csv	33454	d3bc227dd910a2be210dd965b561e5fe879bf54cc38fd98a4ff8f99246fe2d8e		CRRM452 analysis output
Result4_analysis	results/score_measurement_coverage.csv	18697	df1dfc537a33ce37a92be51a910e66f09dca66b6085c148a4f6a2116513f4853		CRRM452 analysis output
Result5_analysis	results/DC_time_matched_donor_values.csv	31732	4d8734e9bb7c049a139914634421b2f3e6c09df36e8877c8f64b869291390165		CRRM452 analysis output
Result5_analysis	results/PBMC_composition_effects.csv	1369	274b8ba86bdcd12e374b49c9e197682268e9b114067f9f5b41ec7ea9d71d8a2d		CRRM452 analysis output
Result5_analysis	results/PBMC_rank_composition_effects.csv	912	c9c57acc2e6830fa58c5cbd67a24e499eb72ddb07cfc221183747c5075e344ab		CRRM452 analysis output
Result5_analysis	results/discovery_gene_differences.csv	153366	091bdf2ab63c5b003efe6cbd38046ce7924b8079ec31b9d00f4494d2ef36089a		CRRM452 analysis output
Result5_analysis	results/gene_induction_and_difference.csv	353582	10693eed6d44475b7067e711ef5a2de9f08c0d66f1dd4830a1aa211e7267ad40		CRRM452 analysis output
Result5_analysis	results/locked_gene_replication.csv	28014	9ee32ea8362f9bcc006e8821f98462b09d42fb1340a1b49a6355c99675699197		CRRM452 analysis output
Result5_analysis	results/participant_donor_values.csv	1066934	77c19598d18f2e6faade831194110259b6cf74b6f51ccac1809d7c55be42fcb2		CRRM452 analysis output
Result5_analysis	results/profile_scores.csv	940275	7fd84a5041df3c7174d422a3ea87536227b6bb93d8405d4f9bd051589796cf78		CRRM452 analysis output
Result5_analysis	results/rank_induction_and_replication_effects.csv	14601	af45004d5896ad8a3845c24e1ccfd1123c4b48d44fa144c7ae35ed2cf8b827d8		CRRM452 analysis output
Result5_analysis	results/sensitivity_effects.csv	98741	b27e4818f7b9fff811c2bfc62433a308099447eac182d3028383d8a28e6958b8		CRRM452 analysis output
Result5_analysis	results/virus_comparison_effects.csv	78332	7fc5443bc4b85bad6c81497e84eca9a0510d52a12634b7791d0653e45436e6ad		CRRM452 analysis output
Result6_analysis	results/clinical_gene_alignment.csv	466	1b226f48fb2421cf9b840f3e8bef5f54124f19c2219c13018d105084000c65b5		CRRM452 analysis output
Result6_analysis	results/clinical_gene_alignment_points.csv	6129	7c6d40de05465d5e7589d51932d6b1631a967c1d7ed05cc2620355c6987b98fa		CRRM452 analysis output
Result6_analysis	results/member_omission_ranges.csv	2382	e208683c1ef5f87326dc1e41b9b72c69f8e0ff370a5a7e96fa067b17f089acb5		CRRM452 analysis output
Result6_analysis	results/mouse_identity_composition_effects.csv	1439	34d7d80455530ceb946aa12acbef98fa362009f2b453dfa5b8138f9c8bf42773		CRRM452 analysis output
Result6_analysis	results/profile_scores.csv	396738	68ecd7827fa7a15484eb21429c6728550b6e4c1e03e2c3cd05f374210f391352		CRRM452 analysis output
Result6_analysis	results/score_effects.csv	616455	dbdb46613e86d666481693cf9f67494f3a4290f274d374f96b9e9253ecd7cf32		CRRM452 analysis output
Result6_analysis	results/threshold_sensitivities.csv	60012	3b24e2a13a6b438cd156385d49f6a9e35bca0d3b9dad332e8aaac732b7799953		CRRM452 analysis output
~~~~~~~~

## docs/inputs/prepared_inputs.tsv

<!-- source-file {"path":"docs/inputs/prepared_inputs.tsv","bytes":48199,"sha256":"a235137ebbc134974a8ea46d0ab204782257aa0575d80123d1f246c47307fe11"} -->
~~~~~~~~tsv
analysis_path	bytes	sha256	analysis_role	source_entry	access_scope	preparation_route	root_name	source_relative_path
Result4_analysis/audit/expression_extraction_receipt.json	1435	5dcba3dedfde0b399b94a619300631d9cb274335c308cb398a1c238db282f6bd	Result4_analysis	https://zenodo.org/records/15705875 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746	Curated derived cellular resource	Cellular inputs	recount	reanalysis/panel_impact/cell_extract/audit/expression_extraction_receipt.json
Result4_analysis/data/atlas_cell_metadata.parquet	70389462	fa36682a8841efa8da07a527712fe1a32d8b7f7b58e9690cb42dcd71607740fe	Result4_analysis	https://zenodo.org/records/15705875 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746	Curated derived cellular resource	Cellular inputs	revision	Result4_analysis/data/atlas_cell_metadata.parquet
Result4_analysis/data/native_profiles_Berg_ALI.npz	2024681	ff4947375c3294ad43e9ac350cfb56d2c4de4f6eabd1b6ab63f9b51d07211810	Result4_analysis	https://zenodo.org/records/15705875	Curated derived cellular resource	Cellular inputs	replay	Result4_analysis/data/native_profiles_Berg_ALI.npz
Result4_analysis/data/native_profiles_CD1c_DC.npz	1272984	191247bda383808b6f4ddb96062f4525aa48ed311ff324aba05a5ffe9ae8d8ba	Result4_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417	Curated derived cellular resource	Cellular inputs	replay	Result4_analysis/data/native_profiles_CD1c_DC.npz
Result4_analysis/data/native_profiles_Infant_PBMC.npz	2243258	dbdea477c9065544d4b4a2cedbf74a27e1e276b6033fa2739d1b91c2c38ac98e	Result4_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746	Curated derived cellular resource	Cellular inputs	replay	Result4_analysis/data/native_profiles_Infant_PBMC.npz
Result4_analysis/data/patient_covariates_internal.csv	1589	a6a7b90c77fc67d019c4ed3dba87934c740179892fd38ba901f3bd26b249244b	Result4_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746	Published GEO age/sex; participant-linked extract excluded	Cellular inputs	revision	Result4_analysis/data/patient_covariates_internal.csv
Result4_analysis/data/profile_metadata.csv	191656	7946960e6092917e51176092385434f3bef3c410fea1bcfb15a9a8d61c43b524	Result4_analysis	https://zenodo.org/records/15705875 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746	Curated derived cellular resource	Cellular inputs	replay	Result4_analysis/data/profile_metadata.csv
Result4_analysis/data/profile_row_membership.parquet	34520346	a56f8576b91574578e4f8158700a7f791a53f3d494a79b6dd7ca85fa638590ce	Result4_analysis	https://zenodo.org/records/15705875 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746	Curated derived cellular resource	Cellular inputs	revision	Result4_analysis/data/profile_row_membership.parquet
Result4_analysis/data/pseudobulk_host_counts_Berg_ALI.npz	14084691	5362121c6e891a31f618da7693215564d7b128527610317d7ed479ec2987fa3d	Result4_analysis	https://zenodo.org/records/15705875	Curated derived cellular resource	Cellular inputs	revision	Result4_analysis/data/pseudobulk_host_counts_Berg_ALI.npz
Result4_analysis/data/pseudobulk_host_counts_CD1c_DC.npz	6647122	0f2ff2a922a0afb2d056d40f4f416a44a0074a2bb4532a82e88ff77436e8195c	Result4_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417	Curated derived cellular resource	Cellular inputs	revision	Result4_analysis/data/pseudobulk_host_counts_CD1c_DC.npz
Result4_analysis/data/pseudobulk_host_counts_Infant_PBMC.npz	17165324	c4080dcc971d4992bd7f6f1bb8d7065078e682e84c57911c910f8a143bfd884a	Result4_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746	Curated derived cellular resource	Cellular inputs	revision	Result4_analysis/data/pseudobulk_host_counts_Infant_PBMC.npz
Result4_descriptive_analysis/audit/expression_extraction_receipt.json	5808	40556920bda6594ce5413a951b56fdbe9e8545a2bcbf06d0476a61515cac52dc	Result4_descriptive_analysis	https://zenodo.org/records/15705875 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291797 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE271139 https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274466 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286262 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281623 https://doi.org/10.1038/s41586-021-04345-x https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294640 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE260752 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263271 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE318347 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305372	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/audit/expression_extraction_receipt.json
Result4_descriptive_analysis/data/native_profiles_Berg_ALI.json	371	ab33a9dc863c3bf5455555844c49984491263dbf3104c3cc8962baa07f25a9a6	Result4_descriptive_analysis	https://zenodo.org/records/15705875	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_Berg_ALI.json
Result4_descriptive_analysis/data/native_profiles_Berg_ALI.npz	2024681	ff4947375c3294ad43e9ac350cfb56d2c4de4f6eabd1b6ab63f9b51d07211810	Result4_descriptive_analysis	https://zenodo.org/records/15705875	Curated derived cellular resource	Cellular inputs	replay	Result4_analysis/data/native_profiles_Berg_ALI.npz
Result4_descriptive_analysis/data/native_profiles_CD1c_DC.json	370	9762289a7ef131ec6e5064ac5518d6b2ce666e7fb259fe20f7b44dd269a8429e	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_CD1c_DC.json
Result4_descriptive_analysis/data/native_profiles_CD1c_DC.npz	1272984	191247bda383808b6f4ddb96062f4525aa48ed311ff324aba05a5ffe9ae8d8ba	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417	Curated derived cellular resource	Cellular inputs	replay	Result4_analysis/data/native_profiles_CD1c_DC.npz
Result4_descriptive_analysis/data/native_profiles_Down_syndrome.json	373	44981817c682fff52e8eb1371bf4406bc650817c6b46a2a1f9812ec4a8cb496f	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE271139	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_Down_syndrome.json
Result4_descriptive_analysis/data/native_profiles_Down_syndrome.npz	29262	0f0030d55c8a8591e4beab4f269325b26db603f70431dbd3e98bd4eecb6636f3	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE271139	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_Down_syndrome.npz
Result4_descriptive_analysis/data/native_profiles_HLCA.json	370	3574e33224baf27dd8c75d14b12de4619ad9781e197c7f636fb233052247741e	Result4_descriptive_analysis	https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_HLCA.json
Result4_descriptive_analysis/data/native_profiles_HLCA.npz	3088143	5ca6029449b0361d726ea143f7726205be8298569ec01af868bc885f09c8105c	Result4_descriptive_analysis	https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_HLCA.npz
Result4_descriptive_analysis/data/native_profiles_Infant_PBMC.json	375	2f039d0f35f205f97e1e1ad751ed9617d8c51a23eb1726ef4f1a825dad35cfa9	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_Infant_PBMC.json
Result4_descriptive_analysis/data/native_profiles_Infant_PBMC.npz	2243258	dbdea477c9065544d4b4a2cedbf74a27e1e276b6033fa2739d1b91c2c38ac98e	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746	Curated derived cellular resource	Cellular inputs	replay	Result4_analysis/data/native_profiles_Infant_PBMC.npz
Result4_descriptive_analysis/data/native_profiles_Infant_adult_ALI.json	378	d7996b69a2717961dbc804ac64944cb2209c515b2fb1fd9e13bd7fa5b95e1fc8	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274466	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_Infant_adult_ALI.json
Result4_descriptive_analysis/data/native_profiles_Infant_adult_ALI.npz	48416	2aad1f7d2bd2ab4d6ca052d358dfe30f02119a8d5c3083f39374797bc7423a91	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274466	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_Infant_adult_ALI.npz
Result4_descriptive_analysis/data/native_profiles_RSV_history_wheeze.json	379	86edc9fd87a8e3e0bd055e4bc620fc729a389e384859be7a51aedcf50a223d8a	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286262	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_RSV_history_wheeze.json
Result4_descriptive_analysis/data/native_profiles_RSV_history_wheeze.npz	71785	176a987303b0f56626451cfbcf01351c57afc8153c07b2661a5776cf6f0f8323	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286262	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_RSV_history_wheeze.npz
Result4_descriptive_analysis/data/native_profiles_Sunshine.json	369	09bfc4a968efdc53ac1850a70778500a0c3ca163acaad6ea6e9bbfd779537e46	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281623	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_Sunshine.json
Result4_descriptive_analysis/data/native_profiles_Sunshine.npz	68342	7df6b3df419a0688493a5e527287be9324762bcdfd88b46a49583a0c818cfa53	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281623	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_Sunshine.npz
Result4_descriptive_analysis/data/native_profiles_Yoshida_airway.json	379	a9be0e76d0f9b66cd2c03170180fc103bc9d81051c540388f6ceede31371d343	Result4_descriptive_analysis	https://doi.org/10.1038/s41586-021-04345-x	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_Yoshida_airway.json
Result4_descriptive_analysis/data/native_profiles_Yoshida_airway.npz	579690	ef95fbd128bdb96309a21935832c63c626749592d998177c27027027a536ad2a	Result4_descriptive_analysis	https://doi.org/10.1038/s41586-021-04345-x	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_Yoshida_airway.npz
Result4_descriptive_analysis/data/native_profiles_iAT2_macrophage.json	377	d1238eaa00063da9d6a32c810728d208e9bcb4ee79fa6158530fbf87043f4c98	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294640	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_iAT2_macrophage.json
Result4_descriptive_analysis/data/native_profiles_iAT2_macrophage.npz	91348	c1f3d5b1178ae23ea0ec7deebebd2f0e9b7439188ab811be146d697a553410cd	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294640	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_iAT2_macrophage.npz
Result4_descriptive_analysis/data/native_profiles_iPSC_organoid.json	373	21f16790b098fa95b76f6553baa02b487a468f7f1540b271e434360b64e06993	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE260752 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263271	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_iPSC_organoid.json
Result4_descriptive_analysis/data/native_profiles_iPSC_organoid.npz	142737	7688a27d22a37c40f73cbfcc5783da34661155654e2e183d084e93889bed66d4	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE260752 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263271	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_iPSC_organoid.npz
Result4_descriptive_analysis/data/native_profiles_nasal_submerged_model.json	379	4f73750ca6e8b11e8ccba85990f0232de3805df662d184f47eb4d2ffcfa4a840	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE318347	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_nasal_submerged_model.json
Result4_descriptive_analysis/data/native_profiles_nasal_submerged_model.npz	19012	6c8301b8a52e656f9fb3b6216cf5e15001f72f400ace6cfb13d1bef623e3ae74	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE318347	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_nasal_submerged_model.npz
Result4_descriptive_analysis/data/native_profiles_pathogen_specific_TRM.json	384	398dcc68295ce7a563f18fd60a716768a5941d53aa8584bb76bd6e6d5727ad74	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305372	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_pathogen_specific_TRM.json
Result4_descriptive_analysis/data/native_profiles_pathogen_specific_TRM.npz	400631	4954bc66986e51dcd8d7b350b1769f737386d8287d653d55a9e23eac8529175e	Result4_descriptive_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305372	Curated derived cellular resource	Cellular inputs	replay	Result4_descriptive_analysis/data/native_profiles_pathogen_specific_TRM.npz
Result4_descriptive_analysis/data/profile_metadata.csv	449018	eccf14d713d0491ea8d8dd612eb625c83e15fe1a661698501328cb4b2e691083	Result4_descriptive_analysis	https://zenodo.org/records/15705875 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291797 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE271139 https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274466 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286262 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281623 https://doi.org/10.1038/s41586-021-04345-x https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294640 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE260752 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263271 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE318347 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305372	Curated derived cellular resource	Cellular inputs	revision	Result4_analysis/data/profile_metadata.csv
Result4_descriptive_analysis/data/profile_row_membership.parquet	34520346	a56f8576b91574578e4f8158700a7f791a53f3d494a79b6dd7ca85fa638590ce	Result4_descriptive_analysis	https://zenodo.org/records/15705875 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291797 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE271139 https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274466 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286262 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281623 https://doi.org/10.1038/s41586-021-04345-x https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294640 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE260752 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263271 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE318347 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305372	Curated derived cellular resource	Cellular inputs	revision	Result4_analysis/data/profile_row_membership.parquet
Result5_analysis/data/GSE38900_GPL6884_log_expression.csv.gz	7597681	067626ed15c02e0633e7baf6bc361d3442f35e972f16ae2618d291c593b7e429	Result5_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE38900	Public accession; exact prepared file is excluded	Whole-blood virus comparisons	revision	Result5_analysis/data/GSE38900_GPL6884_log_expression.csv.gz
Result5_analysis/data/GSE38900_GPL6884_sample_metadata.csv	173380	2717a3268099bb0de3f328beece3caead6e249a14bf714d9e8a2928d119f5b96	Result5_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE38900	Public accession; exact prepared file is excluded; individual metadata or design	Whole-blood virus comparisons	revision	Result5_analysis/data/GSE38900_GPL6884_sample_metadata.csv
Result5_analysis/data/GSE42026_log_expression.csv.gz	8580369	1a4dd3785d4b0ead95f2fc42eb1987985fcb6317e3025bd1da383379a4a78d0a	Result5_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42026	Public accession; exact prepared file is excluded	Whole-blood virus comparisons	revision	Result5_analysis/data/GSE42026_log_expression.csv.gz
Result5_analysis/data/GSE42026_sample_metadata.csv	69342	53b53c1bfa6583dd83bbfd01b7c77cb2a4ebf0059c53bcd8adeb7867827f32b2	Result5_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42026	Public accession; exact prepared file is excluded; individual metadata or design	Whole-blood virus comparisons	revision	Result5_analysis/data/GSE42026_sample_metadata.csv
Result5_analysis/data/PBMC_sample_crosswalk.csv	8552	cb7931dfc572fed492a425a8d9d340e74ce753e6a54426470a52ff865c87b1b0	Result5_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE38900 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42026 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417	Cross-study unit and design joins	Whole-blood virus comparisons	revision	Result5_analysis/data/PBMC_sample_crosswalk.csv
Result5_analysis/data/clinical_sample_manifest.csv	314320	906539dd2f34443f1a926eba7bfa7ae98b643cce55a6b4a89f24204552c4bdf1	Result5_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE38900 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42026 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417	Cross-study unit and design joins	Whole-blood virus comparisons	revision	Result5_analysis/data/clinical_sample_manifest.csv
Result5_analysis/data/profile_metadata.csv	162950	a4e1f19a6600463141a87296c173fb3d3e26f29255045cf4b8610b7e38e8ea2a	Result5_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE38900 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42026 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283746 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334417	Cross-study unit and design joins	Whole-blood virus comparisons	revision	Result5_analysis/data/profile_metadata.csv
Result6_analysis/data/human_author_TPM.csv.gz	1014976	2809394b666921a2a7f502c608ede4b07df318dcd239782ce8132313e61655cf	Result6_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179353	Prepared perturbation matrix or group map	Host perturbations	revision	Result6_analysis/data/human_author_TPM.csv.gz
Result6_analysis/data/human_sample_manifest.csv	5173	9c0654f4adda1461d9ccd380e989e1e3184f710c49b756c0753ae03720e20286	Result6_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179353	Prepared perturbation matrix or group map	Host perturbations	revision	Result6_analysis/data/human_sample_manifest.csv
Result6_analysis/data/mouse_expression_profiles.npz	16456076	ae70a2923788d00d090a14f8f14f52aed943bf11b4759f023e310ca7d69893e2	Result6_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291797	Prepared perturbation matrix or group map	Host perturbations	replay	Result6_analysis/data/mouse_expression_profiles.npz
Result6_analysis/data/mouse_profile_metadata.csv	21900	e3f699073023d4b858edbc02a537d3ba50765b985baaa9be6010b84e1881fdf2	Result6_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291797	Prepared perturbation matrix or group map	Host perturbations	revision	Result6_analysis/data/mouse_profile_metadata.csv
Result6_analysis/data/mouse_row_membership.parquet	1356182	a06530de13fbcfb6354347c7a97ec1e8d7e5fd07cb86699da47d99c947a0a8e7	Result6_analysis	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291797	Prepared perturbation matrix or group map	Host perturbations	revision	Result6_analysis/data/mouse_row_membership.parquet
clinical/data/processed/GSE105450_log_expression.csv.gz	261537	c4b82414f228c44ec43df8c1f0ed6cd752b7be2b719049f3665a4cc02ef0e336	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Public accession; exact prepared file is excluded	Pediatric clinical datasets	replay	clinical/data/processed/GSE105450_log_expression.csv.gz
clinical/data/processed/GSE105450_metadata.csv	21567	1f105beb96a189ebe2733417a2b0af0c56b69321f7d32330d87fbcc3bd9da0e5	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Public accession; exact prepared file is excluded; individual metadata or design	Pediatric clinical datasets	revision	clinical_otherwisehealthy_262_r1/main/data/processed/GSE105450_metadata.csv
clinical/data/processed/GSE246622_RMA_log_expression.csv.gz	892724	098c8878d187a235068077d2cbc1ecaf6a325689b4715c218f08cd57b8fecdf0	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded	Pediatric clinical datasets	replay	clinical/data/processed/GSE246622_RMA_log_expression.csv.gz
clinical/data/processed/GSE246622_RMA_metadata.csv	80143	68ebef4822e07f0ae4cb7d3d5260310374c9db6260d0c051bde228c68239f957	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded; individual metadata or design	Pediatric clinical datasets	revision	clinical_otherwisehealthy_262_r1/main/data/processed/GSE246622_RMA_metadata.csv
clinical/data/processed/GSE246622_log_expression.csv.gz	619397	5b0a9d2a2497ebe2530cc07d854b83c1583bec6c834174c3d788bc9ddccef337	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded	Pediatric clinical datasets	replay	clinical/data/processed/GSE246622_log_expression.csv.gz
clinical/data/processed/GSE246622_metadata.csv	79095	daebdea5f1c02b380a327e42e1e5c04eb87236662b81c76520a152e40c90d6ff	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded; individual metadata or design	Pediatric clinical datasets	revision	clinical_otherwisehealthy_262_r1/main/data/processed/GSE246622_metadata.csv
clinical/data/processed/GSE69606_log_expression.csv.gz	140075	0de7f25726c447038d1a388e24d42ddcb15f7f82c0056fd0e25a190363cbdaa9	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69606	Public accession; exact prepared file is excluded	Pediatric clinical datasets	replay	clinical/data/processed/GSE69606_log_expression.csv.gz
clinical/data/processed/GSE69606_metadata.csv	6039	9a8565d80834286906bba81c3dc6349a4f833de19092b5af28ffa22978d1e5de	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69606	Public accession; exact prepared file is excluded; individual metadata or design	Pediatric clinical datasets	revision	clinical_otherwisehealthy_262_r1/main/data/processed/GSE69606_metadata.csv
clinical/data/processed/datasets.json	56	9b660c86cdbc12a1a28a568e78308a4a6178fd5bdbcd92ff28bfaae519153f54	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69606 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Prepared clinical cohort input or audit-only declaration	Pediatric clinical datasets	replay	clinical/data/processed/datasets.json
clinical/logs/native_matrix_verification.json	343	20837bc384fc18e5c7f125e08b0d8be1a108b8e2af0678f633a5ab64baedc861	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69606 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Prepared clinical cohort input or audit-only declaration	Pediatric clinical datasets	revision	phase20_Result3_clinical_analysis_20261112/logs/native_matrix_verification.json
clinical/models/GSE105450_adjusted_design.csv	2644	8575cb0cf074acb58861b175ba6adca8a263744510402ba3d38cd618585c0cfb	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Public accession; exact prepared file is excluded; individual metadata or design	Pediatric clinical datasets	revision	clinical_otherwisehealthy_262_r1/main/models/GSE105450_adjusted_design.csv
clinical/models/GSE105450_unadjusted_design.csv	1546	fdd0efe6c149f634997caaf8a5028db6496cf4c55772fac54d07d97355a7e93f	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Public accession; exact prepared file is excluded; individual metadata or design	Pediatric clinical datasets	revision	clinical_otherwisehealthy_262_r1/main/models/GSE105450_unadjusted_design.csv
clinical/models/GSE246622_adjusted_design.csv	8547	d825939883b92e655c1d00bdde845b5184a78ca0d9f196e3798da23ecb0512a7	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded; individual metadata or design	Pediatric clinical datasets	revision	clinical_otherwisehealthy_262_r1/main/models/GSE246622_adjusted_design.csv
clinical/models/GSE246622_gene_comparison_design.csv	20455	cc707c2119b5357b558fe5db7d29a2b19e74fd49c1a74f65f4ee47b35ae55dc4	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded; individual metadata or design	Pediatric clinical datasets	revision	clinical_otherwisehealthy_262_r1/main/models/GSE246622_gene_comparison_design.csv
clinical/models/GSE246622_unadjusted_design.csv	1893	897666b1bb5458a8151ef84d9d1f5dc46c7c98608e6fdd8a5ec203896df4c5fd	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded; individual metadata or design	Pediatric clinical datasets	revision	clinical_otherwisehealthy_262_r1/main/models/GSE246622_unadjusted_design.csv
clinical/tables/03_verified_recovery_pairs.csv	905	12297457f8848c5ac32ef28a9cb49731e48e5f9508868d5e1944b2a742509e2a	clinical	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69606 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Prepared clinical cohort input or audit-only declaration	Pediatric clinical datasets	revision	clinical_otherwisehealthy_262_r1/main/tables/03_verified_recovery_pairs.csv
clinical_incremental/data/processed/GSE105450_metadata.csv	20941	00c2533cf7cf2a6781525ee83916b37dd4216909ab808ca85aad9ba97ce2da3e	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Public accession; exact prepared file is excluded; individual metadata or design	Clinical comparators	revision	clinical_otherwisehealthy_262_r1/incremental/data/processed/GSE105450_metadata.csv
clinical_incremental/data/processed/GSE105450_target_log_expression.csv.gz	362532	01fdfbbbd792d207d6c767c694cae55033f360813a587c85d158f1f57f080c91	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Public accession; exact prepared file is excluded	Clinical comparators	replay	clinical_incremental/data/processed/GSE105450_target_log_expression.csv.gz
clinical_incremental/data/processed/GSE246622_RMA_metadata.csv	80143	68ebef4822e07f0ae4cb7d3d5260310374c9db6260d0c051bde228c68239f957	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded; individual metadata or design	Clinical comparators	revision	clinical_otherwisehealthy_262_r1/incremental/data/processed/GSE246622_RMA_metadata.csv
clinical_incremental/data/processed/GSE246622_RMA_target_log_expression.csv.gz	1194211	c99f9f2b97d5d4272e7aadc97bdb8025bf74b06b457a5cd8a62e1ec093bd011d	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded	Clinical comparators	replay	clinical_incremental/data/processed/GSE246622_RMA_target_log_expression.csv.gz
clinical_incremental/data/processed/GSE246622_metadata.csv	79095	daebdea5f1c02b380a327e42e1e5c04eb87236662b81c76520a152e40c90d6ff	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded; individual metadata or design	Clinical comparators	revision	clinical_otherwisehealthy_262_r1/incremental/data/processed/GSE246622_metadata.csv
clinical_incremental/data/processed/GSE246622_target_log_expression.csv.gz	827874	4e55f9f6f87bfd8b38d2c83611d53e196710c9d3840f75fd39e471651171a862	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded	Clinical comparators	replay	clinical_incremental/data/processed/GSE246622_target_log_expression.csv.gz
clinical_incremental/data/processed/GSE69606_metadata.csv	5953	7b582a0a77f98eb919d4b1fd2335d4ad7d7be49da1169e9fa093643dc773f0c0	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69606	Public accession; exact prepared file is excluded; individual metadata or design	Clinical comparators	revision	clinical_otherwisehealthy_262_r1/incremental/data/processed/GSE69606_metadata.csv
clinical_incremental/data/processed/GSE69606_target_log_expression.csv.gz	190310	77049c7f33875b45a8ddfa116e68f23294f80384c83080fd915ba983e66540e5	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69606	Public accession; exact prepared file is excluded	Clinical comparators	replay	clinical_incremental/data/processed/GSE69606_target_log_expression.csv.gz
clinical_incremental/tables/02_comparator_coverage.csv	1725	274111df0ac55b49af76834cd94f0c1b3f751ea162c46f2c6ac62b912ef070c9	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69606 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Prepared clinical cohort input or audit-only declaration	Clinical comparators	revision	clinical_otherwisehealthy_262_r1/incremental/tables/02_comparator_coverage.csv
clinical_incremental/tables/03_author_CyTOF_cluster_frequencies.csv	342715	12efeeb1913cbe0a2fd58120d1c78dc94b83ca167cca1b0c8fce70dbe246dbe9	clinical_incremental	https://github.com/JanssenDiscoveryOmics/RESCEU_ImmuneProfiling/tree/c16315dbd28fcab727c70a10f238dbfbb2a0ce6e	Published author source; individual-level join retained separately	Clinical comparators	revision	clinical_otherwisehealthy_262_r1/incremental/tables/03_author_CyTOF_cluster_frequencies.csv
clinical_incremental/tables/04_author_clinical_traits.csv	2740	9104a75b2f6ef630153b96f656374507d5dad6b8f6d0d44cfad16c97569de990	clinical_incremental	https://github.com/JanssenDiscoveryOmics/RESCEU_ImmuneProfiling/tree/c16315dbd28fcab727c70a10f238dbfbb2a0ce6e	Published author source; individual-level join retained separately	Clinical comparators	revision	clinical_otherwisehealthy_262_r1/incremental/tables/04_author_clinical_traits.csv
declared_inputs/09ec27234b82/GSE246622_RMA_full_reference_mapping.csv.gz	385960	09ec27234b82019b2a0cda81886004e92534c656bd4dc8e83a091802204dec9b	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded	Clinical comparators	revision	phase20_Result3_clinical_analysis_20261112/mapping/GSE246622_RMA_full_reference_mapping.csv.gz
declared_inputs/09ec27234b82/GSE246622_full_reference_mapping.csv.gz	385960	09ec27234b82019b2a0cda81886004e92534c656bd4dc8e83a091802204dec9b	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded	Clinical comparators	revision	phase20_Result3_clinical_analysis_20261112/mapping/GSE246622_full_reference_mapping.csv.gz
declared_inputs/12297457f884/03_verified_recovery_pairs.csv	905	12297457f8848c5ac32ef28a9cb49731e48e5f9508868d5e1944b2a742509e2a	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69606 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Prepared clinical cohort input or audit-only declaration	Clinical comparators	revision	phase20_Result3_clinical_analysis_20261112/tables/03_verified_recovery_pairs.csv
declared_inputs/1f105beb96a1/GSE105450_metadata.csv	21567	1f105beb96a189ebe2733417a2b0af0c56b69321f7d32330d87fbcc3bd9da0e5	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Public accession; exact prepared file is excluded; individual metadata or design	Clinical comparators	revision	phase20_Result3_clinical_analysis_20261112/data/processed/GSE105450_metadata.csv
declared_inputs/2693939336d7/GSE246622_metadata.csv	70313	2693939336d7eeea0833889a76f18450c843c73dd8e482488e01069c51c6a161	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded; individual metadata or design	Clinical comparators	revision	phase20_Result3_clinical_analysis_20261112/data/processed/GSE246622_metadata.csv
declared_inputs/2f60233e7be5/RESCEU_datTraits_counts.txt	342783	2f60233e7be5a3a4127bc83bea4f945fa03fe221410f16ecee9976272ed4b23c	clinical_incremental	https://github.com/JanssenDiscoveryOmics/RESCEU_ImmuneProfiling/tree/c16315dbd28fcab727c70a10f238dbfbb2a0ce6e	Published author source; individual-level join retained separately	Clinical comparators	revision	phase22_Result3_incremental_information_20261112/data/public/RESCEU_datTraits_counts.txt
declared_inputs/408f6c5d02c8/MCPcounter_genes.txt	5342	408f6c5d02c8f9bd2f1599c598367881853520934f8ce398a4886a8b296922bb	clinical_incremental	https://github.com/ebecht/MCPcounter	Upstream code/data terms	Clinical comparators	revision	phase22_Result3_incremental_information_20261112/data/public/MCPcounter_genes.txt
declared_inputs/4adba194328e/GSE246622_expression_matrix.csv	203844180	4adba194328efaf9265a95cdbc9ada8b8de17496fea7cc8fc98ef9c9e648d28a	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded	Clinical comparators	project	data/processed/phase1_validation/GSE246622_expression_matrix.csv
declared_inputs/4ce7261f3164/GSE246622_RMA_metadata.csv	71565	4ce7261f31645b065ccf5062afe928a29b73a9b22e336fc9319dc280b6ed0a6f	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded; individual metadata or design	Clinical comparators	revision	phase20_Result3_clinical_analysis_20261112/data/processed/GSE246622_RMA_metadata.csv
declared_inputs/7d423b4f71c2/GSE69606_series_matrix.txt.gz	6292080	7d423b4f71c2a26a631de0a1ea53ce763e1cfb0b0661bd7989ca65868878c50b	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69606	Public source series matrix	Clinical comparators	project	data/raw/GSE69606/GSE69606_series_matrix.txt.gz
declared_inputs/82c72f51d995/frozen_functional_branches.csv	19163	82c72f51d9955899fd06c31439948f40b267f0b98aa6084b030d96b9de0b9030	clinical_incremental	https://github.com/Shiywa/conserved-host-response-framework/releases/tag/v0.2.0	Declaration provenance	Clinical comparators	revision	phase22_Result3_incremental_information_20261112/parameters/frozen_functional_branches.csv
declared_inputs/83232a03a739/GSE105450_full_reference_mapping.csv.gz	593328	83232a03a739079a460e56b753b070263703ba19b641c2658b9f2cc0fc024b69	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Public accession; exact prepared file is excluded	Clinical comparators	revision	phase20_Result3_clinical_analysis_20261112/mapping/GSE105450_full_reference_mapping.csv.gz
declared_inputs/8575cb0cf074/GSE105450_adjusted_design.csv	2644	8575cb0cf074acb58861b175ba6adca8a263744510402ba3d38cd618585c0cfb	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Public accession; exact prepared file is excluded; individual metadata or design	Clinical comparators	revision	phase20_Result3_clinical_analysis_20261112/models/GSE105450_adjusted_design.csv
declared_inputs/8ab41653918a/GSE246622_gse.rds	90575910	8ab41653918af497735242bbaf45abab7c750c785ebf90db8fab401ccffff699	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded	Clinical comparators	project	data/metadata/GSE246622_gse.rds
declared_inputs/9790853f9253/07_sample_scores.csv	312748	9790853f925308af8e757967603cd9678367c8a1f94c1a30481d7c752522db28	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69606 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Prepared clinical cohort input or audit-only declaration	Clinical comparators	revision	phase20_Result3_clinical_analysis_20261112/tables/07_sample_scores.csv
declared_inputs/9a8565d80834/GSE69606_metadata.csv	6039	9a8565d80834286906bba81c3dc6349a4f833de19092b5af28ffa22978d1e5de	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69606	Public accession; exact prepared file is excluded; individual metadata or design	Clinical comparators	revision	phase20_Result3_clinical_analysis_20261112/data/processed/GSE69606_metadata.csv
declared_inputs/9bc6f5bc050a/RESCEU_datTraits.txt	3097	9bc6f5bc050ac14663a852bb568c47b3e413e22924e91fe86c28748e37aed006	clinical_incremental	https://github.com/JanssenDiscoveryOmics/RESCEU_ImmuneProfiling/tree/c16315dbd28fcab727c70a10f238dbfbb2a0ce6e	Published author source; individual-level join retained separately	Clinical comparators	revision	phase22_Result3_incremental_information_20261112/data/public/RESCEU_datTraits.txt
declared_inputs/a6d45a6a0fe5/frozen_CRRM388.csv	108920	a6d45a6a0fe5818f4215474fdf6fac7caa5207ab3182484027d885b10764652f	clinical_incremental	https://github.com/Shiywa/conserved-host-response-framework/releases/tag/v0.2.0	Declaration provenance	Clinical comparators	revision	phase22_Result3_incremental_information_20261112/parameters/frozen_CRRM388.csv
declared_inputs/ab8b5ea96a32/published_panel_members.csv	2031	ab8b5ea96a32a3a587470d455699bf328e1ce58a661f67e7128497b6ee99e865	clinical_incremental	https://doi.org/10.1128/spectrum.02591-25	Derived published reference list	Clinical comparators	revision	phase22_Result3_incremental_information_20261112/parameters/published_panel_members.csv
declared_inputs/ae0839190bfc/GSE105450_series_matrix.txt.gz	21027325	ae0839190bfce31ebf99c08852cf61f721533528783b8f4d1da29dc808405157	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105450	Public source series matrix	Clinical comparators	project	data/raw/GSE105450/GSE105450_series_matrix.txt.gz
declared_inputs/db6913a51baa/GSE246622_adjusted_design.csv	10471	db6913a51baa64da5474c5df86525e7d09bcdaab840e1263c4590aa051d2e00f	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246622	Public accession; exact prepared file is excluded; individual metadata or design	Clinical comparators	revision	phase20_Result3_clinical_analysis_20261112/models/GSE246622_adjusted_design.csv
declared_inputs/eecaf6dad908/hallmark_2026_1.gmt	48686	eecaf6dad908334ae885406ec72bdc0646d8917588ed7c219fac92fc5363f596	clinical_incremental	https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp	MSigDB access and terms	Clinical comparators	revision	phase22_Result3_incremental_information_20261112/data/public/hallmark_2026_1.gmt
declared_inputs/f515426486cb/GSE69606_full_reference_mapping.csv.gz	655997	f515426486cb908b75ef17434b19ba5181d834200ff9994e053d5949e52311bc	clinical_incremental	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69606	Public accession; exact prepared file is excluded	Clinical comparators	revision	phase20_Result3_clinical_analysis_20261112/mapping/GSE69606_full_reference_mapping.csv.gz
external/data/processed/GSE112956_log_expression.csv.gz	155694	fd06dac47074b97398b57dad5596751b4ec2210d6b14f1ee91795ecc54325799	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112956	Public accession; exact prepared file is excluded	External bulk expression	replay	external/data/processed/GSE112956_log_expression.csv.gz
external/data/processed/GSE112956_metadata.csv	4175	55435024ef0b84e922a97f57a9dad3e328d10d53b0a5ed0d07e30c8938d11403	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112956	Public accession; exact prepared file is excluded; individual metadata or design	External bulk expression	revision	phase18_Result2_external_response_20261112/data/processed/GSE112956_metadata.csv
external/data/processed/GSE119849_log_expression.csv.gz	38341	c215a50dcdc0fd61bd2e670d0e2857f1d2c656dacf8d82efcac96e5d1be89ada	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119849	Public accession; exact prepared file is excluded	External bulk expression	replay	external/data/processed/GSE119849_log_expression.csv.gz
external/data/processed/GSE119849_metadata.csv	1934	b3b9a1d23a6d0f1e5012b2cde4963f5acb0c80dc1b07a84e975b6f07b43c5264	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119849	Public accession; exact prepared file is excluded; individual metadata or design	External bulk expression	revision	phase18_Result2_external_response_20261112/data/processed/GSE119849_metadata.csv
external/data/processed/GSE140226_log_expression.csv.gz	45452	cd24d9a5f54edc36cb413f2653cc94005d737d53de856d7ede4362440d61f5eb	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140226	Public accession; exact prepared file is excluded	External bulk expression	replay	external/data/processed/GSE140226_log_expression.csv.gz
external/data/processed/GSE140226_metadata.csv	2912	abde338cb3dbc42ea4b39782eb86a66010a72a73b1aa9428c9b253f609cc3928	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140226	Public accession; exact prepared file is excluded; individual metadata or design	External bulk expression	revision	phase18_Result2_external_response_20261112/data/processed/GSE140226_metadata.csv
external/data/processed/GSE18170_log_expression.csv.gz	24027	26c2a9edf734e3bc6c49deeedcd7322834c6a9a08ba08da05299f567b4d805e9	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18170	Public accession; exact prepared file is excluded	External bulk expression	replay	external/data/processed/GSE18170_log_expression.csv.gz
external/data/processed/GSE18170_metadata.csv	486	4d27e41f9f490ad541250724268a06d51e70c404a67a496f1ca411245c171dda	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18170	Public accession; exact prepared file is excluded; individual metadata or design	External bulk expression	revision	phase18_Result2_external_response_20261112/data/processed/GSE18170_metadata.csv
external/data/processed/GSE247298_log_expression.csv.gz	163323	d978718cd2bb867d2e009d94be9587ff731b01e228d274fb61186faa15a279ba	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247298	Public accession; exact prepared file is excluded	External bulk expression	replay	external/data/processed/GSE247298_log_expression.csv.gz
external/data/processed/GSE247298_metadata.csv	3965	0747f9d000f141d0f8cd5d1ff26b7d70d15e0ca1eda2ac68f81e0aee1f47c110	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247298	Public accession; exact prepared file is excluded; individual metadata or design	External bulk expression	revision	phase18_Result2_external_response_20261112/data/processed/GSE247298_metadata.csv
external/data/processed/Human_challenge_log_expression.csv.gz	327765	90df21193be19b1782e1e01c77f15c2fa6e3784eb293bbe7773e3eda433bc8cb	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155237 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166161	Prepared; cohort pairing	External bulk expression	replay	external/data/processed/Human_challenge_log_expression.csv.gz
external/data/processed/Human_challenge_metadata.csv	86612	862b6c4f776779e0dc5694ab4c50581edc4d589d19e48b3b308965cccc8cc2d8	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155237 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166161	Prepared; cohort pairing	External bulk expression	revision	phase18_Result2_external_response_20261112/data/processed/Human_challenge_metadata.csv
external/data/processed/PRJNA1271255_Blood_log_expression.csv.gz	25899	34c88444cfdb55921bfc1d8552ad5c093ab5b835a5b1c354906052709656396a	external	https://zenodo.org/records/15953852 https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1271255	Access-request file and derived local input	Hamster data workflow	replay	external/data/processed/PRJNA1271255_Blood_log_expression.csv.gz
external/data/processed/PRJNA1271255_Blood_metadata.csv	1968	e241b8b566b3cec4af8c998c15b5a8f25485a47d2f3bd3ce65676407f2b15680	external	https://zenodo.org/records/15953852 https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1271255	Access-request file and derived local input	Hamster data workflow	revision	phase18_Result2_external_response_20261112/data/processed/PRJNA1271255_Blood_metadata.csv
external/data/processed/PRJNA1271255_Lung_log_expression.csv.gz	30288	7783df5b30d852f7f8e249517d5ef05d5c1c76aee0c689404d2b806d82359a9d	external	https://zenodo.org/records/15953852 https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1271255	Access-request file and derived local input	Hamster data workflow	replay	external/data/processed/PRJNA1271255_Lung_log_expression.csv.gz
external/data/processed/PRJNA1271255_Lung_metadata.csv	1888	a5c45c755fc597eeb1a5201b6fe04b57914de5b02212846329db53297bfc955f	external	https://zenodo.org/records/15953852 https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1271255	Access-request file and derived local input	Hamster data workflow	revision	phase18_Result2_external_response_20261112/data/processed/PRJNA1271255_Lung_metadata.csv
external/data/processed/datasets.json	127	c3aafe9436ccea3f25482474b251e57d62ae94d656092d366e22a89c021d9a61	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247298 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112956 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119849 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140226 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18170 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155237 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166161 https://zenodo.org/records/15953852	Assembled summaries from all external studies	External bulk expression	replay	external/data/processed/datasets.json
external/tables/04_coverage_summary.csv	325	e6deca62f4cad98262c503cda31ac111d4408240aca743bf9f5538e073e91f73	external	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247298 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112956 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119849 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140226 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18170 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155237 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166161 https://zenodo.org/records/15953852	Assembled summaries from all external studies	External bulk expression	replay	external/tables/04_coverage_summary.csv
~~~~~~~~

## docs/inputs/study_sources.tsv

<!-- source-file {"path":"docs/inputs/study_sources.tsv","bytes":7462,"sha256":"b05c7e70d39f019cc8620987627ff35cd50b3744fe402c239865f01fb65da93b"} -->
~~~~~~~~tsv
analysis_role	repository_identifiers	source_and_platform	analyzed_groups
CRRM discovery	GSE231788	Human A549 lung epithelial cell line / Bulk RNA-seq, NextSeq 2000 (GPL30173)	6 cultures at 48 h (3 RSV, 3 mock). Uniform recount.
CRRM discovery	GSE197868	BALB/c mouse lung / Bulk RNA-seq, NovaSeq 6000 (GPL24247)	6 mice at 12 h (3 RSV, 3 control). Uniform recount.
CRRM discovery and time sensitivity	GSE297903	Cotton-rat lung / Bulk RNA-seq, NovaSeq X (GPL35883)	Discovery: 24 animals (6 RSV day 1 and 6 PBS day 0 in each of 2 age strata). Time sensitivity: 36 animals, including 6 RSV day 4 per stratum.
Airway evaluation	GSE231666	Human primary nasal epithelium / Bulk RNA-seq, NextSeq 500 (GPL18573)	44 profiles at 96 h (11 paired RSV/mock donor observations per age stratum in 2 strata).
Airway evaluation	GSE270463	Human primary tracheobronchial epithelium, ALI / Bulk RNA-seq, NovaSeq 6000 (GPL24676)	6 profiles at 72 h (3 donor pairs, RSV vs. mock).
Airway evaluation	GSE309353	Human primary nasal epithelium, ALI / Bulk RNA-seq, NovaSeq 6000 (GPL24676)	12 culture profiles at 20 h (3 donors × 2 conditions × 2 culture replicates). Donor-level analysis of 3 RSV/mock pairs.
External bulk evaluation	GSE247298	Human primary airway epithelium, ALI / Bulk RNA-seq, HiSeq 4000 (GPL20301)	8 donors (4 non-CF, 4 CF), 6 time points per donor (48 profiles). Primary contrast: 24 h vs. baseline in 4 non-CF donors.
External bulk evaluation	GSE112956	Mouse lung, 5 inbred strains / Affymetrix Mouse 430 2.0 array (GPL1261)	44 mice (14 controls, 15 RSV day 1, 15 RSV day 5). Within each strain, 3 per RSV time and 3 controls, except DBA/2J (2 controls).
External bulk evaluation	GSE119849	C57BL/6J mouse lung / Illumina MouseWG-6 v2.0 R2 array (GPL17543)	20 mice (10 RSV at day 2, 10 controls).
External bulk evaluation	GSE140226	BALB/c mouse lung / Bulk RNA-seq, HiSeq 1000 (GPL15103)	12 mice in vehicle groups (3 RSV and 3 mock at day 5, 3 RSV and 3 mock at day 7). Day 5 primary.
External bulk evaluation	GSE18170	Wild-type mouse lung / Agilent Whole Mouse Genome 4×44K array (GPL7202)	6 wild-type mice (3 RSV, 3 control).
External bulk evaluation	PRJNA1271255 / Zenodo 15953852	Syrian hamster lung and blood / Bulk RNA-seq, NovaSeq 6000	Primary lung and secondary blood comparisons each used 4 mock-immunized RSV and 4 uninfected profiles from the same study.
External bulk evaluation	GSE155237 / GSE166161	Human adult nasal mucosa / Bulk RNA-seq, HiSeq 2500 (GPL16791)	91 deduplicated expression profiles from one study. Primary baseline/day 3: 38 pairs (22 infected and 16 uninfected outcomes). Day 7: 13 pairs (9 and 4).
Clinical severity	GSE246622	Pediatric human whole blood / Affymetrix Clariom GO Screen array (GPL31262)	262 profiles (56 healthy, 79 mild, 91 moderate, 36 severe). Strict severity: 36 vs. 79. The RMA sensitivity uses the same profiles.
Clinical severity and recovery	GSE69606	Pediatric human PBMCs / Affymetrix Human U133 Plus 2.0 array (GPL570)	26 acute profiles (9 mild, 9 moderate, 8 severe) and 17 follow-up profiles. Recovery analysis: 15 acute–recovery pairs (7 initially moderate, 8 initially severe).
Clinical hospitalization	GSE105450	Pediatric human whole blood / Illumina HumanHT-12 v4 array (GPL10558)	89 RSV profiles (56 inpatient, 33 outpatient). Source strata: Discovery 24/24 and Validation 32/9, inpatient/outpatient.
Cell composition	RESCEU_ImmuneProfiling / GitHub, linked to GSE246622	Pediatric human blood / Mass cytometry (CyTOF), deposited cluster frequencies	60 matched profiles (12 severe, 22 mild, 26 moderate). Targeted model: 12 severe and 21 mild. Complete matrix: 42 profiles (8 severe, 16 mild, 18 moderate).
Cellular localization and cross-virus	GSE283746	Infant human PBMCs / 10x Genomics scRNA-seq	Primary: 19 RSV, 17 healthy. Cross-virus: 17 acute COVID-19 (15 eligible for monocyte analysis). Context: 68 sample labels and 431,850 cells.
Cellular localization	Zenodo 15705875	Human primary airway epithelium, ALI / 10x Genomics scRNA-seq	6 donors, including 22 matched donor-time strata for the control/bystander/infected-state analysis. Context: 19,600 cells.
Cellular localization and cross-virus	GSE334417	Human blood-derived CD1c+ DC cultures / BD Rhapsody scRNA-seq	3 donors with matched time comparisons at 4, 8 and 18 h. Source groups: untreated, RSV, heat-inactivated RSV and influenza. Context: 40,283 cells.
Cross-virus comparisons	GSE38900	Pediatric human whole blood, Dallas / Illumina HumanWG-6 v3 array (GPL6884)	164 profiles (27 healthy, 91 RSV, 16 influenza, 30 rhinovirus).
Cross-virus comparisons	GSE42026	Pediatric human whole blood, UK / Illumina HumanHT-12 v3 array (GPL6947)	74 profiles (33 healthy, 22 RSV, 19 influenza).
Host perturbation	GSE179353	Human immortalized small-airway epithelium / Bulk RNA-seq, NovaSeq 6000 (GPL24676)	12 culture replicates (4 baseline, 4 RSV, 4 RSV plus BRD4 inhibitor).
Host perturbation	GSE291797	Mouse lung / scRNA-seq, NovaSeq X Plus (GPL34290/GPL35664)	11 lungs at day 21 (4 uninfected vehicle, 3 RSV vehicle, 4 RSV/RelA conditional knockout).
IFN-only sensitivity	GSE209727	Human primary bronchial epithelium / Agilent SurePrint G3 GE array (GPL21185)	27 arrays from 6 donors. Control/IFN-α/β/γ/λ1/λ3: 6/7/3/4/4/3 arrays. Donor pairs per IFN arm: 6/3/4/4/3.
IFN-only sensitivity	GSE342661	Human primary nasal epithelium / Bulk RNA-seq, NovaSeq 6000 (GPL24676)	60 libraries at 24 h (5 donors × 2 source strata × 6 groups). Control and IFN-β/λ1/λ2/λ3/λ4 each have 10 libraries.
Cell atlas context	GSE271139	Human nasal epithelial cultures, trisomy 21/control sources / 10x Genomics scRNA-seq	8 source libraries (4 mock, 4 RSV), 49,930 cells. Two source donors.
Cell atlas context	CELLxGENE HLCA / Collection 6f6d381a-7701-4781-935c-db10d30de293	Human lung and airway, healthy reference / 10x scRNA-seq, multiple protocols	164 source sample labels in 11 components (528,604 cells). Component counts are provided below.
Cell atlas context	GSE274466	Human infant/adult tracheal epithelium, ALI / 10x Genomics scRNA-seq	4 source libraries (2 mock, 2 RSV), 120,729 cells.
Cell atlas context	GSE286262	Human nasal epithelial cultures, wheeze/viral-history cohort / 10x Genomics scRNA-seq	9 source labels (GSM8722221–GSM8722229), 52,943 cells.
Cell atlas context	GSE281623	Human A549 epithelial cells / 10x Genomics scRNA-seq	14 sample labels (6 vehicle, 4 RSV, 4 heat-inactivated RSV), 42,836 cells.
Cell atlas context	Sanger COVID-19 atlas / Release 2, healthy airway subset	Human nasal, tracheal and bronchial airway / 10x Genomics scRNA-seq	54 healthy sample labels (38 nasal, 15 tracheal, 1 bronchial), 114,135 cells.
Cell atlas context	GSE294640	Human iPSC-derived alveolar epithelial and macrophage cultures / 10x Flex scRNA-seq	4 source conditions (unexposed and RSV in monoculture and coculture), 37,983 cells across 1 multiplexed library.
Cell atlas context	GSE260752 / GSE263271	Human iPSC-derived respiratory organoids / 10x Genomics scRNA-seq	4 source libraries (uninfected, RSV, RSV plus nirsevimab, RSV plus palivizumab), 32,393 cells.
Cell atlas context	GSE318347	Human nasal epithelial cultures / SORT-seq scRNA-seq	3 source labels (GSM9492925–GSM9492927), 920 cells (306/307/307).
Cell atlas context	GSE305372	Human lung and lung-draining lymph nodes, tissue-resident memory T cells / 10x Genomics scRNA-seq	46 source sample labels (40 lung, 6 draining-node), 647,625 cells.
~~~~~~~~

## docs/inputs/supplementary_inputs.tsv

<!-- source-file {"path":"docs/inputs/supplementary_inputs.tsv","bytes":3921,"sha256":"b9e06341788da0a87a44c03bb2e33bf33ba7b078568ae913dbb2596018236fb3"} -->
~~~~~~~~tsv
workflow	required_file	bytes	sha256	source_entry	preparation
Discovery refit	Homo_sapiens.GRCh38.110.gtf	1463917491	12582b0db02ebe19c29c5733c6edaa62599fe934af593cb7f24423a14db3186c	https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.gtf.gz	Uncompressed host GTF used for model refit; gzip input is also accepted.
External hamster	All_compare_for_DEGs.xlsx	22005290	45a56555bf132938a6cc54c19dad814573ebfeb4e11a210f810743ed85f02bb0	https://zenodo.org/records/15953852	Request access from the depositor; see INPUTS.md
IFN-only airway	GSE209727_series_matrix.txt.gz	7588959	df5e872c94f9b74f527ccae8061ad0e46324da99afc2ece326f3fe3549694af4	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE209727	See SUPPLEMENTARY_WORKFLOWS.md
IFN-only airway	GPL21185_full.txt	33170767	c4f1dc4dc852e1cbc17a992a7ebab69f543f1fd6b5e92e704a237fb5c67247be	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL21185	See SUPPLEMENTARY_WORKFLOWS.md
IFN-only airway	GSE342661_series_matrix.txt.gz	9934	d2e35872950fe7cda51581faaa8f14a28f7b54bcd71046cae5816c3bdd5ee18f	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE342661	See SUPPLEMENTARY_WORKFLOWS.md
IFN-only airway	GSE342661_counts_tpm.matrix.gz	10325209	ea7ce5a26683f78186b501e18ae6f3f836a2ee2f648cc6077778840d25d285b1	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE342661	See SUPPLEMENTARY_WORKFLOWS.md
IFN-only airway	Gaudet_Supplementary_File_S1.xlsx	175998	4da4869d71b252d26bcef768866678fa11778c6d1183d57a0c0068966193bb68	https://doi.org/10.3390/biology15212018	See SUPPLEMENTARY_WORKFLOWS.md
IFN-only airway	Gaudet_2026_IFN_types_I_II.tsv	28825	845c4ef5bca09a2be849180deea850e81c8a414ed138f1cdc61bdfa55f1082b7	https://doi.org/10.3390/biology15212018	See SUPPLEMENTARY_WORKFLOWS.md
Primary airway	GSE231666_genecounts.csv.gz	8356233	da95fd305528d616cddf79548b17db4b5917d63f2615a33c4a099411415ea182	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE231666	Counts and sample pairing; see SUPPLEMENTARY_WORKFLOWS.md
Primary airway	13_GSE231666_47_library_manifest.csv	12458	6679862110cdc8a65201dfaeae02eb3e3b4c584cd83db017749984eba63784c3	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE231666	Counts and sample pairing; see SUPPLEMENTARY_WORKFLOWS.md
Primary airway	GSE270463_native_counts.csv.gz	496669	5e0d3ebe13db9be2786d2743cfa8fbc824bb4059e19803e8317ead0d3af258d4	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE270463	Prepared counts and donor/condition map.
Primary airway	GSE270463_selected_manifest.csv	2670	179d96680f09329c4b10e4622272a6833eeb4afeda43f0b9f78027501518c728	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE270463	Prepared counts and donor/condition map.
Primary airway	GSE309353_native_counts.csv.gz	786811	2925ca664458444ddee63d39f351b48d46dfc64b9e209ac0e985a7a0d30bfc6c	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309353	Prepared counts and donor/condition map.
Primary airway	GSE309353_selected_manifest.csv	5109	8c36844477409acb01a513d000de311f886a8e24fae101d71b3698808ea99847	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309353	Prepared counts and donor/condition map.
Cotton-rat time sensitivity	GSE297903_family.soft.gz	6550	abb7d21edb08a2f3b3d8ed5377c20c5cf06056dab68410c5a8c866a182d1f087	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297903	Study metadata, integer matrix or recorded feature projection.
Cotton-rat time sensitivity	GSE297903_Niewiesk_36CottonRat_rnaseq_featurecounts_anno.txt.gz	1546507	d29f731b4cb14f4cbf5476d36a6f2200301ff82535ad13874b2fb0e3b001b8e4	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297903	Study metadata, integer matrix or recorded feature projection.
Cotton-rat time sensitivity	cotton_rat_feature_map.csv	15501707	830cd20728e2b2d48656607f37341ac989c57438f5a6e02e523b79039e5555e3	https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297903	Study metadata, integer matrix or recorded feature projection.
~~~~~~~~

## docs/provenance/configuration_provenance.json

<!-- source-file {"path":"docs/provenance/configuration_provenance.json","bytes":2103,"sha256":"daf0a9510d27c1d9e19ab22e2d23e6cab5448ced6a0456cb8a26d5fb99fdc20d"} -->
~~~~~~~~json
[
  {
    "archive_path": "data/cellular_parameters/analysis_plan_v1.json",
    "recorded_plan_sha256": "fe6399ac7abc9198e6481925882d2aca49eb112c36bef449e5f57106a6567448",
    "portable_plan_sha256": "fe6399ac7abc9198e6481925882d2aca49eb112c36bef449e5f57106a6567448"
  },
  {
    "archive_path": "data/cellular_parameters/analysis_plan_v1.json",
    "recorded_plan_sha256": "fe6399ac7abc9198e6481925882d2aca49eb112c36bef449e5f57106a6567448",
    "portable_plan_sha256": "fe6399ac7abc9198e6481925882d2aca49eb112c36bef449e5f57106a6567448"
  },
  {
    "archive_path": "results/05_cross_virus/analysis/Result5_analysis/parameters/analysis_plan_v1.json",
    "recorded_plan_sha256": "e34e6a6006ff62e0da7327977dc7f1b0668ac1b8fbffa9e447e3fddaf6c4c668",
    "portable_plan_sha256": "e6f33b76797e074b53c625398a760183c3e129a39cf2a3d479bc84821eb0f678"
  },
  {
    "archive_path": "results/06_host_perturbations/analysis/Result6_analysis/parameters/analysis_plan_v1.json",
    "recorded_plan_sha256": "89e02ce2cf6b497cbb1ba1363ec78f3830f884014a8c56bbdc29f3fbbe9d0bfc",
    "portable_plan_sha256": "89e02ce2cf6b497cbb1ba1363ec78f3830f884014a8c56bbdc29f3fbbe9d0bfc"
  },
  {
    "archive_path": "results/03_clinical_associations/analysis/clinical/parameters/clinical_analysis_plan_v1.json",
    "recorded_plan_sha256": "bbe66fc132e242d14ad6e4c2454d5444915a52d6a4842d743a84e2441c340ae5",
    "portable_plan_sha256": "fa705f9df1f1510bdcd5ce99233bbc7021be51359a5ec325c0dc0fbeba5a88cf"
  },
  {
    "archive_path": "results/03_clinical_associations/analysis/clinical_incremental/parameters/exploration_plan_v1.json",
    "recorded_plan_sha256": "9105e8d4612e86cdc74a65c2e8277fbd1b0076949724b874c202eb2cc8a7d200",
    "portable_plan_sha256": "7c440af9646fd209f72d4a1d48a327f76cab7314d46914e062168541036e30e8"
  },
  {
    "archive_path": "results/02_external_evaluation/analysis/external/parameters/analysis_plan_v1.json",
    "recorded_plan_sha256": "eac5fbd426ffa4454d1e8eea9b881b4e1c2eaf77dceeac823d7b2727ad80902e",
    "portable_plan_sha256": "841d853755868750b443467c859366d24ee9d7f75ef90ca7325ccfe995952a2c"
  }
]
~~~~~~~~

## docs/provenance/executed_source_manifest.tsv

<!-- source-file {"path":"docs/provenance/executed_source_manifest.tsv","bytes":9981,"sha256":"5dda28e9cd093d7fd85522a470e466e46e18b26f31e41ca2b212bf320958c01d"} -->
~~~~~~~~tsv
archive_path	source_stage	source_sha256	archive_sha256
results/04_cellular_localization/analysis/Result4_analysis/scripts/04_score_and_test_profiles.py	CRRM452 replay/Result4_analysis/scripts/04_score_and_test_profiles.py	3644c11db1815b975531661bea99f717172f9b6eed8d5c08caa4db7ffab616eb	3644c11db1815b975531661bea99f717172f9b6eed8d5c08caa4db7ffab616eb
results/04_cellular_localization/analysis/Result4_analysis/scripts/05_cellular_interpretation.py	CRRM452 replay/Result4_analysis/scripts/05_cellular_interpretation.py	c13d70464cc56fa09e4bdc17c5195e96036262a3a177a18ecb4564e8c22502a6	c13d70464cc56fa09e4bdc17c5195e96036262a3a177a18ecb4564e8c22502a6
results/04_cellular_localization/analysis/Result4_analysis/scripts/07_measurement_robustness.py	CRRM452 replay/Result4_analysis/scripts/07_measurement_robustness.py	f93911e4ff2d372d9ce35e654ab2ce2494c47d7399b8af8c5d3c03f29447fa79	20ee739a6c8f32d5022331c4c607a1b797e35c8c7c3fb5f8d6a1046facbd3dd5
results/04_cellular_localization/analysis/Result4_analysis/scripts/08_finalize_cellular_evidence.py	CRRM452 replay/Result4_analysis/scripts/08_finalize_cellular_evidence.py	10647d6040baed3f6497da98146df0642835c3ac7710970dab00d49d842c7f02	0eac12cc99c49da510e056744014141dfd4bcd950b59128c8485778f6b7d7d93
results/04_cellular_localization/analysis/Result4_descriptive_analysis/scripts/extract_profiles.py	CRRM452 replay/Result4_descriptive_analysis/scripts/extract_profiles.py	2872e3767ed01c0881ff7cca6bbc82bb37e5aeeca9402fc723cc7943f38e3b28	103b43160132d874048591ef388163bdba04657d3eb9c40472949fa32b97fd8a
results/04_cellular_localization/analysis/Result4_descriptive_analysis/scripts/score_source_profiles.py	CRRM452 replay/Result4_descriptive_analysis/scripts/score_source_profiles.py	c70a9b4d3a7b5e1796bd50b5c0fd8cc20acf5addbbc80da47799ea2a3118ca01	c70a9b4d3a7b5e1796bd50b5c0fd8cc20acf5addbbc80da47799ea2a3118ca01
results/05_cross_virus/analysis/Result5_analysis/scripts/02_score_and_compare.py	CRRM452 replay/Result5_analysis/scripts/02_score_and_compare.py	9513cae9a8c4986c111e99892f883c59d66ea2d91b1bbc09240e616b7ba7a6c4	9513cae9a8c4986c111e99892f883c59d66ea2d91b1bbc09240e616b7ba7a6c4
results/05_cross_virus/analysis/Result5_analysis/scripts/03_supplementary_checks.py	CRRM452 replay/Result5_analysis/scripts/03_supplementary_checks.py	5617f301d16e63ddff776591bcd65acc20c172f6956e265a96ccb05fdd80c102	5617f301d16e63ddff776591bcd65acc20c172f6956e265a96ccb05fdd80c102
results/05_cross_virus/analysis/Result5_analysis/scripts/06_extended_measurement_checks.py	CRRM452 replay/Result5_analysis/scripts/06_extended_measurement_checks.py	ab385fd6138d8716ff13a5b27e92e1f07e71bebf6f08b4ad6927a10d8f4f312d	ab385fd6138d8716ff13a5b27e92e1f07e71bebf6f08b4ad6927a10d8f4f312d
results/06_host_perturbations/analysis/Result6_analysis/scripts/export_host_plot_values.py	CRRM452 replay/Result6_analysis/scripts/export_host_plot_values.py	87696df44734ceafbc8e5968df8272c47204f6666c2c88a46b0e3511a71753e8	87696df44734ceafbc8e5968df8272c47204f6666c2c88a46b0e3511a71753e8
results/06_host_perturbations/analysis/Result6_analysis/scripts/host_clinical_correspondence.py	CRRM452 replay/Result6_analysis/scripts/host_clinical_correspondence.py	77defb0250b3e923d0e9b3d57f6c18c50a0881c2b4ef9b2bf8721964ed040ada	77defb0250b3e923d0e9b3d57f6c18c50a0881c2b4ef9b2bf8721964ed040ada
results/06_host_perturbations/analysis/Result6_analysis/scripts/host_composition.py	CRRM452 replay/Result6_analysis/scripts/host_composition.py	d00454a9f0a4bba1001584b5f754bcf0a488eab2ad2274a87dbe271670e702cc	ca60d20bd713f3fa5e2d8ea23807e56e077ed38b724eee8c3104498e1a5d724a
results/06_host_perturbations/analysis/Result6_analysis/scripts/host_score_models.py	CRRM452 replay/Result6_analysis/scripts/host_score_models.py	4bf1bb2ec236e2fd4117714a9e26bdd8c79c09d1a70596008cd4f4f2fec4cfb2	8bd67d3f561d4dda891958a38d74140a7ef803e67dda7bb7bf68ab00f1911fb6
results/06_host_perturbations/analysis/Result6_analysis/scripts/mouse_extract.py	CRRM452 replay/Result6_analysis/scripts/mouse_extract.py	aceb0496b4aa022f48a8a906428fbb7bf29f2683866c76d0d000679673b1722d	f2e469ee78a5a6ab66d2facd5c94a50edcd4bde36cb2a35ff30ae1bcf4b13cb8
results/03_clinical_associations/analysis/clinical/scripts/clinical_models.py	CRRM452 replay/clinical/scripts/clinical_models.py	aac34fcc50f0090d4d82b3fcfb2d7eb08f2e99ccd8e5c8578b88f49dd6aad74a	aac34fcc50f0090d4d82b3fcfb2d7eb08f2e99ccd8e5c8578b88f49dd6aad74a
results/03_clinical_associations/analysis/clinical_incremental/scripts/clinical_incremental.py	CRRM452 replay/clinical_incremental/scripts/clinical_incremental.py	5edb814cda97053a05254128f6ecd8447372bb61fa58b2e29cfe58efaeb795a5	9b8f69aa0365656820d64b095f37957e0cae2f3f507d2d1d6ec2eb14d016e242
results/02_external_evaluation/analysis/external/scripts/external_models.py	CRRM452 replay/external/scripts/external_models.py	c48dab73de41aeab91609f651231d34e6fb1b534afaa768b8dd511de9348d5ea	c48dab73de41aeab91609f651231d34e6fb1b534afaa768b8dd511de9348d5ea
results/01_discovery/discovery/scripts/audit_cotton_stat1_stat4_recount.py	Discovery recount/scripts/audit_cotton_stat1_stat4_recount.py	a3d887dd495bf597522b3a7f1f80ab26f0bf5a7e641a26b5d3770a6083331875	a3d887dd495bf597522b3a7f1f80ab26f0bf5a7e641a26b5d3770a6083331875
results/01_discovery/discovery/scripts/build_cotton_rat_ncbi_reference.py	Discovery recount/scripts/build_cotton_rat_ncbi_reference.py	f5bcc7ff2bdc417508492c10e4eeb92255be654d4cdf7f77e6d933866bbfcd20	f5bcc7ff2bdc417508492c10e4eeb92255be654d4cdf7f77e6d933866bbfcd20
results/01_discovery/discovery/scripts/build_major2_cotton_rat_gene_bridge.py	Discovery recount/scripts/build_major2_cotton_rat_gene_bridge.py	6dd522dd88122de5460240d3cc75743817cc679010508f0785abdfba47061e55	7d2cf2f90b531e9696c58f0c1f61653280e775525037c7683b2eae2a61d62002
results/01_discovery/discovery/scripts/download_reads.py	Discovery recount/scripts/download_reads.py	77b9ab32c6db93724479cc9dc4eec347a41a73e5e847e53abad465cd3d93d2ed	77b9ab32c6db93724479cc9dc4eec347a41a73e5e847e53abad465cd3d93d2ed
results/01_discovery/discovery/scripts/host_recount.py	Discovery recount/scripts/host_recount.py	7323905d677cca5e3a52f2015507064c72eaccace74a8166bb4e1fcd2974ee87	7866b53cbd29bf359023670e9a7e92c6043d115bad07945834f81a46faf1df1c
results/01_discovery/discovery/scripts/prepare_manifest.py	Discovery recount/scripts/prepare_manifest.py	a1377d5ec8f893ca7aa1ab65cf26ef0be1ef46097f2ec451d9a2bb2cf3ff19f1	a1377d5ec8f893ca7aa1ab65cf26ef0be1ef46097f2ec451d9a2bb2cf3ff19f1
results/01_discovery/discovery/scripts/rebuild_cotton_stat1_stat4_bridge.py	Discovery recount/scripts/rebuild_cotton_stat1_stat4_bridge.py	c36c256964eb1505915733582206987ca79cd1e5dd297273290405270a91ce00	180e1cb87d821945815689946327d5da85bf3d988f3daccf6bc90f54a0e129c1
results/01_discovery/discovery/scripts/recount_cotton_stat1_stat4.py	Discovery recount/scripts/recount_cotton_stat1_stat4.py	e7cdd0ab0e370d34129c0805ff3013b244988e4354a2063d1b56b8be557bfd56	e7cdd0ab0e370d34129c0805ff3013b244988e4354a2063d1b56b8be557bfd56
results/03_clinical_associations/supplements/compare_granule_leave_one_profile_out.py	CRRM452 replay/reanalysis/granule_score_prediction/compare_granule_leave_one_profile_out.py	2062c9c05bedda9cb4c50ee27548793b2a8d1ed33576b4ad3fce43fb96ed08fb	2062c9c05bedda9cb4c50ee27548793b2a8d1ed33576b4ad3fce43fb96ed08fb
results/01_discovery/supplements/compare_primary_epithelium.R	CRRM452 replay/execution/compare_primary_epithelium.R	fc82f8955d836af7a726f6af094407a51248a0d12ed4d3a5df014912f093d8ca	fc82f8955d836af7a726f6af094407a51248a0d12ed4d3a5df014912f093d8ca
workflows/editorial_checks.py	CRRM452 replay/execution/editorial_checks.py	52f75a00e1b80da7db121b22a8bf1089e7fc255e0eaf00f5c36cffed2e6df5e3	52f75a00e1b80da7db121b22a8bf1089e7fc255e0eaf00f5c36cffed2e6df5e3
workflows/export_crrm452_review.R	CRRM452 replay/execution/export_crrm452_review.R	2fb418cd0118da970375ba2c2f51c5e864992a4621f183cf2b68a62f3575d547	2fb418cd0118da970375ba2c2f51c5e864992a4621f183cf2b68a62f3575d547
results/01_discovery/supplements/fit_timepoint_sensitivity.R	CRRM452 replay/reanalysis/discovery_timepoint_sensitivity/fit_timepoint_sensitivity.R	bb396938c084b68ad8cddd26c45fea692a360d9adce48efaa685c17867408c24	bb396938c084b68ad8cddd26c45fea692a360d9adce48efaa685c17867408c24
results/01_discovery/supplements/ifn_union_enrichment.R	CRRM452 replay/execution/ifn_union_enrichment.R	3b8527bbbb5346816ba81329e8622958b7537ef81f714c6ce7fb7afcccc67738	3b8527bbbb5346816ba81329e8622958b7537ef81f714c6ce7fb7afcccc67738
results/01_discovery/supplements/rebuild_two_model_sensitivity.py	CRRM452 replay/execution/rebuild_two_model_sensitivity.py	2206fe0157228eb336f2da70f0e77be37ef236252e68dd7c3183c6709ca077ab	5265f55f6bc97f78a8a4fa3396930f1ac2717c4cdb670c4a95abaffe8b1fb630
results/01_discovery/supplements/replay_functional_atlas.R	CRRM452 replay/reanalysis/panel_impact/discovery/scripts/replay_functional_atlas.R	cb708b20046e2ad0c05cfd7020607affe37904deb4e573b85087086a7d86c76d	cb708b20046e2ad0c05cfd7020607affe37904deb4e573b85087086a7d86c76d
results/01_discovery/supplements/score_airway_interferon.py	CRRM452 replay/reanalysis/airway_interferon_response/score_airway_interferon.py	a72761347b07def68d0c1bde5b8c7e70e6fff6b7f0efcd50165c2d53410bc18c	a72761347b07def68d0c1bde5b8c7e70e6fff6b7f0efcd50165c2d53410bc18c
results/01_discovery/supplements/score_two_model_sensitivity.R	CRRM452 replay/execution/score_two_model_sensitivity.R	617b6894e8ea6065a773f02e551176ea22abd67158d26c5e70bcee39252ed3bc	617b6894e8ea6065a773f02e551176ea22abd67158d26c5e70bcee39252ed3bc
results/01_discovery/supplements/write_table_s10.R	CRRM452 replay/reanalysis/discovery_timepoint_sensitivity/write_table_s10.R	43623e023ffbbf6ef83f0d7701a15852606f31ec966ecfd6dc6065f03f5b24e4	43623e023ffbbf6ef83f0d7701a15852606f31ec966ecfd6dc6065f03f5b24e4
results/01_discovery/supplements/write_table_s11.R	CRRM452 replay/reanalysis/airway_interferon_response/write_table_s11.R	a98ad090946716c0cfcd5656ade93a3a582f945126c0037de00a2592e9c20841	a98ad090946716c0cfcd5656ade93a3a582f945126c0037de00a2592e9c20841
~~~~~~~~

## docs/provenance/figure_source_manifest.tsv

<!-- source-file {"path":"docs/provenance/figure_source_manifest.tsv","bytes":3845,"sha256":"8c94cff0cbee746c5b0f9a722eeabeb3db93be1c01746ed91ec8ac2ed3d5393f"} -->
~~~~~~~~tsv
archive_path	source_stage	source_sha256	archive_sha256	adaptation
results/01_discovery/figures/figure_01_and_s01.py	Manuscript figure assembly / discovery / plot.py	104a491097ff7df65bb7fb07c1b47690043a85fc7899ec22209a68662dac4105	b72b9c4cee7d3869b466da24f7cc0c53946214cc7a39e70bc69ab412d7f2af54	Portable cache, script paths, and plot helper imports
results/02_external_evaluation/figures/figure_02_and_s02.py	Manuscript figure assembly / external / plot.py	a193c807715d4b1b3718e42441123537d51f3996b0f0c17771b9f6b764b62d41	a193c807715d4b1b3718e42441123537d51f3996b0f0c17771b9f6b764b62d41	Portable cache, script paths, and plot helper imports
results/03_clinical_associations/figures/figure_03_and_s03.py	Manuscript figure assembly / clinical / plot.py	31fc6d5dc60003ebbac12ce8667fc758e78c2b80c996bb7cc5787c2262ac2c38	31fc6d5dc60003ebbac12ce8667fc758e78c2b80c996bb7cc5787c2262ac2c38	Portable cache, script paths, and plot helper imports
results/03_clinical_associations/figures/figure_s04.py	Manuscript figure assembly / clinical_incremental / plot.py	252f365eb4d97d792ebf67db2f1bcd7d00467ede5e833c98cc966903b839e850	252f365eb4d97d792ebf67db2f1bcd7d00467ede5e833c98cc966903b839e850	Portable cache, script paths, and plot helper imports
results/04_cellular_localization/figures/figure_04_and_s05.py	Manuscript figure assembly / Result4_analysis / 20_plot_cellular_focus_r1.py	2c8f711f426c47a63ce258395068a64310abc96118f7aec0202a446474f93488	63a7c56b3f2cea6ce30c2e182593c8d8cc0c1c1fce3cd4c49b1e2599244366e5	Portable cache, script paths, and plot helper imports
results/05_cross_virus/figures/figure_05_and_s06.py	Manuscript figure assembly / Result5_analysis / plot.py	cfcd97083838cdd99693f3ad71ac98c695fb5d34482e03fcbda03b51a63541ae	37a493fa57ea7e09e077544a1da2aabdd87418e3504361f57d532af6a7cbdc50	Portable cache, script paths, and plot helper imports
results/06_host_perturbations/figures/figure_06_and_s07.py	Manuscript figure assembly / Result6_analysis / plot.py	db2672b727112cbbaf961036f0c3ddc79a90fb6f643bde76c373809fc6ff3990	db2672b727112cbbaf961036f0c3ddc79a90fb6f643bde76c373809fc6ff3990	Portable cache, script paths, and plot helper imports
results/04_cellular_localization/figures/author_scope.py	Manuscript figure assembly / source-subset PBMC fit	a0b9fb02e8ac4d6f439e0c2724304ccb57b7ab1fb8163dd82e48ffeb6ceeab7e	3e1b87003ac13b0e1e19ee483afc14614feedd945acb9bd23472b62d0ac921e3	Curated resource root supplied through CRRM_RESOURCE_ROOT
results/01_discovery/figures/figure_s08.py	Manuscript Figure S8 intersection plotting	23d2ec0e92394b41b1ebd0da48443ff28c32620e90fbcad995a8133e79a1d533	974decd8468fbe74c1c37d59c63602f4bc5642df136c903242b99c09aadf3e06	Explicit frozen-input and output paths
workflows/setup_plots.py	Manuscript figure assembly / setup_plots.py	f5ab37d1dbbaf70f0442a43fdc4c0ccbda7fa447208944449d719055ff63595b	f5ab37d1dbbaf70f0442a43fdc4c0ccbda7fa447208944449d719055ff63595b	Recorded source preparation, takes explicit stage roots
results/01_discovery/figures/preparation/stage_discovery_figures.py	Manuscript figure assembly / stage_discovery_figures.py	93648de0421e7d1d0f5c91356429cf4e7580ef6564135d60d8540590b563ccff	93648de0421e7d1d0f5c91356429cf4e7580ef6564135d60d8540590b563ccff	Recorded source preparation, takes explicit stage roots
results/01_discovery/figures/preparation/export_epithelial_pairs.R	Manuscript figure assembly / export_epithelial_pairs.R	a8f6ee6edeffc60f52667947ca389fe0d34cb9322ab5c93c90e5ae8706370406	a8f6ee6edeffc60f52667947ca389fe0d34cb9322ab5c93c90e5ae8706370406	Recorded source preparation, takes explicit stage roots
workflows/build_manuscript_tables.py	Manuscript assembly / supplementary table preparation	166c440ad1ce83ed9e429bde1e9a9cafff213dc1b85c4c6f3be52af9036dee87	166c440ad1ce83ed9e429bde1e9a9cafff213dc1b85c4c6f3be52af9036dee87	Recorded table builder, takes explicit stage roots
~~~~~~~~

## docs/verification/compact_replay.json

<!-- source-file {"path":"docs/verification/compact_replay.json","bytes":6801,"sha256":"a3a8667085ae87a60c66960d6b713db9c4223ce7b631dbd2a52f7e1e2104d11f"} -->
~~~~~~~~json
{
  "source_release": "v0.3.0",
  "source_git_commit": "bcb2067cb623f08df47a705c018100314bacdba3",
  "layout": "Results 01–06",
  "frozen_gene_level_evidence": {
    "tested_background": 9394,
    "members": 452,
    "directions": {
      "down": 124,
      "up": 328
    },
    "identities_and_directions_match": true
  },
  "integer_count_discovery_refit": {
    "tested_background": 9394,
    "members": 452,
    "directions": {
      "down": 124,
      "up": 328
    },
    "identities_and_directions_match": true
  },
  "downstream_prepared_inputs_verified": 120,
  "downstream_table_comparison": {
    "tables_matched": 21,
    "tolerance": {
      "rtol": 1e-08,
      "atol": 1e-10
    },
    "results": [
      {
        "table": "external/tables/07_primary_response_effects.csv",
        "rows": 7,
        "columns": 21
      },
      {
        "table": "external/tables/08_primary_functional_effects.csv",
        "rows": 49,
        "columns": 17
      },
      {
        "table": "external/tables/12_direction_concordance_summary.csv",
        "rows": 14,
        "columns": 5
      },
      {
        "table": "clinical/tables/09_total_clinical_effects.csv",
        "rows": 3,
        "columns": 19
      },
      {
        "table": "clinical/tables/17_covariate_adjusted_effects.csv",
        "rows": 4,
        "columns": 12
      },
      {
        "table": "clinical/tables/19_paired_recovery_effects.csv",
        "rows": 8,
        "columns": 12
      },
      {
        "table": "clinical/tables/30_covariate_adjusted_branch_sensitivity.csv",
        "rows": 14,
        "columns": 10
      },
      {
        "table": "clinical_incremental/tables/08_conditional_clinical_models.csv",
        "rows": 28,
        "columns": 21
      },
      {
        "table": "clinical_incremental/tables/17_measured_composition_models.csv",
        "rows": 4,
        "columns": 21
      },
      {
        "table": "clinical_incremental/tables/20_descriptive_out_of_fold_comparison.csv",
        "rows": 4,
        "columns": 13
      },
      {
        "table": "Result4_analysis/results/primary_cellular_effects.csv",
        "rows": 120,
        "columns": 20
      },
      {
        "table": "Result4_descriptive_analysis/results/atlas_source_relative_localization.csv",
        "rows": 32,
        "columns": 3
      },
      {
        "table": "Result5_analysis/results/virus_comparison_effects.csv",
        "rows": 288,
        "columns": 19
      },
      {
        "table": "Result5_analysis/results/locked_gene_replication.csv",
        "rows": 124,
        "columns": 18
      },
      {
        "table": "Result6_analysis/results/score_effects.csv",
        "rows": 1632,
        "columns": 23
      },
      {
        "table": "Result6_analysis/results/mouse_identity_composition_effects.csv",
        "rows": 9,
        "columns": 9
      },
      {
        "table": "Result6_analysis/results/clinical_gene_alignment.csv",
        "rows": 3,
        "columns": 9
      },
      {
        "table": "airway_interferon_response/airway_IFN_only_effects.tsv",
        "rows": 40,
        "columns": 16
      },
      {
        "table": "discovery_timepoint_sensitivity/membership_census.tsv",
        "rows": 5,
        "columns": 4
      },
      {
        "table": "granule_score_prediction/granule_leave_one_profile_out.csv",
        "rows": 8,
        "columns": 15
      },
      {
        "table": "primary_epithelium.csv",
        "rows": 12,
        "columns": 13
      }
    ]
  },
  "manuscript_figure_comparison": {
    "figure_pngs_matched": 14,
    "results": [
      {
        "figure": "Fig4.png",
        "png_sha256": "061cf28ea0d771e66b9f9368f763adb756b97fd40b4b09cef621255cff003bef"
      },
      {
        "figure": "FigS5.png",
        "png_sha256": "8323103692c4b01a2eb709c50f2181ea270ee16e480814a8d853712d4688cfb6"
      },
      {
        "figure": "Fig5.png",
        "png_sha256": "22a26da9ad0dd501d48848b2e592216c3f0a566e767f90d94bfe24cd3313d117"
      },
      {
        "figure": "FigS6.png",
        "png_sha256": "4bae253a8cf26a03949abab714feb9a67e8f405a8212e85f711420fb1da05636"
      },
      {
        "figure": "Fig6.png",
        "png_sha256": "9a9695c0e340dd3de7c51322a26bb40a5adf3b9af19a549eb79273935347d3d4"
      },
      {
        "figure": "FigS7.png",
        "png_sha256": "9ce6956ceb2a1b2dae1f4b46112419c5924e18168ecbe1d30c5a76027f818071"
      },
      {
        "figure": "FigS8.png",
        "png_sha256": "b1e10cadf05214125b2834ad0907ce3f72d4e164d4a712d511f197972e4fa5a1"
      },
      {
        "figure": "Fig3.png",
        "png_sha256": "57216c0edadc468d0adb58e59f5bea2562635014e2ceca7d6971a6c6f91dc29a"
      },
      {
        "figure": "FigS3.png",
        "png_sha256": "e48726213e05c2f6a7b2394e5604277451b240243b35c4472122d8183e3a376d"
      },
      {
        "figure": "FigS4.png",
        "png_sha256": "4bd9eaab0434fa72929ee444645d644839976ac5c7e989058ba570cc329eadf8"
      },
      {
        "figure": "Fig1.png",
        "png_sha256": "500d5b62e2764a15d79cd6af0e5528630ff30246a8f2b56bfc7457d22514aed4"
      },
      {
        "figure": "FigS1.png",
        "png_sha256": "43e3cc5166d08a0b07dcbf061823be2eed341b8ac4528b8a306f6071847c7066"
      },
      {
        "figure": "Fig2.png",
        "png_sha256": "13de8f9dd10e124cfdf524aefa0d06b995ea56c32dac909b13940a82c6ab04a1"
      },
      {
        "figure": "FigS2.png",
        "png_sha256": "62c6460a78db2889bcbf968637b1e9073c95a79193d0a734699fa187d4715c60"
      }
    ]
  },
  "functional_enrichment_table_sha256": "ec50c9c2efc59f12f7055fe2c679365bfadb8080d6a307a94713878cf4d9a299",
  "supplemental_workbook_values_match": [
    {
      "table": "Table S1",
      "values_match": true,
      "issues": []
    },
    {
      "table": "Table S2",
      "values_match": true,
      "issues": []
    },
    {
      "table": "Table S3",
      "values_match": true,
      "issues": []
    },
    {
      "table": "Table S4",
      "values_match": true,
      "issues": []
    },
    {
      "table": "Table S5",
      "values_match": true,
      "issues": []
    },
    {
      "table": "Table S6",
      "values_match": true,
      "issues": []
    },
    {
      "table": "Table S7",
      "values_match": true,
      "issues": []
    },
    {
      "table": "Table S8",
      "values_match": true,
      "issues": []
    },
    {
      "table": "Table S10",
      "values_match": true,
      "issues": []
    },
    {
      "table": "Table S11",
      "values_match": true,
      "issues": []
    }
  ],
  "table_source_workbook": "data/manuscript_table_sources.xlsx",
  "replay_input_scope": "Bundled gene-level summaries for definition and Figure S8. Refit and additional replays used the separately held, checksummed inputs described in docs/INPUTS.md."
}
~~~~~~~~

## docs/verification/replay_checks.json

<!-- source-file {"path":"docs/verification/replay_checks.json","bytes":3046,"sha256":"82c4a21c4aee0b290c61b4b733617b1bc051c9bab6f8a5344e6fa2ba76fd24bf"} -->
~~~~~~~~json
{
  "snapshot": "crrm452-revision-r1",
  "execution_date": "2026-12-08",
  "definition_from_archived_integer_counts": {
    "tested_background": 9394,
    "members": 452,
    "directions": {
      "down": 124,
      "up": 328
    },
    "identities_and_directions_match": true
  },
  "scoring_sections_completed": [
    "external",
    "clinical",
    "clinical_incremental",
    "Result4_analysis",
    "Result4_descriptive_analysis",
    "Result5_analysis",
    "Result6_analysis"
  ],
  "outputs_in_agreement": [
    {
      "result": "external/tables/07_primary_response_effects.csv",
      "rows": 7
    },
    {
      "result": "external/tables/08_primary_functional_effects.csv",
      "rows": 49
    },
    {
      "result": "external/tables/12_direction_concordance_summary.csv",
      "rows": 14
    },
    {
      "result": "clinical/tables/09_total_clinical_effects.csv",
      "rows": 3
    },
    {
      "result": "clinical/tables/17_covariate_adjusted_effects.csv",
      "rows": 4
    },
    {
      "result": "clinical/tables/19_paired_recovery_effects.csv",
      "rows": 8
    },
    {
      "result": "clinical/tables/30_covariate_adjusted_branch_sensitivity.csv",
      "rows": 14
    },
    {
      "result": "clinical_incremental/tables/08_conditional_clinical_models.csv",
      "rows": 28
    },
    {
      "result": "clinical_incremental/tables/17_measured_composition_models.csv",
      "rows": 4
    },
    {
      "result": "clinical_incremental/tables/20_descriptive_out_of_fold_comparison.csv",
      "rows": 4
    },
    {
      "result": "Result4_analysis/results/primary_cellular_effects.csv",
      "rows": 120
    },
    {
      "result": "Result4_descriptive_analysis/results/atlas_source_relative_localization.csv",
      "rows": 32
    },
    {
      "result": "Result5_analysis/results/virus_comparison_effects.csv",
      "rows": 288
    },
    {
      "result": "Result5_analysis/results/locked_gene_replication.csv",
      "rows": 124
    },
    {
      "result": "Result6_analysis/results/score_effects.csv",
      "rows": 1632
    },
    {
      "result": "Result6_analysis/results/mouse_identity_composition_effects.csv",
      "rows": 9
    },
    {
      "result": "Result6_analysis/results/clinical_gene_alignment.csv",
      "rows": 3
    },
    {
      "result": "airway_interferon_response/airway_IFN_only_effects.tsv",
      "rows": 40
    },
    {
      "result": "discovery_timepoint_sensitivity/membership_census.tsv",
      "rows": 5
    },
    {
      "result": "granule_score_prediction/granule_leave_one_profile_out.csv",
      "rows": 8
    },
    {
      "result": "primary_epithelium",
      "rows": 12
    }
  ],
  "comparison_tolerances": {
    "rtol": 1e-08,
    "atol": 1e-10
  },
  "functional_overlap_statistical_check": {
    "tested_terms": 15828,
    "recomputed_from_recorded_overlap_counts": [
      "hypergeometric_p",
      "global_BH_q"
    ]
  },
  "validation_inputs": "Recorded integer host counts, prepared host expression inputs and the curated cell resource"
}
~~~~~~~~

## SHA256SUMS

<!-- source-file {"path":"SHA256SUMS","bytes":16348,"sha256":"13f13cd03864a9f41683cbbfbe155add00865988aeb66f0dc2c8f41cf7b18f57"} -->
~~~~~~~~text
379c40f7c0f306315f87b23d9e9ddf07e66b9a488c60047fd14140a7d6c0a89d  CITATION.cff
ca0d15d4b8dc218f9e961602b9d78d84022a1cbee964d6d8722f54a160ecc96d  LICENSE
70ae993687d01d294588c12b424c30797042662ef7259df0040efd1564ac8ed5  README.md
bc87e7f3aea88a325e7d89bfbaa74f7242d5d37503b50f493cb669e6c14d3810  data/CRRM452_directional_members.csv
3f9f43382bf321a83fdc6ab5576f76fc6fee226625fc5d0c056464d8776b3710  data/CRRM452_expanded_pool.csv
a946a1fc7496ac6c01041c8b639ce6e1c24339492c2cde4d7c6a1e1eda22d90f  data/CRRM452_functional_branches.csv
682ba79656d03dde69c6fc15d2ccd54339018b3569c3764cc912720eb54952ed  data/CRRM452_members_and_evidence.tsv
b83647422327e5e920fc767839f131813f7cd34681ab8ec42800a8a94e5c8e4e  data/CRRM452_score_sets.json
c9eb7ef62357d94144d1619dcc5650c7bc8c68a2cc2f45f6f4be99f055fdbe46  data/TableS11_Hallmark_comparison.tsv
fe6399ac7abc9198e6481925882d2aca49eb112c36bef449e5f57106a6567448  data/cellular_parameters/analysis_plan_v1.json
d6feec220da77611760848f826a01a0cf43f104f780387d81514802afb8679ec  data/cellular_parameters/declaration_receipt.json
fb395c6492ec1780bf105a9d0220395b1170693deadb6e375ad7484f97eac73e  data/cotton_rat_mouse_gene_bridge.tsv
490418957c0959be84f061b9aafaa05d31dcbae37d54782e1848a4d55da59be8  data/discovery_evidence/A549_edgeR_QLF.tsv.gz
e7c1bf51ecbc512103b651203e06d91c5cd238bd912d9b27a9fd07c4607a6edc  data/discovery_evidence/A549_sample_qc.tsv
3f5fcc29f73099c613be0a71be5400bfe1a2bb0e501c721f362ddb051448c6b2  data/discovery_evidence/A549_testing_universe.tsv.gz
3cbf8d96a2e3ab11d349303b6db2d1e3091140e1b39ac9cf2cec1c2e2cc772d0  data/discovery_evidence/cotton_rat_edgeR_QLF.tsv.gz
2e02e9e75ac3774366d395c47ab11bf5d0caf2f6649e5b38ffd964b71666ff18  data/discovery_evidence/cotton_rat_sample_qc.tsv
b3e6fea147f58285356f09caa4f408a45e8b6d94f97c6b622e16e2a0307ce646  data/discovery_evidence/cotton_rat_testing_universe.tsv.gz
7832e7bb61315aee482dc17ed6c3dce26a7d9a958bfaddd1cebfb7869e306972  data/discovery_evidence/mouse_edgeR_QLF.tsv.gz
fe4b2907a3feaf99ed93845f087dfeb41cbf40f145a2bd6b2da72a5edad3cb50  data/discovery_evidence/mouse_sample_qc.tsv
94cb534117aa039f2c0a8b058c514958e08ac9d9225a48f960d3f5ca3e47fa11  data/discovery_evidence/mouse_testing_universe.tsv.gz
bfa0df5c51a215c4e45766b2c0331d1a52e4aa2a69a8c0d5f3308fbe0457213f  data/discovery_libraries.tsv
f917e7a05d192fbbba9ed91f13101fa2a97eea3222b34840229db20a40083d8c  data/discovery_thresholds.json
e965694e908b451e50c0620d32a6ffff9d08f9561f276f6fcdc68d001d66298a  data/joint_tested_background.csv
9376655035519061c99d223117d260bb2fbe3e433c6863ea12fef819db711fa1  data/manuscript_table_sources.xlsx
a8c425081201941f65a97667a95bbf0abb6df0744439b5db1afee6c7d28658e7  data/mouse_human_babelgene22.9_one_to_one.csv
66d1883f6e0892f29f1ee3c8dc74fd93244a2df633fc58497810bac2cd59666f  docs/INPUTS.md
83aa54c646148bba1863f262feeb5d5b446dd6f5f04126aa2454e2b7837e5d6b  docs/SUPPLEMENTARY_WORKFLOWS.md
1ead97e7ddba59a4c821999a829b9ee9197b5c47b783e8d638f8db6dc7fae5ce  docs/THIRD_PARTY_NOTICES.md
7d1672b859db9ad8d375b656d833666cb02389e47366adf84c3df6421bcda2fd  docs/environment/ENVIRONMENT.md
cad658a970f836efd24489810c1e57da9792b06988fc39ab71409cd46b789d50  docs/environment/discovery-R-sessionInfo.txt
5569feaf5053d3c50d11b4f1df073c0ecb5df3715c4015dbe4f25237e6b63a27  docs/environment/requirements-figures.txt
2e2609b6bd684d77792278c2a44c05714405ac0bdc178f6795ccf4b212bb20c6  docs/environment/requirements-replay.txt
57440b89fc1da80b40ee92f7d29989888760b2241ea9dc8f77bef2f91fff0bc5  docs/inputs/curated_resources.tsv
57b14b0d1f1189b15a2de4e3e0aa554ff3be4b3dd6e5d84854e22e86a620b02e  docs/inputs/discovery_count_matrices.tsv
4881d9281e9ae230ff19030e1c4bb36b27b2e236053577798f1003ecca001de5  docs/inputs/figure_inputs.tsv
a235137ebbc134974a8ea46d0ab204782257aa0575d80123d1f246c47307fe11  docs/inputs/prepared_inputs.tsv
b05c7e70d39f019cc8620987627ff35cd50b3744fe402c239865f01fb65da93b  docs/inputs/study_sources.tsv
b9e06341788da0a87a44c03bb2e33bf33ba7b078568ae913dbb2596018236fb3  docs/inputs/supplementary_inputs.tsv
daf0a9510d27c1d9e19ab22e2d23e6cab5448ced6a0456cb8a26d5fb99fdc20d  docs/provenance/configuration_provenance.json
5dda28e9cd093d7fd85522a470e466e46e18b26f31e41ca2b212bf320958c01d  docs/provenance/executed_source_manifest.tsv
8c94cff0cbee746c5b0f9a722eeabeb3db93be1c01746ed91ec8ac2ed3d5393f  docs/provenance/figure_source_manifest.tsv
a3a8667085ae87a60c66960d6b713db9c4223ce7b631dbd2a52f7e1e2104d11f  docs/verification/compact_replay.json
82c4a21c4aee0b290c61b4b733617b1bc051c9bab6f8a5344e6fa2ba76fd24bf  docs/verification/replay_checks.json
a3d887dd495bf597522b3a7f1f80ab26f0bf5a7e641a26b5d3770a6083331875  results/01_discovery/discovery/scripts/audit_cotton_stat1_stat4_recount.py
f5bcc7ff2bdc417508492c10e4eeb92255be654d4cdf7f77e6d933866bbfcd20  results/01_discovery/discovery/scripts/build_cotton_rat_ncbi_reference.py
7d2cf2f90b531e9696c58f0c1f61653280e775525037c7683b2eae2a61d62002  results/01_discovery/discovery/scripts/build_major2_cotton_rat_gene_bridge.py
8942f772dd3bd02231e8a28d3c4d4a09d39ba926c3e6f4d237c27482e2b1f201  results/01_discovery/discovery/scripts/compare_major2_crrm_membership.py
77b9ab32c6db93724479cc9dc4eec347a41a73e5e847e53abad465cd3d93d2ed  results/01_discovery/discovery/scripts/download_reads.py
7866b53cbd29bf359023670e9a7e92c6043d115bad07945834f81a46faf1df1c  results/01_discovery/discovery/scripts/host_recount.py
0bc18d116899f0f6715b99652035f32bae86249ad824104fda65742b240d8310  results/01_discovery/discovery/scripts/prepare_major2_downstream_check.py
a1377d5ec8f893ca7aa1ab65cf26ef0be1ef46097f2ec451d9a2bb2cf3ff19f1  results/01_discovery/discovery/scripts/prepare_manifest.py
180e1cb87d821945815689946327d5da85bf3d988f3daccf6bc90f54a0e129c1  results/01_discovery/discovery/scripts/rebuild_cotton_stat1_stat4_bridge.py
e7cdd0ab0e370d34129c0805ff3013b244988e4354a2063d1b56b8be557bfd56  results/01_discovery/discovery/scripts/recount_cotton_stat1_stat4.py
456d61c1b963773b4788f054fb47d5c1623b6e9ff435fd9ee7c01f3774f79e0a  results/01_discovery/discovery/scripts/refit_major2_integer_counts.R
b72b9c4cee7d3869b466da24f7cc0c53946214cc7a39e70bc69ab412d7f2af54  results/01_discovery/figures/figure_01_and_s01.py
974decd8468fbe74c1c37d59c63602f4bc5642df136c903242b99c09aadf3e06  results/01_discovery/figures/figure_s08.py
f8bfaa45aa38b1ebe4c12a898843aa4c6916e4bb28df151b67ec2a200908bbdd  results/01_discovery/figures/parameters/figure_identifier.json
a8f6ee6edeffc60f52667947ca389fe0d34cb9322ab5c93c90e5ae8706370406  results/01_discovery/figures/preparation/export_epithelial_pairs.R
93648de0421e7d1d0f5c91356429cf4e7580ef6564135d60d8540590b563ccff  results/01_discovery/figures/preparation/stage_discovery_figures.py
db8a7c4fd87938f46cecf42b5a6ab1683c1d0e73d2dfbf81cf43ea34385cda45  results/01_discovery/supplements/annotation_source_files.json
fc82f8955d836af7a726f6af094407a51248a0d12ed4d3a5df014912f093d8ca  results/01_discovery/supplements/compare_primary_epithelium.R
bb396938c084b68ad8cddd26c45fea692a360d9adce48efaa685c17867408c24  results/01_discovery/supplements/fit_timepoint_sensitivity.R
3b8527bbbb5346816ba81329e8622958b7537ef81f714c6ce7fb7afcccc67738  results/01_discovery/supplements/ifn_union_enrichment.R
f953b1b5d540855650f72e74e579dc90e0c7a9757266bab0f129d17258dcb9c8  results/01_discovery/supplements/prepare_ifn_catalog.py
5265f55f6bc97f78a8a4fa3396930f1ac2717c4cdb670c4a95abaffe8b1fb630  results/01_discovery/supplements/rebuild_two_model_sensitivity.py
cb708b20046e2ad0c05cfd7020607affe37904deb4e573b85087086a7d86c76d  results/01_discovery/supplements/replay_functional_atlas.R
ee107ca710d8aef9b5e98a77643f458f73122468a928493c6d694d7bb49533a3  results/01_discovery/supplements/run_functional_atlas.py
a72761347b07def68d0c1bde5b8c7e70e6fff6b7f0efcd50165c2d53410bc18c  results/01_discovery/supplements/score_airway_interferon.py
617b6894e8ea6065a773f02e551176ea22abd67158d26c5e70bcee39252ed3bc  results/01_discovery/supplements/score_two_model_sensitivity.R
43623e023ffbbf6ef83f0d7701a15852606f31ec966ecfd6dc6065f03f5b24e4  results/01_discovery/supplements/write_table_s10.R
a98ad090946716c0cfcd5656ade93a3a582f945126c0037de00a2592e9c20841  results/01_discovery/supplements/write_table_s11.R
841d853755868750b443467c859366d24ee9d7f75ef90ca7325ccfe995952a2c  results/02_external_evaluation/analysis/external/parameters/analysis_plan_v1.json
d09e70e599705578991dec3751c4e36209fcbb5db3aa58146508fd17849a00fe  results/02_external_evaluation/analysis/external/parameters/declaration_receipt.json
c48dab73de41aeab91609f651231d34e6fb1b534afaa768b8dd511de9348d5ea  results/02_external_evaluation/analysis/external/scripts/external_models.py
a193c807715d4b1b3718e42441123537d51f3996b0f0c17771b9f6b764b62d41  results/02_external_evaluation/figures/figure_02_and_s02.py
fa705f9df1f1510bdcd5ce99233bbc7021be51359a5ec325c0dc0fbeba5a88cf  results/03_clinical_associations/analysis/clinical/parameters/clinical_analysis_plan_v1.json
3cdce9370d44c8cc9d49b4c267354b1778e704ae1a864dd10fb6febed7e3537a  results/03_clinical_associations/analysis/clinical/parameters/declaration_receipt.json
aac34fcc50f0090d4d82b3fcfb2d7eb08f2e99ccd8e5c8578b88f49dd6aad74a  results/03_clinical_associations/analysis/clinical/scripts/clinical_models.py
8ece4f03b18b507cc080e8c34bbcb33606de1927e76539f004a6d822b63d2a0d  results/03_clinical_associations/analysis/clinical_incremental/parameters/declaration_receipt.json
5ae7e2538fe738517dad9c884eec6fc6890d000096716d2d3e18a702ef971c03  results/03_clinical_associations/analysis/clinical_incremental/parameters/execution_receipt.json
7c440af9646fd209f72d4a1d48a327f76cab7314d46914e062168541036e30e8  results/03_clinical_associations/analysis/clinical_incremental/parameters/exploration_plan_v1.json
55a4d31e088911ab3d044ed4244e68cd5004b43a29a3e58bfc0d05b9851727b2  results/03_clinical_associations/analysis/clinical_incremental/parameters/nominal_set_sizes.json
f28e82226be8c4fcca488bfda4ec11a1a0a42d2ffdd66011a23f2598eb478a35  results/03_clinical_associations/analysis/clinical_incremental/parameters/primary_assembly_panel_annotation_amendment.json
129a7c7fc4de44590aa14904d42df58ef3f0910a260a709928a9ff95c6a0512e  results/03_clinical_associations/analysis/clinical_incremental/parameters/resolved_score_members.csv
9b8f69aa0365656820d64b095f37957e0cae2f3f507d2d1d6ec2eb14d016e242  results/03_clinical_associations/analysis/clinical_incremental/scripts/clinical_incremental.py
31fc6d5dc60003ebbac12ce8667fc758e78c2b80c996bb7cc5787c2262ac2c38  results/03_clinical_associations/figures/figure_03_and_s03.py
252f365eb4d97d792ebf67db2f1bcd7d00467ede5e833c98cc966903b839e850  results/03_clinical_associations/figures/figure_s04.py
2062c9c05bedda9cb4c50ee27548793b2a8d1ed33576b4ad3fce43fb96ed08fb  results/03_clinical_associations/supplements/compare_granule_leave_one_profile_out.py
b1228ad77e3f33e9768106810d8a84f556540a569150116e26ee3a71f7b3782c  results/04_cellular_localization/analysis/Result4_analysis/parameters/measurement_robustness_amendment.json
47d940b3302b7fa494a830c4be6419ae3d5ec572be6d8451fed1c2d29824d4a4  results/04_cellular_localization/analysis/Result4_analysis/parameters/measurement_robustness_clarification.json
3644c11db1815b975531661bea99f717172f9b6eed8d5c08caa4db7ffab616eb  results/04_cellular_localization/analysis/Result4_analysis/scripts/04_score_and_test_profiles.py
c13d70464cc56fa09e4bdc17c5195e96036262a3a177a18ecb4564e8c22502a6  results/04_cellular_localization/analysis/Result4_analysis/scripts/05_cellular_interpretation.py
20ee739a6c8f32d5022331c4c607a1b797e35c8c7c3fb5f8d6a1046facbd3dd5  results/04_cellular_localization/analysis/Result4_analysis/scripts/07_measurement_robustness.py
0eac12cc99c49da510e056744014141dfd4bcd950b59128c8485778f6b7d7d93  results/04_cellular_localization/analysis/Result4_analysis/scripts/08_finalize_cellular_evidence.py
103b43160132d874048591ef388163bdba04657d3eb9c40472949fa32b97fd8a  results/04_cellular_localization/analysis/Result4_descriptive_analysis/scripts/extract_profiles.py
c70a9b4d3a7b5e1796bd50b5c0fd8cc20acf5addbbc80da47799ea2a3118ca01  results/04_cellular_localization/analysis/Result4_descriptive_analysis/scripts/score_source_profiles.py
f6368302f8bcf527180836c19c68c797ccb6a6f479846cdeecf732fe997653e0  results/04_cellular_localization/analysis/Result4_descriptive_analysis/scripts/summarize_atlas.py
3e1b87003ac13b0e1e19ee483afc14614feedd945acb9bd23472b62d0ac921e3  results/04_cellular_localization/figures/author_scope.py
63a7c56b3f2cea6ce30c2e182593c8d8cc0c1c1fce3cd4c49b1e2599244366e5  results/04_cellular_localization/figures/figure_04_and_s05.py
e6f33b76797e074b53c625398a760183c3e129a39cf2a3d479bc84821eb0f678  results/05_cross_virus/analysis/Result5_analysis/parameters/analysis_plan_v1.json
753d9b1179cdb84a43347f2ae5269b1619fe014e9d977decfee3dd0dd362fa6c  results/05_cross_virus/analysis/Result5_analysis/parameters/common_measured_ensembl.txt
9341d5cb67841e2869301e1877db3e6c50d4bf8c7e4659a218d928b488b44572  results/05_cross_virus/analysis/Result5_analysis/parameters/declaration_receipt.json
be2ff168830d9b6c7d35fbd487d892382f80f0a0f71b186b77203c1a1882ab73  results/05_cross_virus/analysis/Result5_analysis/parameters/gene_replication_lock.json
a22aff84e96067f87befe8a2a4d30c5d10c271c262ab49064b90323bacf110ff  results/05_cross_virus/analysis/Result5_analysis/parameters/locked_RSV_influenza_gene_findings.csv
9513cae9a8c4986c111e99892f883c59d66ea2d91b1bbc09240e616b7ba7a6c4  results/05_cross_virus/analysis/Result5_analysis/scripts/02_score_and_compare.py
5617f301d16e63ddff776591bcd65acc20c172f6956e265a96ccb05fdd80c102  results/05_cross_virus/analysis/Result5_analysis/scripts/03_supplementary_checks.py
ab385fd6138d8716ff13a5b27e92e1f07e71bebf6f08b4ad6927a10d8f4f312d  results/05_cross_virus/analysis/Result5_analysis/scripts/06_extended_measurement_checks.py
37a493fa57ea7e09e077544a1da2aabdd87418e3504361f57d532af6a7cbdc50  results/05_cross_virus/figures/figure_05_and_s06.py
89e02ce2cf6b497cbb1ba1363ec78f3830f884014a8c56bbdc29f3fbbe9d0bfc  results/06_host_perturbations/analysis/Result6_analysis/parameters/analysis_plan_v1.json
7e355504c6a0bda426be15fee412a9698adbc9f13453a25710d0374bf738fcdd  results/06_host_perturbations/analysis/Result6_analysis/parameters/declaration_receipt.json
fd74649a9e6ccebf36b6f4913614fb7ed8d251e952697bd04fa46a9a3e87c23b  results/06_host_perturbations/analysis/Result6_analysis/parameters/frozen_mouse_member_projection.csv
e95637a7c8f6d9437aa12686a3348a1af640cafa8ce03aa6635aad4f4f54e3cf  results/06_host_perturbations/analysis/Result6_analysis/parameters/mouse_identity_diagnostic_amendment.json
87696df44734ceafbc8e5968df8272c47204f6666c2c88a46b0e3511a71753e8  results/06_host_perturbations/analysis/Result6_analysis/scripts/export_host_plot_values.py
77defb0250b3e923d0e9b3d57f6c18c50a0881c2b4ef9b2bf8721964ed040ada  results/06_host_perturbations/analysis/Result6_analysis/scripts/host_clinical_correspondence.py
ca60d20bd713f3fa5e2d8ea23807e56e077ed38b724eee8c3104498e1a5d724a  results/06_host_perturbations/analysis/Result6_analysis/scripts/host_composition.py
8bd67d3f561d4dda891958a38d74140a7ef803e67dda7bb7bf68ab00f1911fb6  results/06_host_perturbations/analysis/Result6_analysis/scripts/host_score_models.py
f2e469ee78a5a6ab66d2facd5c94a50edcd4bde36cb2a35ff30ae1bcf4b13cb8  results/06_host_perturbations/analysis/Result6_analysis/scripts/mouse_extract.py
db2672b727112cbbaf961036f0c3ddc79a90fb6f643bde76c373809fc6ff3990  results/06_host_perturbations/figures/figure_06_and_s07.py
166c440ad1ce83ed9e429bde1e9a9cafff213dc1b85c4c6f3be52af9036dee87  workflows/build_manuscript_tables.py
52f75a00e1b80da7db121b22a8bf1089e7fc255e0eaf00f5c36cffed2e6df5e3  workflows/editorial_checks.py
2fb418cd0118da970375ba2c2f51c5e864992a4621f183cf2b68a62f3575d547  workflows/export_crrm452_review.R
8962210ea8a309d1fd4b3fab536340f79217ef93c9196fc3bf3555b4c3fdd935  workflows/prepare_inputs.py
b2b856e13bd2e03ecc03201becf1a27604b841d3275607381f8e695774112375  workflows/refit_discovery.py
ebaca69e38cd77f6f8994659eddf565314dd7396d5e6b9e8aedb41fa38b74425  workflows/render_figures.py
2c0a6b94124a2ae8a370960ef83aec9e70a3af3ee3db254b36d0c1c81b8e6bb2  workflows/run_scoring.py
f5ab37d1dbbaf70f0442a43fdc4c0ccbda7fa447208944449d719055ff63595b  workflows/setup_plots.py
9b9e140908ed00a1801c03d0a72b7d3bc1744844750d8b8718b7e37cad58bc87  workflows/verify_definition.py
ac7dc5edef837a251f402150f8c6ae95078e003de91754d0e0d7d8102ee689cb  workflows/verify_replay.py
~~~~~~~~


## Software citation metadata

<!-- source-file {"path":"CITATION.cff","bytes":828,"sha256":"379c40f7c0f306315f87b23d9e9ddf07e66b9a488c60047fd14140a7d6c0a89d"} -->
~~~~~~~~text
cff-version: 1.2.0
title: "Conserved Host-Response Framework: CRRM452 analysis for pathogens-4765442"
message: "Please cite the archived version of the CRRM452 manuscript reproducibility package."
type: software
version: 0.3.2
date-released: "2026-12-10"
abstract: >-
  Reader package for the 452-gene CRRM analysis reported in the revised
  Pathogens manuscript pathogens-4765442. Source files follow Results 1–6
  and include the figure and table workflows, environment specifications,
  checksummed inputs, and bundled gene-level evidence and aggregate table data.
authors:
  - family-names: "Liu"
    given-names: "Jing"
repository-code: "https://github.com/Shiywa/conserved-host-response-framework"
license: "MIT"
keywords:
  - "CRRM452"
  - "respiratory syncytial virus"
  - "host transcriptomics"
  - "reproducibility"
~~~~~~~~
