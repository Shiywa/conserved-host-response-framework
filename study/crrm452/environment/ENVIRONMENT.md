# Replayed software environment

The isolated numerical replay used Linux x86_64, Python 3.8.17 and R 4.2.0. The Python dependencies used by the selected scripts are pinned in `requirements-replay.txt`. The replay used SciPy 1.7.3. Install the recorded R packages before fitting the discovery and supplementary models. The exact R session information for the native fits is recorded in `discovery-R-sessionInfo.txt`.

The manuscript graphics were assembled with Python 3.8.16, NumPy 1.21.6,
pandas 2.0.3, SciPy 1.9.3, and Matplotlib 3.6.3. The table assembly uses
openpyxl 3.1.2. These pins are in `requirements-figures.txt`. The source-subset
PBMC preparation used the archived PyArrow 8.0.0 environment. The Arial
typeface is a system dependency for matching the figure layout.

The recorded Python 3.12.13 and SciPy 1.16.3 environment belongs to the
earlier CRRM388 whole-blood revision. Consult the replay and figure settings
above for this version.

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

The older v0.2.0 software package documents the environment for its own test run. Use the replay pins above for this candidate and cite its final archived version when available.
