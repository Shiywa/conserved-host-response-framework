# CRRM452 manuscript workflows

This study package accompanies the 452-gene revision of Pathogens manuscript
pathogens-4765442. It contains 328 upregulated and 124 downregulated members,
the 9,394-gene joint tested background, frozen projection tables, scoring
definitions, and the discovery, analysis, and figure code. This package is
the CRRM452 study content of version 0.3.0.

## Public entry points

From this directory, with the appropriate environment in
[environment/ENVIRONMENT.md](environment/ENVIRONMENT.md):

```sh
python verify_definition.py
python render_figures.py S8 --output s8-figure
```

The first command reselects the exact gene IDs and directions from bundled
native-model gene-level evidence. The second renders the seven-subset
intersection figure from the bundled memberships. Arial is required to
match the manuscript layout. The verification fixture consists of discovery
model summaries and public library identifiers.

## Refit or replay with matching inputs

```sh
python refit_discovery.py --counts-root COUNTS --human-gtf GRCh38.110.gtf --workspace refit-run
python run_scoring.py clinical --input-bundle INPUTS --workspace clinical-run
python run_scoring.py all --input-bundle INPUTS --resource-root CURATED_RESOURCE --workspace replay-run
python render_figures.py all --inputs FIGURE_INPUTS --output figure-run
```

See [INPUTS.md](INPUTS.md) for sources, access, file preparation, checksums
and expected directories. To build the prepared-file layout from separately
held stage outputs, use `python prepare_inputs.py --help`. The scoring runner
supports individual analysis sections and their dependencies. Some preserved
parameter filenames and scores contain the older key `CRRM388`. Their frozen
values in this package are the revised 452-member definition.

## Verification and analysis scope

[validation/replay_checks.json](validation/replay_checks.json) records the
original isolated replay. The revision's release verification compared the
refit and the 21 downstream tables with the reference revision workflow.
Use [SUPPLEMENTARY_WORKFLOWS.md](SUPPLEMENTARY_WORKFLOWS.md) for each additional
analysis and its source requirements. [executed_source_manifest.tsv](executed_source_manifest.tsv)
and [figure_source_manifest.tsv](figure_source_manifest.tsv) link the original
executables and their portable forms using hashes.

The prepared expression tables, participant-level metadata, curated
single-cell inputs, and restricted hamster workbook stay with their respective
providers or the analysts. Provider access terms apply. Code licensing and
source notices are described in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
