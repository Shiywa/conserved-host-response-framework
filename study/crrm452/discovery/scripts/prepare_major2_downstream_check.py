"""Prepare the two frozen CRRM panels for side-by-side downstream scoring."""

import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from compare_major2_crrm_membership import MODELS, native_evidence, new_membership, project_models, read_table, yes


def write_csv(path, records):
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def needed_gene_symbols(gtf, ids):
    symbols = {}
    with gtf.open() as handle:
        for line in handle:
            if '\tgene\t' not in line:
                continue
            text = line.split('\t', 8)[8]
            key = re.search(r'\bgene_id "([^"]+)"', text)
            match = re.search(r'\bgene_name "([^"]+)"', text)
            if key and match and key[1] in ids:
                symbols[key[1]] = match[1]
    return symbols


def define_panels(work, atlas, output):
    revision = atlas / 'revisions' / 'crrm_revision_20261111'
    external = revision / 'phase18_Result2_external_response_20261112'
    frozen_file = external / 'parameters' / 'frozen_CRRM388.csv'
    rebuilt_file = work / 'reanalysis' / 'results' / 'rebuilt_CRRM.tsv'
    frozen = {r['human_ensembl']: r['frozen_direction'] for r in read_table(frozen_file)}
    rebuilt = {r['human_ensembl']: r['rebuilt_direction'] for r in read_table(rebuilt_file)}
    assert len(frozen) == 388 and len(rebuilt) == 451
    prior = revision / 'phase05_mapping_corrected_reconstruction'
    history = read_table(prior / 'construction' / 'experimental_consensus' / 'all_mapped_gene_evidence.csv')
    old_background = {r['human_ensembl'] for r in history if all(yes(r[f'{m}_mapped_and_tested']) for m in MODELS)}
    symbols = {r['human_ensembl']: r['display_symbol'] for r in history if r['display_symbol']}
    historical_symbols = symbols.copy()
    graph = read_table(prior / 'mapping' / 'babelgene22.9_mouse_human_one_to_one.csv')
    orthology = work / 'reanalysis' / 'orthology' / 'cotton_rat_mouse_gene_bridge.tsv'
    stats, admitted = native_evidence(work / 'reanalysis' / 'de', {'fdr': .05, 'abs_logFC': .58})
    projection = project_models(graph, read_table(orthology), admitted, primary=True)
    new_background, _, rerun = new_membership(projection, stats)
    assert rebuilt == rerun
    reference = json.loads((work / 'references' / 'A549_STAR' / 'complete.json').read_text())
    use = new_background - symbols.keys()
    symbols.update(needed_gene_symbols(Path(reference['gtf']), use))
    term_file = revision / 'phase10_functional_comparison_20261112' / 'data' / 'public' / 'ReactomePathways.gmt'
    with term_file.open() as handle:
        term = next(parts[2:] for line in handle if (parts := line.rstrip().split('\t'))[1] == 'R-HSA-6798695')
    source_symbols = set(term)

    def branch(background, members, labels):
        degree = Counter(labels[h] for h in background if h in labels)
        return {h for h, sign in members.items() if sign == 'up' and
                labels.get(h) in source_symbols and degree[labels[h]] == 1}

    original_branch = branch(old_background, frozen, historical_symbols)
    new_branch = branch(new_background, rebuilt, symbols)
    previous_branch = {r['human_ensembl'] for r in read_table(work / 'reanalysis' / 'results' / 'frozen_25_retention.tsv')}
    assert original_branch == previous_branch and len(original_branch) == 25
    retained_branch = original_branch & rebuilt.keys()
    assert len(retained_branch) == 22
    union = dict(frozen)
    union.update(rebuilt)
    pool = [dict(human_ensembl=h, display_symbol=symbols.get(h) or h, frozen_direction=sign)
            for h, sign in union.items()]
    write_csv(output / 'projection_pool.csv', pool)
    declaration = dict(
        frozen_388=frozen, rebuilt_451=rebuilt,
        original_25=sorted(original_branch), retained_22=sorted(retained_branch),
        rebuilt_annotated_branch=sorted(new_branch),
        original_module_sha256=hashlib.sha256(frozen_file.read_bytes()).hexdigest(),
        rebuilt_module_sha256=hashlib.sha256(rebuilt_file.read_bytes()).hexdigest(),
        branch_reference='Reactome release 98 R-HSA-6798695. Original direction and exact unique symbol rule.',
    )
    (output / 'locked_panels.json').write_text(json.dumps(declaration, indent=2) + '\n')
    print('Panel sizes:', len(frozen), len(rebuilt), 'branch sizes:', len(original_branch), len(new_branch), flush=True)


def prepare_stage(output, kind, source, config, pool, clinical_metadata=None):
    for subdir in ('scripts', 'parameters', 'tables', 'logs', 'mapping', 'data/processed'):
        (output / subdir).mkdir(parents=True, exist_ok=True)
    for name in (config, 'declaration_receipt.json'):
        shutil.copyfile(source / 'parameters' / name, output / 'parameters' / name)
    shutil.copyfile(pool, output / 'parameters' / 'frozen_CRRM388.csv')
    if kind == 'external':
        script = (source / 'scripts' / '01_prepare_external_inputs.R').read_text()
        guard = 'stopifnot(nrow(core)==388)'
        assert script.count(guard) == 1
        script = script.replace(guard, 'stopifnot(nrow(core)==489)')
        export = output / 'scripts' / '02_export_prepared_inputs.R'
        shutil.copyfile(source / 'scripts' / export.name, export)
    else:
        script = (source / 'scripts' / '02_prepare_clinical_inputs.R').read_text()
        first, remainder = script.split('# Primary matrix:', 1)
        core_phase = remainder.split('\nprobeids<-', 1)[0]
        marker = "register('GSE246622',x,m246,rep(TRUE,nrow(m246))"
        assert core_phase.count(marker) == 1 and clinical_metadata
        restriction = (
            f'locked<-read.csv("{clinical_metadata}",check.names=FALSE);'
            'stopifnot(nrow(locked)==262,all(locked$sample_id%in%colnames(x)));'
            'x<-x[,locked$sample_id,drop=FALSE];'
            "register('GSE246622',x,locked,rep(TRUE,nrow(locked))"
        )
        pbmc_lines = [line for line in script.splitlines()
                      if line.startswith(('g<-series(file.path(P,\'data/raw/GSE69606/', 'stopifnot(nrow(m)==43,'))]
        assert len(pbmc_lines) == 2
        script = first + '# Primary matrix:' + core_phase.replace(marker, restriction) + '\n' + '\n'.join(pbmc_lines)
    target = output / 'scripts' / f'prepare_{kind}.R'
    target.write_text(script + '\n')
    with (output / 'logs' / 'prepare.log').open('w') as log:
        subprocess.run(['Rscript', '--vanilla', str(target)], stdout=log, stderr=subprocess.STDOUT, check=True)
        if kind == 'external':
            subprocess.run(['Rscript', '--vanilla', str(export)], stdout=log, stderr=subprocess.STDOUT, check=True)
    print(f'Prepared {kind} comparison expressions', flush=True)


def main(work, atlas):
    out = work / 'reanalysis' / 'downstream_check'
    out.mkdir(exist_ok=True)
    define_panels(work, atlas, out)
    pool = out / 'projection_pool.csv'
    rev = atlas / 'revisions' / 'crrm_revision_20261111'
    metadata = rev / 'clinical_otherwisehealthy_262_r1' / 'main' / 'data' / 'processed' / 'GSE246622_metadata.csv'
    with ThreadPoolExecutor(max_workers=2) as executor:
        jobs = [
            executor.submit(prepare_stage, out / 'external', 'external',
                            rev / 'phase18_Result2_external_response_20261112', 'analysis_plan_v1.json', pool),
            executor.submit(prepare_stage, out / 'clinical', 'clinical',
                            rev / 'phase20_Result3_clinical_analysis_20261112',
                            'clinical_analysis_plan_v1.json', pool, metadata),
        ]
        for job in jobs:
            job.result()


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--work', type=Path, required=True)
    cli.add_argument('--atlas', type=Path, required=True)
    args = cli.parse_args()
    main(args.work.resolve(), args.atlas.resolve())
