"""Reconstruct the three-model CRRM and compare it to the submitted frozen sets."""

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile


MODELS = ('A549', 'mouse', 'cotton_rat')
XLSX_NS = {'s': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}


def read_table(path):
    opener = gzip.open if path.suffix == '.gz' else open
    delimiter = ',' if path.suffix == '.csv' else '\t'
    with opener(path, 'rt', encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def write_table(path, rows):
    if not rows:
        raise ValueError(f'No rows for {path}')
    partial = path.with_suffix(path.suffix + '.part')
    with partial.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    partial.replace(path)


def yes(value):
    return str(value).strip().lower() in {'true', 't', '1'}


def direction(value):
    return 'up' if value > 0 else 'down' if value < 0 else 'zero'


def canonical_direction(value):
    value = value.strip().lower()
    if value in {'up', 'upregulated', 'up-regulated'}:
        return 'up'
    if value in {'down', 'downregulated', 'down-regulated'}:
        return 'down'
    raise ValueError(f'Unrecognized frozen direction {value!r}')


def submitted_directions(path):
    with ZipFile(path) as workbook:
        sheet = ElementTree.fromstring(workbook.read('xl/worksheets/sheet1.xml'))
        strings = []
        if 'xl/sharedStrings.xml' in workbook.namelist():
            shared = ElementTree.fromstring(workbook.read('xl/sharedStrings.xml'))
            strings = [''.join(t.text or '' for t in entry.findall('.//s:t', XLSX_NS))
                       for entry in shared.findall('s:si', XLSX_NS)]
    items = {}
    for row in sheet.findall('.//s:sheetData/s:row', XLSX_NS):
        fields = {}
        for cell in row.findall('s:c', XLSX_NS):
            column = re.match(r'[A-Z]+', cell.attrib['r']).group()
            value = cell.findtext('s:v', default='', namespaces=XLSX_NS)
            if cell.attrib.get('t') == 's' and value:
                value = strings[int(value)]
            elif cell.attrib.get('t') == 'inlineStr':
                value = ''.join(t.text or '' for t in cell.findall('.//s:t', XLSX_NS))
            fields[column] = value
        ident = fields.get('B', '')
        if re.fullmatch(r'ENSG\d+', ident):
            if ident in items:
                raise ValueError(f'Duplicate submitted gene ID in {path}: {ident}')
            items[ident] = canonical_direction(fields['C'])
    return items


def full_projected_sets(atlas, baseline_directory, thresholds):
    previous_file = baseline_directory / 'construction' / 'experimental_consensus' / 'all_mapped_gene_evidence.csv'
    old_results = {row['human_ensembl']: row for row in read_table(previous_file)}
    tested = {human for human, row in old_results.items()
              if all(yes(row[f'{model}_mapped_and_tested']) for model in MODELS)}
    membership = {}
    for human in sorted(tested):
        row = old_results[human]
        effects = tuple(float(row[f'{model}_log2FC']) for model in MODELS)
        fdrs = tuple(float(row[f'{model}_FDR']) for model in MODELS)
        signs = {direction(x) for x in effects}
        if (len(signs) == 1 and all(abs(x) > thresholds['abs_logFC'] for x in effects)
                and all(q < thresholds['fdr'] for q in fdrs)):
            membership[human] = next(iter(signs))

    frozen = {row['human_ensembl']: row for row in
              read_table(baseline_directory / 'tables' / '04_CRRM_v2_priority388_members.csv')}
    frozen_signs = {human: canonical_direction(row['frozen_direction']) for human, row in frozen.items()}
    table_s1 = atlas / '当前稿件' / '补充表' / 'TableS1_388基因与功能.xlsx'
    table_s9 = atlas / 'resubmit' / 'TableS9_25基因颗粒定位证据.xlsx'
    if len(tested) != 8607 or len(frozen_signs) != 388 or membership != frozen_signs:
        raise ValueError('The archived original model evidence did not reconstruct the submitted 388-gene module')
    if submitted_directions(table_s1) != frozen_signs:
        raise ValueError('Frozen gene IDs or directions differ from the submitted Table S1A')

    annotated = submitted_directions(table_s9)
    atlas_annotation = (baseline_directory.parent / 'phase10_functional_comparison_20261112' /
                        'tables' / '06_all388_annotation_edges.csv')
    subgroup = {row['human_ensembl'] for row in read_table(atlas_annotation)
                if row['library'] == 'Reactome98' and row['term_id'] == 'R-HSA-6798695'
                and row['direction'] == 'up'}
    if (len(annotated) != 25 or set(annotated) != subgroup
            or any(frozen_signs.get(human) != sign for human, sign in annotated.items())):
        raise ValueError('The original 25 annotated members did not agree with Table S9')
    return tested, frozen_signs, set(annotated), old_results


def native_evidence(directory, thresholds):
    stats = {}
    admitted = {}
    for model in MODELS:
        res = read_table(directory / f'{model}_edgeR_QLF.tsv.gz')
        universe = read_table(directory / f'{model}_testing_universe.tsv.gz')
        evidence = {}
        for row in res:
            effect, q = float(row['logFC']), float(row['FDR'])
            passes = q < thresholds['fdr'] and abs(effect) > thresholds['abs_logFC']
            if passes != yes(row['passes_original_thresholds']):
                raise ValueError(f'Inconsistent threshold at {model} feature {row["feature_id"]}')
            evidence[row['feature_id']] = (effect, q, passes)
        if len(evidence) != len(res) or set(evidence) != {r['feature_id'] for r in universe if yes(r['tested'])}:
            raise ValueError(f'Model evidence and expression-filter file differ for {model}')
        stats[model] = evidence
        admitted[model] = {r['feature_id'] for r in universe if yes(r['admitted_to_filter'])}
    return stats, admitted


def one_to_one_map(pairs, name):
    result = dict(pairs)
    if len(result) != len(pairs) or len(set(result.values())) != len(pairs):
        raise ValueError(f'Nonunique gene projection in {name}')
    return result


def project_models(graph, bridge, admitted, primary):
    human = {gene: gene for gene in admitted['A549']}
    mouse = one_to_one_map([(r['human_ensembl'], r['ensembl']) for r in graph
                            if r['ensembl'] in admitted['mouse']], 'frozen mouse-to-human table')
    cotton_to_mouse = one_to_one_map([
        (r['mouse_ensembl'], r['cotton_rat_gene_id']) for r in bridge
        if r['cotton_rat_gene_id'] in admitted['cotton_rat'] and
        (not primary or yes(r['passes_primary_score_gap']))
    ], 'cotton-rat-to-mouse protein bridge')
    cotton = {h: cotton_to_mouse[m] for h, m in mouse.items() if m in cotton_to_mouse}
    return dict(A549=human, mouse=mouse, cotton_rat=cotton)


def new_membership(projection, stats):
    tested_by_model = {
        model: {human for human, native in projection[model].items() if native in stats[model]}
        for model in MODELS
    }
    tested = set.intersection(*tested_by_model.values())
    results = {}
    for human in sorted(tested):
        effects = [stats[model][projection[model][human]] for model in MODELS]
        signs = {direction(row[0]) for row in effects}
        if len(signs) == 1 and all(row[2] for row in effects):
            results[human] = next(iter(signs))
    return tested, tested_by_model, results


def compare_gene(human, old_sign, projection, stats, historical, subgroup):
    original = historical[human]
    row = {
        'human_ensembl': human,
        'gene_symbol': original['display_symbol'],
        'frozen_direction': old_sign,
        'original_25_gene_subset': human in subgroup,
    }
    states = []
    for model in MODELS:
        feature = projection[model].get(human)
        new = stats[model].get(feature)
        if feature is None:
            state = 'no_eligible_projection_or_annotation'
        elif new is None:
            state = 'expression_filtered'
        elif direction(new[0]) != old_sign:
            state = 'zero_or_different_direction'
        elif not new[2]:
            state = 'same_direction_below_threshold'
        else:
            state = 'same_direction_passes_thresholds'
        states.append(state)
        row.update({
            f'{model}_status': state,
            f'{model}_old_log2FC': original[f'{model}_log2FC'],
            f'{model}_old_FDR': original[f'{model}_FDR'],
            f'{model}_new_native_gene': feature,
            f'{model}_new_log2FC': new[0] if new else None,
            f'{model}_new_FDR': new[1] if new else None,
            f'{model}_new_direction': direction(new[0]) if new else None,
            f'{model}_new_thresholds_met': new[2] if new else None,
        })
    priority = ('no_eligible_projection_or_annotation', 'expression_filtered',
                'zero_or_different_direction', 'same_direction_below_threshold')
    row['comparison_status'] = next((state for state in priority if state in states), 'retained_original_direction')
    return row


def census(rows):
    status = Counter(r['comparison_status'] for r in rows)
    retained = status['retained_original_direction']
    threshold_loss = status['same_direction_below_threshold']
    expression_loss = status['expression_filtered']
    mapping_loss = status['no_eligible_projection_or_annotation']
    discordant = status['zero_or_different_direction']
    return dict(
        original_size=len(rows),
        all_three_testable=retained + threshold_loss + discordant,
        all_three_same_original_direction=retained + threshold_loss,
        all_three_same_direction_and_thresholds=retained,
        same_direction_but_thresholds_failed=threshold_loss,
        testable_but_direction_differs=discordant,
        expression_filter_loss=expression_loss,
        annotation_or_mapping_loss=mapping_loss,
    )


def evaluate(graph, bridge, admitted, stats, historical, original_tested, frozen, subset, primary):
    projection = project_models(graph, bridge, admitted, primary)
    tested, tested_by_model, membership = new_membership(projection, stats)
    rows = [compare_gene(h, d, projection, stats, historical, subset) for h, d in frozen.items()]
    small = [row for row in rows if row['original_25_gene_subset']]
    overlap = set(frozen) & set(membership)
    shared_universe = original_tested & tested
    union = set(frozen) | set(membership)
    if sum(membership[h] == frozen[h] for h in overlap) != census(rows)['all_three_same_direction_and_thresholds']:
        raise ValueError('The frozen retention categories and the rederived membership disagree')
    named_rows = [
        dict(human_ensembl=human, rebuilt_direction=sign, original_member=human in frozen,
             original_direction=frozen.get(human), previously_testable_in_all_three=human in original_tested,
             **{f'{model}_native_gene': projection[model][human] for model in MODELS},
             **{f'{model}_log2FC': stats[model][projection[model][human]][0] for model in MODELS},
             **{f'{model}_FDR': stats[model][projection[model][human]][1] for model in MODELS})
        for human, sign in membership.items()
    ]
    return dict(
        summary=dict(
            model_eligible_mappings={model: len(projection[model]) for model in MODELS},
            model_mapped_and_tested={model: len(tested_by_model[model]) for model in MODELS},
            rebuilt_genes_tested_in_all_three=len(tested),
            tested_in_all_three_in_both_analyses=len(shared_universe),
            rebuilt_size=len(membership),
            rebuilt_up=sum(sign == 'up' for sign in membership.values()),
            rebuilt_down=sum(sign == 'down' for sign in membership.values()),
            overlap_ignoring_direction=len(overlap),
            shared_with_reversed_frozen_direction=sum(membership[h] != frozen[h] for h in overlap),
            new_members=len(set(membership) - set(frozen)),
            new_members_already_testable_in_original=len((set(membership) - set(frozen)) & original_tested),
            jaccard=len(overlap) / len(union),
            jaccard_within_shared_testing_universe=len(overlap) / len(union & shared_universe),
            original_388=census(rows), original_25=census(small),
        ),
        frozen=rows, subset=small, rebuilt=named_rows,
    )


def summarize(work, atlas):
    version = 'crrm_revision_20261111'
    baseline = atlas / 'revisions' / version / 'phase05_mapping_corrected_reconstruction'
    config = baseline / 'parameters' / 'experimental_consensus_v2.json'
    params = json.loads(config.read_text())
    thresholds = dict(fdr=params['per_family_q_lt'], abs_logFC=params['per_family_abs_log2FC_gt'])
    original_tested, frozen, subset, original_results = full_projected_sets(atlas, baseline, thresholds)
    de = work / 'reanalysis' / 'de'
    mapping = work / 'reanalysis' / 'orthology'
    graph_path = baseline / 'mapping' / 'babelgene22.9_mouse_human_one_to_one.csv'
    graph = read_table(graph_path)
    if not all(yes(row['eligible_one_to_one']) and float(row['support_n_max']) >= 3 for row in graph):
        raise ValueError('Unexpected links in the frozen mouse-human table')
    bridge_path = mapping / 'cotton_rat_mouse_gene_bridge.tsv'
    bridge = read_table(bridge_path)
    stats, admitted = native_evidence(de, thresholds)

    arguments = (graph, bridge, admitted, stats, original_results, original_tested, frozen, subset)
    primary = evaluate(*arguments, primary=True)
    sensitivity = evaluate(*arguments, primary=False)
    if not {row['human_ensembl'] for row in primary['rebuilt']} <= {row['human_ensembl'] for row in sensitivity['rebuilt']}:
        raise ValueError('The score-margin sensitivity set unexpectedly changed a primary mapping')

    output = work / 'reanalysis' / 'results'
    output.mkdir(exist_ok=True)
    write_table(output / 'frozen_388_retention.tsv', primary['frozen'])
    write_table(output / 'frozen_25_retention.tsv', primary['subset'])
    write_table(output / 'rebuilt_CRRM.tsv', primary['rebuilt'])
    configurations = dict(primary=primary['summary'], score_gap_sensitivity=sensitivity['summary'])
    report = dict(
        original_tested_in_all_three=len(original_tested),
        original_thresholds=dict(FDR_lt=thresholds['fdr'], absolute_log2FC_gt=thresholds['abs_logFC']),
        original_membership_replayed_and_verified=True,
        comparison_uses_unchanged_within_species_DE_and_selection_rules=True,
        cotton_rat_new_annotation_bridge=json.loads((mapping / 'bridge_summary.json').read_text()),
        frozen_mouse_human_table_sha256=hashlib.sha256(graph_path.read_bytes()).hexdigest(),
        **configurations,
    )
    (output / 'major2_crrm_comparison.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(configurations, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--atlas', type=Path, required=True)
    args = parser.parse_args()
    summarize(args.work.resolve(), args.atlas.resolve())
