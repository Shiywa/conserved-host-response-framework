"""Join the frozen discovery design to official ENA records using experiment and specimen IDs."""
import argparse
import csv
import json
import re
from collections import Counter
from pathlib import Path


def read_table(path, delimiter=','):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def experiment_id(source):
    return re.search(r'(?:SRX|ERX|DRX)\d+', source).group()


def biosample_id(source):
    return re.search(r'SAM[NED][A-Z]?\d+', source).group()


def discovery_samples(project):
    revision = project / 'revisions/crrm_revision_20261111'
    for sample in read_table(revision / 'phase04_source_qualification/tables/01_A549_identity_crosswalk.csv'):
        yield dict(series='GSE231788', model='A549', gsm=sample['gsm'], sample_id=sample['count_column'],
                   group=sample['condition'], timepoint='48h', age_group='',
                   biosample=sample['BioSample'], experiment=sample['SRA_experiment'],
                   archived_run=sample['SRA_run'])

    phase1 = revision / 'phase01_sample_manifest'
    frozen = read_table(phase1 / 'tables/11_all_construction_176_library_records.csv')
    cotton_metadata = {
        s['sample_id']: s for s in read_table(project / 'data/processed/phase1/GSE297903_sample_metadata.csv')
    }
    for series, model, primary_role in [
        ('GSE197868', 'mouse', 'Primary lung comparison'),
        ('GSE297903', 'cotton_rat', 'Day1 age-averaged contrast with PBS controls'),
    ]:
        geo = {
            row['geo_accession']: row
            for row in read_table(phase1 / 'evidence/geo_cached' / f'{series}_cached_samples.csv')
        }
        for row in frozen:
            if row['accession'] != series or row['primary_role'] != primary_role:
                continue
            gsm = row['gsm']
            sample = geo[gsm]
            sample_id = row['expression_column']
            if model == 'cotton_rat':
                assert sample_id == sample['description.1'], (gsm, sample_id, sample['description.1'])
                age = cotton_metadata[sample_id]['age_group']
                timepoint = row['timepoint']
                group = age + '_' + ('PBS' if timepoint == 'day0' else 'RSV')
            else:
                assert row['tissue'].casefold() == 'lung'
                age = ''
                timepoint = '12h'
                group = row['condition']
            yield dict(series=series, model=model, gsm=gsm, sample_id=sample_id, group=group,
                       timepoint=timepoint, age_group=age, biosample=biosample_id(sample['relation']),
                       experiment=experiment_id(sample['relation.1']), archived_run='')


def join_runs(samples, inputs):
    run_tables = {}
    for series in ('GSE231788', 'GSE197868', 'GSE297903'):
        runs = read_table(inputs / f'{series}_ENA_runs.tsv', delimiter='\t')
        counts = Counter(run['experiment_accession'] for run in runs)
        if any(n != 1 for n in counts.values()):
            raise ValueError(f'{series}: more than one archive run per experiment')
        run_tables[series] = {run['experiment_accession']: run for run in runs}

    for sample in samples:
        run = run_tables[sample['series']][sample['experiment']]
        assert sample['biosample'] == run['sample_accession'], (sample, run['sample_accession'])
        assert run['library_name'] == sample['gsm'], (sample, run['library_name'])
        assert run['library_layout'] == 'PAIRED', run['run_accession']
        if sample['archived_run']:
            assert sample['archived_run'] == run['run_accession'], (sample, run['run_accession'])
        urls, sizes, hashes = (
            run[field].split(';') for field in ('fastq_ftp', 'fastq_bytes', 'fastq_md5')
        )
        assert len(urls) == len(sizes) == len(hashes) == 2
        record = {k: v for k, v in sample.items() if k != 'archived_run'}
        record.update(run_accession=run['run_accession'], study_accession=run['study_accession'],
                      read_layout=run['library_layout'], ena_read_count=run['read_count'],
                      ena_base_count=run['base_count'])
        for mate, (url, size, digest) in enumerate(zip(urls, sizes, hashes), start=1):
            assert url.startswith('ftp.sra.ebi.ac.uk/') and url.endswith(f'_{mate}.fastq.gz'), url
            assert re.fullmatch('[a-f0-9]{32}', digest), digest
            record.update({f'read{mate}_url': 'https://' + url, f'read{mate}_bytes': int(size),
                           f'read{mate}_md5': digest})
        yield record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--inputs', type=Path, required=True)
    args = parser.parse_args()
    samples = list(join_runs(discovery_samples(args.project), args.inputs))
    assert len(samples) == len({s['gsm'] for s in samples}) == len({s['run_accession'] for s in samples}) == 36
    group_counts = Counter((s['model'], s['group']) for s in samples)
    expected = {
        ('A549', 'mock'): 3, ('A549', 'rsv'): 3, ('mouse', 'Control'): 3,
        ('mouse', 'RSV'): 3, ('cotton_rat', 'adult_PBS'): 6, ('cotton_rat', 'adult_RSV'): 6,
        ('cotton_rat', 'geriatric_PBS'): 6, ('cotton_rat', 'geriatric_RSV'): 6,
    }
    assert group_counts == expected, group_counts
    with (args.inputs / 'discovery_libraries.tsv').open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(samples[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(samples)
    summary = {
        model: {
            'libraries': sum(s['model'] == model for s in samples),
            'compressed_bytes': sum(s['read1_bytes'] + s['read2_bytes'] for s in samples if s['model'] == model),
            'groups': {group: n for (label, group), n in group_counts.items() if label == model},
        }
        for model in ('A549', 'mouse', 'cotton_rat')
    }
    (args.inputs / 'discovery_libraries_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
