"""Build species-matched host indexes and generate nonfractional gene counts."""
import argparse
import csv
import fcntl
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

STAR = os.environ.get('CRRM_STAR_BIN', 'STAR')
SJDB_OVERHANG = 149
MODELS = ('A549', 'mouse', 'cotton_rat')
MODES = ('unstranded', 'forward', 'reverse')
COUNT_SUMMARY = ('N_unmapped', 'N_multimapping', 'N_noFeature', 'N_ambiguous')


def stage_reference(source, target):
    if not source.is_file():
        raise FileNotFoundError(f'Missing host reference input: {source}')
    if source.suffix != '.gz':
        return source
    if target.exists():
        return target
    partial = target.with_suffix(target.suffix + '.part')
    with gzip.open(source, 'rb') as incoming, partial.open('wb') as output:
        shutil.copyfileobj(incoming, output, length=8 * 1024 * 1024)
    partial.rename(target)
    return target


def star_run(command, log):
    print(' '.join(map(str, command)), flush=True)
    with log.open('w', encoding='utf-8') as handle:
        subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=True)


def build_index(work, model, threads):
    references = work / 'references'
    declaration = json.loads((references / 'host_sources.json').read_text())
    config = declaration[model]
    index = references / f'{model}_STAR'
    if (index / 'complete.json').exists():
        print(f'{model}: existing index is complete', flush=True)
        return
    inputs = references / f'{model}_inputs'
    inputs.mkdir(exist_ok=True)
    fasta = stage_reference(Path(config['fasta']), inputs / 'assembly.fa')
    gtf = stage_reference(Path(config['gtf']), inputs / 'annotation.gtf')
    index.mkdir(exist_ok=False)

    command = [STAR, '--runMode', 'genomeGenerate', '--runThreadN', str(threads),
               '--genomeDir', str(index), '--genomeFastaFiles', str(fasta),
               '--sjdbGTFfile', str(gtf), '--sjdbOverhang', str(SJDB_OVERHANG),
               '--limitGenomeGenerateRAM', '45000000000', '--outFileNamePrefix', str(index) + '/']
    star_run(command, work / 'logs' / f'index_{model}.log')
    for path in ('Genome', 'SA', 'SAindex', 'genomeParameters.txt', 'geneInfo.tab'):
        assert (index / path).stat().st_size > 0, path
    receipt = dict(config, star_version='2.7.4a', sjdb_overhang=SJDB_OVERHANG)
    (index / 'complete.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(f'{model}: completed host index', flush=True)


def read_gene_counts(path, expected_genes):
    with path.open() as handle:
        rows = list(csv.reader(handle, delimiter='\t'))
    table = {row[0]: tuple(map(int, row[1:])) for row in rows}
    if (len(table) != len(rows) or len(table) != expected_genes + len(COUNT_SUMMARY)
            or not set(COUNT_SUMMARY).issubset(table)
            or any(len(values) != len(MODES) or min(values) < 0 for values in table.values())):
        raise ValueError(f'Invalid integer gene counts in {path}')
    summary = {key: table.pop(key) for key in COUNT_SUMMARY}
    return table, summary


def count_library(work, run_id, threads, genome_dir=None):
    with (work / 'inputs/discovery_libraries.tsv').open() as handle:
        matches = [row for row in csv.DictReader(handle, delimiter='\t')
                   if row['run_accession'] == run_id]
    if len(matches) != 1:
        raise ValueError(f'{run_id}: expected one audited library')
    row = matches[0]
    model = row['model']
    index = (genome_dir or work / 'references' / f'{model}_STAR').resolve()
    receipt_path = index / 'complete.json'
    if not receipt_path.is_file():
        raise FileNotFoundError(f'{model}: complete standard host index required')
    receipt_bytes = receipt_path.read_bytes()
    reference = json.loads(receipt_bytes)
    index_digest = hashlib.sha256(receipt_bytes).hexdigest()
    reads = [work / 'reads' / model / run_id / f'{run_id}_{mate}.fastq.gz' for mate in (1, 2)]
    for mate, path in enumerate(reads, 1):
        if not path.is_file() or path.stat().st_size != int(row[f'read{mate}_bytes']):
            raise FileNotFoundError(f'{path}: finalized input missing or wrong size')
    output = work / 'counts' / model / run_id
    output.parent.mkdir(parents=True, exist_ok=True)
    with (output.parent / f'.{run_id}.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        with (index / 'geneInfo.tab').open() as handle:
            expected_genes = int(next(handle))
        input_md5 = [row[f'read{mate}_md5'] for mate in (1, 2)]
        if output.exists():
            saved = json.loads((output / 'qc.json').read_text())
            if saved.get('index_receipt_sha256') != index_digest or saved.get('input_md5') != input_md5:
                raise ValueError(f'{output}: existing count provenance differs from the selected inputs')
            read_gene_counts(output / 'ReadsPerGene.out.tab', expected_genes)
            print(f'{run_id}: verified count output already present', flush=True)
            return

        with tempfile.TemporaryDirectory(prefix=f'.{run_id}_', dir=output.parent) as temporary:
            stage = Path(temporary) / run_id
            stage.mkdir()
            command = [STAR, '--runThreadN', str(threads), '--genomeDir', str(index),
                       '--readFilesIn', *(str(path) for path in reads), '--readFilesCommand', 'zcat',
                       '--outFileNamePrefix', str(stage) + '/', '--twopassMode', 'None',
                       '--outSAMtype', 'None', '--outSAMunmapped', 'None', '--quantMode', 'GeneCounts']
            star_run(command, work / 'logs' / f'{run_id}_STAR.log')

            genes, count_summary = read_gene_counts(stage / 'ReadsPerGene.out.tab', expected_genes)
            with (stage / 'Log.final.out').open() as handle:
                mapping = {key.strip(): value.strip() for key, value in
                           (line.split('|', 1) for line in handle if '|' in line)}
            input_fragments = int(mapping['Number of input reads'])
            if input_fragments != int(row['ena_read_count']):
                raise ValueError(f'{run_id}: STAR input fragments differ from the ENA manifest')
            assigned = {mode: sum(values[i] for values in genes.values()) for i, mode in enumerate(MODES)}
            informative = assigned['forward'] + assigned['reverse']
            if not assigned['unstranded'] or not informative:
                raise ValueError(f'{run_id}: no informative gene counts')
            qc = {
                'run': run_id, 'model': model, 'library': row['gsm'], 'group': row['group'],
                'index': str(index), 'index_receipt_sha256': index_digest, 'input_md5': input_md5,
                'assembly': reference['assembly'], 'star_version': reference['star_version'],
                'input_fragments': input_fragments,
                'uniquely_mapped_fragments': int(mapping['Uniquely mapped reads number']),
                'uniquely_mapped_pct': float(mapping['Uniquely mapped reads %'].removesuffix('%')),
                'native_genes_in_count_table': len(genes),
                'assigned_host_fragments': assigned, 'unassigned_by_reason': count_summary,
                'forward_fraction_of_strand_assigned': assigned['forward'] / informative,
            }
            (stage / 'qc.json').write_text(json.dumps(qc, indent=2) + '\n')
            stage.rename(output)
            print(json.dumps(qc, ensure_ascii=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=12)
    commands = parser.add_subparsers(dest='action', required=True)
    build = commands.add_parser('index')
    build.add_argument('model', choices=MODELS)
    count = commands.add_parser('count')
    count.add_argument('run')
    count.add_argument('--genome-dir', type=Path, help='Select a particular verified host index')
    args = parser.parse_args()
    if args.action == 'index':
        build_index(args.work, args.model, args.threads)
    else:
        count_library(args.work, args.run, args.threads, args.genome_dir)


if __name__ == '__main__':
    main()
