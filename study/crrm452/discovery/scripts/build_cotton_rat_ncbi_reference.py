"""Build the HispidOSU host index and document its relationship to the source gene IDs."""

import argparse
import csv
import fcntl
import gzip
import json
import math
import re
import subprocess
import tempfile
from pathlib import Path

from download_reads import md5
from host_recount import SJDB_OVERHANG, STAR, stage_reference, star_run


ACCESSION = 'GCA_041721565.1'
ASSEMBLY = f'{ACCESSION}_HispidOSU'
FTP = f'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/041/721/565/{ASSEMBLY}/'
GENE_ID = re.compile(r'\bgene_id "([^"]+)"')


def verified_archive(directory, suffix):
    archive = directory / f'{ASSEMBLY}_{suffix}'
    with (directory / 'md5checksums.txt').open() as handle:
        entries = (line.split() for line in handle if line.strip())
        checksums = {name.removeprefix('./'): checksum for checksum, name in entries}
    digest = md5(archive)
    if digest != checksums[archive.name]:
        raise ValueError(f'{archive.name} failed the published NCBI MD5 check')
    return archive, {'url': FTP + archive.name, 'md5': digest, 'bytes': archive.stat().st_size}


def expected_sequences(assembly_report):
    with assembly_report.open() as handle:
        rows = csv.reader((line for line in handle if not line.startswith('#')), delimiter='\t')
        return {row[4]: int(row[8]) for row in rows if row}


def validate_annotation(gtf, lengths):
    annotated_loci = {}
    exons = 0
    with gtf.open() as handle:
        for record in csv.reader((line for line in handle if not line.startswith('#')), delimiter='\t'):
            if not record or record[2] != 'exon':
                continue
            seqid, _, _, begin, end, _, strand, _, attributes = record
            match = GENE_ID.search(attributes)
            if match is None or not 1 <= int(begin) <= int(end) <= lengths.get(seqid, 0):
                raise ValueError(f'Invalid exon in {gtf.name} at {seqid}:{begin}-{end}')
            gene = match[1]
            if annotated_loci.setdefault(gene, (seqid, strand)) != (seqid, strand):
                raise ValueError(f'Gene ID has incompatible loci: {gene}')
            exons += 1
    if not annotated_loci:
        raise ValueError(f'No exon gene IDs found in {gtf.name}')
    return set(annotated_loci), exons


def build(work, original_counts, threads):
    root = work / 'references' / f'cotton_rat_ncbi_{ACCESSION}'
    index = root / 'STAR'
    with (root / 'build.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (index / 'complete.json').is_file():
            print(f'Existing reference index: {index}', flush=True)
            return

        fasta_archive, fasta_source = verified_archive(root, 'genomic.fna.gz')
        gtf_archive, gtf_source = verified_archive(root, 'genomic.gtf.gz')
        assembly_report, assembly_report_source = verified_archive(root, 'assembly_report.txt')
        lengths = expected_sequences(assembly_report)
        files = root / 'index_inputs'
        files.mkdir(exist_ok=True)
        fasta = stage_reference(fasta_archive, files / 'assembly.fa')
        gtf = stage_reference(gtf_archive, files / 'annotation.gtf')
        subprocess.run(['samtools', 'faidx', str(fasta)], check=True)
        with fasta.with_suffix('.fa.fai').open() as handle:
            observed = {row[0]: int(row[1]) for row in csv.reader(handle, delimiter='\t')}
        if observed != lengths:
            raise ValueError('FASTA sequences and lengths differ from the NCBI assembly report')
        gene_ids, exon_count = validate_annotation(gtf, lengths)
        with gzip.open(original_counts, 'rt') as handle:
            original_ids = {row['GeneID'] for row in csv.DictReader(handle, delimiter='\t')}
        star_version = subprocess.check_output([STAR, '--version'], text=True).strip()
        if star_version != '2.7.4a':
            raise ValueError(f'Unexpected STAR version: {star_version}')
        mean_sequence_length = sum(lengths.values()) / len(lengths)
        chr_bin_bits = min(18, int(math.log2(max(mean_sequence_length, SJDB_OVERHANG + 1))))
        print(f'Validated {len(lengths)} sequences, {len(gene_ids)} genes and {exon_count} exons', flush=True)

        staging = Path(tempfile.mkdtemp(prefix='STAR_build_', dir=root))
        command = [
            STAR, '--runMode', 'genomeGenerate', '--runThreadN', str(threads),
            '--genomeDir', str(staging), '--genomeFastaFiles', str(fasta),
            '--sjdbGTFfile', str(gtf), '--sjdbOverhang', str(SJDB_OVERHANG),
            '--genomeChrBinNbits', str(chr_bin_bits), '--limitGenomeGenerateRAM', '45000000000',
            '--outFileNamePrefix', str(staging) + '/',
        ]
        star_run(command, work / 'logs' / 'index_cotton_rat_ncbi.log')
        for name in ('Genome', 'SA', 'SAindex', 'genomeParameters.txt', 'geneInfo.tab'):
            if (staging / name).stat().st_size == 0:
                raise ValueError(f'STAR wrote an empty index component: {name}')
        with (staging / 'geneInfo.tab').open() as handle:
            indexed_count = int(next(handle))
            indexed_genes = {line.split('\t', 1)[0] for line in handle}
        if indexed_count != len(gene_ids) or indexed_genes != gene_ids:
            raise ValueError('STAR indexed gene IDs differ from the validated annotation')
        receipt = {
            'assembly': 'HispidOSU',
            'assembly_accession': ACCESSION,
            'fasta': fasta_source,
            'gtf': gtf_source,
            'assembly_report': assembly_report_source,
            'sequence_count': len(lengths),
            'genome_bp': sum(lengths.values()),
            'annotated_exons': exon_count,
            'indexed_genes': len(indexed_genes),
            'source_counts': str(original_counts),
            'source_gene_ids': len(original_ids),
            'direct_source_gene_id_matches': len(indexed_genes & original_ids),
            'star_version': star_version,
            'sjdb_overhang': SJDB_OVERHANG,
            'genome_chr_bin_nbits': chr_bin_bits,
            'build_command': command,
        }
        (staging / 'complete.json').write_text(json.dumps(receipt, indent=2) + '\n')
        staging.rename(index)
        print(f'Completed reference index: {index}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--original-counts', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=12)
    args = parser.parse_args()
    build(args.work.resolve(), args.original_counts.resolve(), args.threads)


if __name__ == '__main__':
    main()
