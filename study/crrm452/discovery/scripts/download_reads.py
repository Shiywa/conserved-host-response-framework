"""Fetch and verify the public paired files for the audited host RNA-seq libraries."""
import argparse
import csv
import fcntl
import hashlib
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def md5(path):
    digest = hashlib.md5()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def download(row, mate, root, protocol, skip_busy):
    run = row['run_accession']
    url, expected_size, expected_md5 = (
        row[f'read{mate}_url'], int(row[f'read{mate}_bytes']), row[f'read{mate}_md5']
    )
    if not url.startswith('https://ftp.sra.ebi.ac.uk/'):
        raise ValueError(f'{run}: unexpected archive host')
    if protocol == 'http':
        url = 'http://' + url[len('https://'):]
    directory = root / row['model'] / run
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / f'{run}_{mate}.fastq.gz'
    partial = target.with_name(target.name + '.part')
    with target.with_name(target.name + '.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | (fcntl.LOCK_NB if skip_busy else 0))
        except BlockingIOError:
            print(f'{run} mate {mate}: already transferring', flush=True)
            return
        if target.exists():
            if target.stat().st_size == expected_size and md5(target) == expected_md5:
                print(f'{run} mate {mate}: verified local file', flush=True)
                return
            raise ValueError(f'{target}: existing file size or checksum differs from ENA')
        if partial.exists() and partial.stat().st_size > expected_size:
            raise ValueError(f'{partial}: partial data larger than archive metadata')
        if not partial.exists() or partial.stat().st_size < expected_size:
            print(f'{run} mate {mate}: fetching {expected_size / 1e9:.2f} GB from ENA', flush=True)
            subprocess.run(['curl', '-4', '--fail', '--location', '--show-error', '--silent',
                            '--retry', '4', '--retry-connrefused', '--retry-delay', '3', '--connect-timeout', '25',
                            '--speed-time', '90', '--speed-limit', '16384', '--continue-at', '-',
                            '--output', str(partial), url], check=True)
        if partial.stat().st_size != expected_size or md5(partial) != expected_md5:
            raise ValueError(f'{partial}: archive checksum or size validation failed')
        partial.rename(target)
        print(f'{run} mate {mate}: transfer and checksum verified', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--run', action='append', help='Include this run (repeatable).')
    parser.add_argument('--model', action='append', choices=('A549', 'mouse', 'cotton_rat'))
    parser.add_argument('--jobs', type=int, default=2)
    parser.add_argument('--protocol', choices=('https', 'http'), default='https')
    parser.add_argument('--skip-busy', action='store_true')
    args = parser.parse_args()
    with args.manifest.open(newline='') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    selected = [row for row in rows
                if (args.run is None or row['run_accession'] in args.run)
                and (args.model is None or row['model'] in args.model)]
    if not selected:
        raise ValueError('No manifest rows match this selection')
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results = [
            pool.submit(download, row, mate, args.out, args.protocol, args.skip_busy)
            for row in selected for mate in (1, 2)
        ]
        for job in results:
            job.result()


if __name__ == '__main__':
    main()
