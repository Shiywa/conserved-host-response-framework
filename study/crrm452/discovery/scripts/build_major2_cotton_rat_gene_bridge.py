"""Map cotton-rat coding loci to Ensembl 102 mouse loci by reciprocal protein hits."""

import argparse
import csv
import gzip
import json
import os
import re
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import unquote


DIAMOND = Path(os.environ.get('CRRM_DIAMOND_BIN','diamond'))
MIN_COVERAGE = 70
MAX_EVALUE = '1e-10'
MIN_RELATIVE_SCORE_GAP = 0.05


def protein_gene_links(gff):
    links = defaultdict(set)
    with gzip.open(gff, 'rt') as handle:
        for line in handle:
            if '\tCDS\t' not in line:
                continue
            fields = line.rstrip().split('\t')
            attributes = {k: unquote(v) for k, v in
                          (part.split('=', 1) for part in fields[8].split(';') if '=' in part)}
            if attributes.get('protein_id') and attributes.get('locus_tag'):
                links[attributes['protein_id']].add(attributes['locus_tag'])
    return {protein: next(iter(genes)) for protein, genes in links.items() if len(genes) == 1}


def annotated_fasta(source, target, cotton_links=None):
    links = {}
    with gzip.open(source, 'rt') as handle, target.open('w') as out:
        write_sequence = False
        for line in handle:
            if not line.startswith('>'):
                if write_sequence:
                    out.write(line)
                continue
            protein = line[1:].split()[0]
            if cotton_links is None:
                match = re.search(r'\bgene:(ENSMUSG\d+)', line)
                gene = match.group(1) if match else None
            else:
                gene = cotton_links.get(protein)
            write_sequence = gene is not None
            if write_sequence:
                if protein in links:
                    raise ValueError(f'Duplicate peptide accession {protein} in {source}')
                links[protein] = gene
                out.write(f'>{protein}\n')
    if not links:
        raise ValueError(f'No peptide-to-gene links from {source}')
    return links


def search(query, database, output, threads):
    partial = output.with_suffix('.tsv.part')
    command = [str(DIAMOND), 'blastp', '--db', str(database), '--query', str(query),
               '--out', str(partial), '--threads', str(threads), '--sensitive', '--ignore-warnings',
               '--evalue', MAX_EVALUE, '--query-cover', str(MIN_COVERAGE),
               '--subject-cover', str(MIN_COVERAGE), '--max-target-seqs', '0',
               '--outfmt', '6', 'qseqid', 'sseqid', 'evalue', 'bitscore', 'pident']
    with output.with_suffix('.log').open('w') as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    partial.replace(output)


def gene_best_hits(path, query_links, target_links):
    pairs = defaultdict(dict)
    with path.open() as handle:
        for query, subject, evalue, bits, pident in csv.reader(handle, delimiter='\t'):
            source, target = query_links[query], target_links[subject]
            score = (float(bits), -float(evalue), float(pident))
            options = pairs[source]
            if target not in options or score > options[target]:
                options[target] = score
    best = {}
    for query, hits in pairs.items():
        ranked = sorted(hits.items(), key=lambda item: (-item[1][0], item[0]))
        top_gene, score = ranked[0]
        runner = ranked[1][1][0] if len(ranked) > 1 else None
        gap = (score[0] - runner) / score[0] if runner is not None else 1.0
        best[query] = (top_gene, score, gap)
    return best


def reciprocal(cotton_best, mouse_best):
    for cotton, (mouse, score, cotton_gap) in sorted(cotton_best.items()):
        reverse = mouse_best.get(mouse)
        if reverse is None or reverse[0] != cotton or min(cotton_gap, reverse[2]) <= 0:
            continue
        yield {
            'cotton_rat_gene_id': cotton,
            'mouse_ensembl': mouse,
            'cotton_to_mouse_bitscore': score[0],
            'mouse_to_cotton_bitscore': reverse[1][0],
            'cotton_to_mouse_identity_pct': score[2],
            'mouse_to_cotton_identity_pct': reverse[1][2],
            'cotton_best_vs_second_gap': cotton_gap,
            'mouse_best_vs_second_gap': reverse[2],
            'passes_primary_score_gap': min(cotton_gap, reverse[2]) >= MIN_RELATIVE_SCORE_GAP,
        }


def build(work, threads):
    root = work / 'reanalysis' / 'orthology'
    root.mkdir(parents=True, exist_ok=True)
    reference = work / 'references' / 'cotton_rat_ncbi_GCA_041721565.1'
    sources = json.loads((work / 'references' / 'host_orthology_inputs' / 'download_sources.json').read_text())
    cotton_gff = reference / 'GCA_041721565.1_HispidOSU_genomic.gff.gz'
    proteins = [
        Path(sources['cotton_rat']['path']),
        Path(sources['mouse']['path']),
    ]
    staged = [root / 'cotton_rat_proteins.fa', root / 'mouse_proteins.fa']
    databases = [path.with_suffix('.dmnd') for path in staged]
    links = [
        annotated_fasta(proteins[0], staged[0], protein_gene_links(cotton_gff)),
        annotated_fasta(proteins[1], staged[1]),
    ]
    print('Linked peptides and native coding loci:', [(len(link), len(set(link.values()))) for link in links], flush=True)
    # These are verified peptide releases. Short compositionally simple peptides
    # can trigger DIAMOND's heuristic warning about a nucleotide-like input.
    for fasta, database in zip(staged, databases):
        subprocess.run([str(DIAMOND), 'makedb', '--in', str(fasta), '--db', str(database),
                        '--threads', str(threads), '--ignore-warnings'], check=True)

    alignments = [root / 'cotton_rat_to_mouse.tsv', root / 'mouse_to_cotton_rat.tsv']
    with ThreadPoolExecutor(max_workers=2) as pool:
        tasks = [pool.submit(search, staged[i], databases[1 - i], alignments[i], threads) for i in range(2)]
        for task in tasks:
            task.result()

    options = [gene_best_hits(alignments[i], links[i], links[1 - i]) for i in range(2)]
    rows = list(reciprocal(*options))
    if not rows:
        raise ValueError('No unique reciprocal coding-locus matches')
    bridge = root / 'cotton_rat_mouse_gene_bridge.tsv'
    partial = bridge.with_suffix('.tsv.part')
    with partial.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    partial.replace(bridge)
    audit = {
        'method': 'Reciprocal unique best protein bit scores, collapsed to gene loci over all annotated isoforms',
        'minimum_coverage_pct_for_each_protein': MIN_COVERAGE,
        'maximum_evalue': float(MAX_EVALUE),
        'minimum_primary_best_over_runner_up_relative_gap': MIN_RELATIVE_SCORE_GAP,
        'sensitivity_rule': 'Retain unique reciprocal best hits with any strictly positive score gap',
        'reciprocal_unique_gene_pairs': len(rows),
        'primary_gene_pairs': sum(row['passes_primary_score_gap'] for row in rows),
        'software': subprocess.check_output([str(DIAMOND), 'version'], text=True).strip(),
        'sources': sources,
        'cotton_rat_gff': str(cotton_gff),
        'bridge': str(bridge),
    }
    (root / 'bridge_summary.json').write_text(json.dumps(audit, indent=2) + '\n')
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=20)
    args = parser.parse_args()
    build(args.work.resolve(), args.threads)
