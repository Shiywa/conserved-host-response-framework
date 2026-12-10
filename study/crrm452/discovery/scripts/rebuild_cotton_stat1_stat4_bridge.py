"""Apply the existing reciprocal-gene procedure to the split cotton-rat models."""
import argparse
import csv
import gzip
import json
import os
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from build_major2_cotton_rat_gene_bridge import (
    DIAMOND, MAX_EVALUE, MIN_COVERAGE, MIN_RELATIVE_SCORE_GAP, annotated_fasta,
    gene_best_hits, protein_gene_links, reciprocal, search,
)
from recount_cotton_stat1_stat4 import ORIGINAL, REPLACEMENTS, digest, write_json


SAMTOOLS = 'samtools'
MINIPROT = Path(os.environ.get('CRRM_MINIPROT_BIN', 'miniprot'))


def projected_proteins(temp, base, mouse, evidence):
    input_fasta = temp/'mouse_queries.faa'
    models = evidence['genome_predicted_stat1_stat4']
    order = [m['input_protein'] for m in models]
    sequences = {}
    with gzip.open(mouse,'rt') as handle:
        current = None
        for line in handle:
            if line.startswith('>'):
                protein = line[1:].split()[0]
                current = protein if protein in order else None
                if current:
                    sequences[current] = []
            elif current:
                sequences[current].append(line.strip())
    assert set(sequences)==set(order)
    input_fasta.write_text(''.join(f'>{p}\n'+''.join(sequences[p])+'\n' for p in order))
    # The models and their separate coding intervals were resolved in the parent reference audit.
    chrom = models[0]['chromosome']
    lo,hi = 4220000,4420000
    assert all(m['chromosome']==chrom and lo<=m['start_1_based']<m['end_1_based']<=hi for m in models)
    genome = temp/'host_reference_interval.fa'
    with genome.open('w') as out:
        subprocess.run([SAMTOOLS,'faidx',str(base/'index_inputs/assembly.fa'),f'{chrom}:{lo}-{hi}'],
                       stdout=out,check=True)
    predictions = temp/'projected_cds.gff3'
    with predictions.open('w') as out, (temp/'miniprot.log').open('w') as log:
        subprocess.run([str(MINIPROT),'-t','4','--gff','--trans',str(genome),str(input_fasta)],
                       stdout=out,stderr=log,check=True)
    decoded = {}
    positions = {}
    with predictions.open() as handle:
        for line in handle:
            if line.startswith('##PAF\t'):
                active = line.split('\t')[1]
            elif line.startswith('##STA\t'):
                decoded[active] = line.split('\t')[-1].strip().rstrip('*')
            elif not line.startswith('#'):
                fields = line.rstrip().split('\t')
                if fields[2]=='mRNA':
                    positions[active]=(int(fields[3])+lo-1,int(fields[4])+lo-1,fields[6])
    assert set(decoded)==set(order)==set(positions)
    for m,protein in zip(models,order):
        assert positions[protein]==(m['start_1_based'],m['end_1_based'],m['strand'])
        assert decoded[protein].count('*')==m['internal_stop_indicator']
    return dict((g,decoded[p]) for g,p in zip(REPLACEMENTS,order))


def make_bridge(work, output, threads):
    base = work/'references/cotton_rat_ncbi_GCA_041721565.1'
    evidence_path = work/'reanalysis/orthology/STAT1_reference_model_audit.json'
    evidence = json.loads(evidence_path.read_text())
    inputs = json.loads((work/'references/host_orthology_inputs/download_sources.json').read_text())
    mouse_source = Path(inputs['mouse']['path'])
    original_cotton = work/'reanalysis/orthology/cotton_rat_proteins.fa'
    original_mousedb = work/'reanalysis/orthology/mouse_proteins.dmnd'
    output.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='crrm_stat_split_bridge_') as tmp:
        temp = Path(tmp)
        projections = projected_proteins(temp,base,mouse_source,evidence)
        links = protein_gene_links(base/'GCA_041721565.1_HispidOSU_genomic.gff.gz')
        cotton = temp/'cotton_split_proteins.fa'
        mouse = temp/'mouse_proteins.fa'
        filtered = set()
        with original_cotton.open() as source,cotton.open('w') as target:
            for line in source:
                if line.startswith('>'):
                    p=line[1:].split()[0]
                    save=links[p]!=ORIGINAL
                    if not save:
                        filtered.add(p)
                if save:
                    target.write(line)
            for name,seq in projections.items():
                target.write(f'>{name}\n{seq}\n')
        assert filtered=={'KAL1770700.1'}
        c_links = {p:g for p,g in links.items() if g!=ORIGINAL}
        c_links.update((name,name) for name in projections)
        m_links = annotated_fasta(mouse_source,mouse)
        c_db = temp/'cotton_split_proteins.dmnd'
        with (output/'compound_removal_makedb.log').open('w') as log:
            subprocess.run([str(DIAMOND),'makedb','--in',str(cotton),'--db',str(c_db),
                            '--threads',str(threads),'--ignore-warnings'],check=True,stdout=log,stderr=log)
        forward, reverse = temp/'cotton_to_mouse.tsv', temp/'mouse_to_cotton.tsv'
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs = [pool.submit(search,cotton,original_mousedb,forward,threads),
                    pool.submit(search,mouse,c_db,reverse,threads)]
            for task in jobs:
                task.result()
        a = gene_best_hits(forward,c_links,m_links)
        b = gene_best_hits(reverse,m_links,c_links)
        records = list(reciprocal(a,b))
        stats_by_candidate = {row['cotton_rat_gene_id']:row for row in records
                              if row['cotton_rat_gene_id'] in REPLACEMENTS}
        assert len(stats_by_candidate)==2
        for gene,exp in zip(REPLACEMENTS,('ENSMUSG00000026104','ENSMUSG00000062939')):
            assert stats_by_candidate[gene]['mouse_ensembl']==exp
            assert stats_by_candidate[gene]['passes_primary_score_gap']
        for log_file in (forward.with_suffix('.log'),reverse.with_suffix('.log'),temp/'miniprot.log'):
            (output/log_file.name).write_bytes(log_file.read_bytes())
    bridge = output/'cotton_rat_mouse_gene_bridge.tsv'
    staged = bridge.with_suffix('.tsv.part')
    with staged.open('w',newline='') as handle:
        table = csv.DictWriter(handle,fieldnames=list(records[0]),delimiter='\t')
        table.writeheader()
        table.writerows(records)
    staged.replace(bridge)
    report = {
        'method': 'Existing reciprocal protein-to-gene scoring applied to the cotton-rat '
                  'protein catalogue with the composite entry excluded and the two '
                  'genome-projected models included',
        'same_mouse_reference_database': str(original_mousedb),
        'reference_evidence': str(evidence_path),
        'evidence_sha256': digest(evidence_path),
        'removed_cotton_locus': ORIGINAL,
        'removed_protein_accessions': sorted(filtered),
        'minimum_coverage_pct_for_each_protein': MIN_COVERAGE,
        'maximum_evalue': float(MAX_EVALUE),
        'minimum_primary_best_over_runner_up_relative_gap': MIN_RELATIVE_SCORE_GAP,
        'reciprocal_unique_gene_pairs': len(records),
        'primary_gene_pairs': sum(row['passes_primary_score_gap'] for row in records),
        'projected_protein_qc': [
            dict(gene_id=g,translated_length=len(seq),internal_stop_indicators=seq.count('*'),
                 reverse_mapping=stats_by_candidate[g]) for g,seq in projections.items()
        ],
        'bridge': str(bridge),
    }
    write_json(output/'bridge_summary.json',report)
    print(json.dumps(report['projected_protein_qc'],indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('--threads',type=int,default=10)
    args=p.parse_args()
    work=args.work.resolve()
    make_bridge(work,work/'reanalysis/cotton_stat1_stat4_recount/reanalysis/orthology',args.threads)
