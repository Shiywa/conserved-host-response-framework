"""Reassign STAR integer counts after splitting the composite cotton-rat gene model."""
import argparse
import csv
import fcntl
import gzip
import hashlib
import json
import shutil
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from itertools import islice
from pathlib import Path

from host_recount import STAR, count_library, read_gene_counts, star_run
from run_ready_host_recount import assemble_matrix, ready


ORIGINAL = 'HispidOSU_008688'
REPLACEMENTS = (ORIGINAL + '_Stat1', ORIGINAL + '_Stat4')
TRANSCRIPT_FILES = ('geneInfo.tab', 'transcriptInfo.tab', 'exonInfo.tab', 'exonGeTrInfo.tab')


def digest(path):
    sha = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024*1024), b''):
            sha.update(block)
    return sha.hexdigest()


def write_json(path, data):
    pending = path.with_suffix(path.suffix + '.part')
    pending.write_text(json.dumps(data, indent=2) + '\n')
    pending.replace(path)


def symlink(src, dest):
    assert src.exists(), src
    if dest.exists():
        assert dest.is_symlink() and dest.resolve() == src.resolve(), dest
    else:
        dest.symlink_to(src)


def prepare_work(work, stage):
    for name in ('inputs', 'references', 'logs', 'counts', 'audit'):
        (stage/name).mkdir(parents=True, exist_ok=True)
    symlink(work/'inputs/discovery_libraries.tsv', stage/'inputs/discovery_libraries.tsv')
    symlink(work/'reads', stage/'reads')
    for model in ('A549', 'mouse'):
        symlink(work/'counts'/model, stage/'counts'/model)
    with (stage/'inputs/discovery_libraries.tsv').open() as handle:
        cohort = [r for r in csv.DictReader(handle, delimiter='\t') if r['model']=='cotton_rat']
    if len(cohort) != 24 or any(not ready(stage,row) for row in cohort):
        raise ValueError('The original 24 cotton-rat paired libraries are required')
    for r in cohort:
        run = r['run_accession']
        saved = json.loads((work/'counts/cotton_rat'/run/'qc.json').read_text())
        assert saved['input_md5'] == [r['read1_md5'],r['read2_md5']]
    return cohort


def check_split(work, cohort, chrom, bridge_start, bridge_end):
    matches = []
    for r in cohort:
        run = r['run_accession']
        with (work/'counts/cotton_rat'/run/'SJ.out.tab').open() as handle:
            for fields in csv.reader(handle, delimiter='\t'):
                if fields[:3] != [chrom, str(bridge_start), str(bridge_end)]:
                    continue
                if fields[3] in ('0','2'):
                    matches.append({'run': run, 'unique': int(fields[6]), 'multimapped': int(fields[7])})
    return matches


def prepare_annotation(work, stage, cohort):
    base = work/'references/cotton_rat_ncbi_GCA_041721565.1'
    gtf = base/'index_inputs/annotation.gtf'
    audit_source = work/'reanalysis/orthology/STAT1_reference_model_audit.json'
    audit = json.loads(audit_source.read_text())
    left, right = audit['genome_predicted_stat1_stat4']
    assert [a['best_and_runner_up_mouse_loci'][0]['mouse_symbol'] for a in (left,right)] == ['Stat1','Stat4']
    chromosome = left['chromosome']
    assert right['chromosome'] == chromosome and left['strand'] == right['strand'] == '-'
    gap_left, gap_right = left['end_1_based'], right['start_1_based']
    assert gap_right > gap_left
    split_point = (gap_left + gap_right)//2
    token = f'gene_id "{ORIGINAL}";'
    saved = []
    with gtf.open() as handle:
        for line in handle:
            if token not in line:
                continue
            fields = line.rstrip().split('\t')
            assert fields[0]==chromosome and fields[6]=='-'
            if fields[2]=='exon':
                saved.append((int(fields[3]),int(fields[4])))
    exons = sorted(set(saved))
    assert len(exons)==len(saved)==56 and all(a[1]<b[0] for a,b in zip(exons,exons[1:]))
    groups = ([x for x in exons if x[1]<split_point], [x for x in exons if x[0]>split_point])
    assert all(groups) and len(groups[0])+len(groups[1])==len(exons)
    bridge_start, bridge_end = groups[0][-1][1]+1, groups[1][0][0]-1
    matches = check_split(work,cohort,chromosome,bridge_start,bridge_end)
    if any(x['unique'] or x['multimapped'] for x in matches):
        raise ValueError(f'Unresolved evidence for the annotation junction between loci: {matches}')
    models = []
    for name, values, candidate in zip(REPLACEMENTS, groups, (left,right)):
        name_attr = f'gene_id "{name}"; gene_name "{name}"; gene_biotype "protein_coding";'
        tr_attr = name_attr + f' transcript_id "{name}.t1";'
        bounds = (values[0][0], values[-1][1])
        assert bounds[0]<=candidate['start_1_based']<=candidate['end_1_based']<=bounds[1]
        models.append({
            'gene_id': name, 'bounds': bounds, 'n_exons': len(values),
            'exons': values,
        })
        yield_regions = [('gene', bounds, name_attr), ('transcript', bounds, tr_attr)]
        yield_regions += [('exon', region, tr_attr) for region in reversed(values)]
        models[-1]['gtf_records'] = [
            '\t'.join(map(str, (chromosome, 'CRRM_reference_audit', kind, start, end,
                                '.', '-', '.', attributes))) + '\n'
            for kind,(start,end),attributes in yield_regions
        ]
    output = stage/'references/cotton_rat_split_annotation.gtf'
    pending = output.with_suffix('.gtf.part')
    inserted = False
    with gtf.open() as source, pending.open('w') as destination:
        for line in source:
            if token not in line:
                destination.write(line)
            elif not inserted:
                for model in models:
                    destination.writelines(model['gtf_records'])
                inserted = True
    assert inserted
    pending.replace(output)
    correction = {
        'base_assembly': 'GCA_041721565.1',
        'base_annotation': str(gtf),
        'base_annotation_sha256': digest(gtf),
        'corrected_annotation': str(output),
        'corrected_annotation_sha256': digest(output),
        'evidence': str(audit_source),
        'retained_exons': len(exons),
        'split_coordinate': split_point,
        'chromosome': chromosome,
        'removed_annotated_junction_between_models': [bridge_start,bridge_end],
        'crossing_junction_read_counts_in_original_alignments': matches,
        'libraries_checked': len(cohort),
        'models': [{k:v for k,v in r.items() if k!='gtf_records'} for r in models],
        'rule': 'Assign original exons to the two full-coverage host protein-alignment intervals '
                'by midpoint of their intergenic gap, including the originally annotated UTRs. '
                'Require entirely disjoint sets and no read support for the removed cross-model junction.',
    }
    write_json(stage/'audit/annotation_split.json',correction)
    print('Validated annotation split:', [(x['gene_id'],x['n_exons']) for x in correction['models']],
          'cross-model reads:', sum(x['unique']+x['multimapped'] for x in matches), flush=True)
    return output, correction


def pilot_read_pairs(stage, temporary, run, count):
    outputs = []
    for mate in (1,2):
        source = stage/'reads/cotton_rat'/run/f'{run}_{mate}.fastq.gz'
        dest = temporary/f'pilot_R{mate}.fastq.gz'
        with gzip.open(source,'rb') as inc, gzip.open(dest,'wb') as out:
            n = 0
            for line in islice(inc,4*count):
                out.write(line)
                n += 1
        assert n==4*count, source
        outputs.append(dest)
    return outputs


def pilot_command(index, output, inputs, threads):
    return [STAR,'--runThreadN',str(threads),'--genomeDir',str(index),
            '--readFilesIn',*(str(x) for x in inputs),
            '--readFilesCommand','zcat','--outFileNamePrefix',str(output)+'/',
            '--twopassMode','None','--outSAMtype','None','--outSAMunmapped','None',
            '--quantMode','GeneCounts']


def mapping_fields(path):
    with path.open() as handle:
        return {key.strip(): value.strip() for key,value in
                (line.split('|',1) for line in handle if '|' in line)}


def load_junctions(path):
    with path.open() as handle:
        return {tuple(line.split()[:4]) for line in handle}


def prepare_index(work, stage, annotation, correction, cohort, threads):
    base = work/'references/cotton_rat_ncbi_GCA_041721565.1/STAR'
    out = stage/'references/STAR_split_count'
    receipt = out/'complete.json'
    if receipt.exists():
        saved = json.loads(receipt.read_text())
        assert saved['count_annotation_sha256']==correction['corrected_annotation_sha256']
        assert saved['base_index_receipt_sha256']==digest(base/'complete.json')
        for f, checksum in saved['count_metadata_sha256'].items():
            assert digest(out/f)==checksum
        return out
    pilot_run = next(r['run_accession'] for r in cohort if r['group']=='adult_RSV')
    subset_size = 100000
    with tempfile.TemporaryDirectory(prefix='crrm_split_count_pilot_') as temp:
        tmp = Path(temp)
        reads = pilot_read_pairs(stage,tmp,pilot_run,subset_size)
        runtime, overlay = tmp/'runtime',tmp/'overlay'
        runtime.mkdir()
        overlay.mkdir()
        command = pilot_command(base,runtime,reads,threads)
        command += ['--sjdbGTFfile',str(annotation),'--sjdbInsertSave','Basic']
        star_run(command,stage/'logs/pilot_runtime_annotation.log')
        generated = runtime/'_STARgenome'
        for name in TRANSCRIPT_FILES:
            assert (generated/name).stat().st_size>0, generated/name
        before = load_junctions(base/'sjdbList.out.tab')
        after = load_junctions(generated/'sjdbList.out.tab')
        assert after == before, 'The runtime annotation changed STAR alignment junctions'
        out.mkdir(exist_ok=True)
        for p in base.iterdir():
            if p.name in (*TRANSCRIPT_FILES,'complete.json','Log.out','sjdbList.fromGTF.out.tab'):
                continue
            symlink(p,out/p.name)
        for name in (*TRANSCRIPT_FILES,'sjdbList.fromGTF.out.tab'):
            shutil.copyfile(generated/name,out/name)
        with (base/'geneInfo.tab').open() as handle:
            n_original = int(next(handle))
            original = {line.split('\t',1)[0] for line in handle}
        with (out/'geneInfo.tab').open() as handle:
            n_split = int(next(handle))
            updated = {line.split('\t',1)[0] for line in handle}
        assert n_split==n_original+1 and updated-original==set(REPLACEMENTS) and original-updated=={ORIGINAL}
        star_run(pilot_command(out,overlay,reads,threads),stage/'logs/pilot_split_count_index.log')
        p, p_summary = read_gene_counts(runtime/'ReadsPerGene.out.tab',n_split)
        q, q_summary = read_gene_counts(overlay/'ReadsPerGene.out.tab',n_split)
        assert p==q and p_summary==q_summary, 'Saved count index differs from the official runtime GTF'
        pr, qr = [mapping_fields(x/'Log.final.out') for x in (runtime,overlay)]
        for field in ('Number of input reads','Uniquely mapped reads number','Number of splices: Total'):
            assert pr[field]==qr[field], field
        assert int(pr['Number of input reads'])==subset_size
        assert set(REPLACEMENTS).issubset(q)
    retained = json.loads((base/'complete.json').read_text())
    retained.update({
        'base_index': str(base),
        'base_index_receipt_sha256': digest(base/'complete.json'),
        'method': 'Original sequence index and indexed splice junctions, with STAR-generated split annotation count metadata',
        'count_annotation': str(annotation),
        'count_annotation_sha256': correction['corrected_annotation_sha256'],
        'indexed_genes': n_split,
        'indexed_alignment_junctions_verified_equal_to_base': len(before),
        'count_metadata_sha256': {f:digest(out/f) for f in TRANSCRIPT_FILES},
        'pilot_run': pilot_run,
        'pilot_fragments': subset_size,
        'pilot_integer_counts_match_runtime_gtf': True,
        'pilot_split_reverse_counts': {name:q[name][2] for name in REPLACEMENTS},
    })
    write_json(receipt,retained)
    print('Validated split STAR count index and runtime-annotation agreement',retained['pilot_split_reverse_counts'],
          flush=True)
    return out


def recount(stage, index, cohort, workers, threads):
    errors = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        scheduled = {pool.submit(count_library,stage,r['run_accession'],threads,index):r['run_accession']
                     for r in cohort}
        for task in as_completed(scheduled):
            run = scheduled[task]
            try:
                task.result()
            except Exception as error:
                errors[run] = str(error)
                print(run,error,flush=True)
    if errors:
        raise RuntimeError(json.dumps(errors))
    output = assemble_matrix(stage/'counts/cotton_rat','cotton_rat',
                             [r['run_accession'] for r in cohort],len(cohort))
    assert output['complete_discovery_cohort'] and output['strand_mode']=='reverse'
    print(json.dumps(output),flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--threads',type=int,default=12)
    a = p.parse_args()
    work = a.work.resolve()
    stage = work/'reanalysis/cotton_stat1_stat4_recount'
    stage.mkdir(parents=True,exist_ok=True)
    with (stage/'recount.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        cohort = prepare_work(work,stage)
        annotation, correction = prepare_annotation(work,stage,cohort)
        index = prepare_index(work,stage,annotation,correction,cohort,a.threads)
        recount(stage,index,cohort,a.workers,a.threads)


if __name__=='__main__':
    main()
