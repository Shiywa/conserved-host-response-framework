"""Compare split-locus integer counts and the resulting CRRM membership."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

from compare_major2_crrm_membership import (
    MODELS, native_evidence, read_table, summarize, write_table,
)
from recount_cotton_stat1_stat4 import ORIGINAL, REPLACEMENTS, write_json


REVIEW_GENES = {
    'STAT1':'ENSG00000115415',
    'STAT4':'ENSG00000138378',
}


def count_comparison(work, stage, output):
    mat = 'counts/cotton_rat/host_integer_counts.tsv.gz'
    old = pd.read_csv(work/mat,sep='\t',index_col=0)
    new = pd.read_csv(stage/mat,sep='\t',index_col=0)
    assert old.columns.tolist()==new.columns.tolist() and len(new.columns)==24
    assert set(old)-set(new)==set() and old.shape[0]+1==new.shape[0]
    assert set(new.index)-set(old.index)==set(REPLACEMENTS)
    assert set(old.index)-set(new.index)=={ORIGINAL}
    shared=old.index.drop(ORIGINAL)
    delta=new.loc[shared,old.columns]-old.loc[shared,old.columns]
    meta=pd.read_csv(stage/'inputs/discovery_libraries.tsv',sep='\t').set_index('gsm')
    old_norm=pd.read_csv(work/'reanalysis/de/cotton_rat_sample_qc.tsv',sep='\t').set_index('gsm')
    new_norm=pd.read_csv(stage/'reanalysis/de/cotton_rat_sample_qc.tsv',sep='\t').set_index('gsm')
    counts=pd.DataFrame({'old_composite_integer_count':old.loc[ORIGINAL],
                         'Stat1_integer_count':new.loc[REPLACEMENTS[0]],
                         'Stat4_integer_count':new.loc[REPLACEMENTS[1]]})
    counts.index.name='library'
    counts['group']=meta.loc[counts.index,'group']
    counts['run']=meta.loc[counts.index,'run_accession']
    counts['split_sum_minus_old_composite']=counts.Stat1_integer_count+counts.Stat4_integer_count-counts.old_composite_integer_count
    counts['n_other_genes_with_changed_counts']=delta.ne(0).sum()
    counts['max_absolute_count_change_other_genes']=delta.abs().max()
    for short,norm,source in [('old_composite',old_norm,'old_composite_integer_count'),
                              ('Stat1',new_norm,'Stat1_integer_count'),
                              ('Stat4',new_norm,'Stat4_integer_count')]:
        effective=norm.loc[counts.index,'filtered_library_size']*norm.loc[counts.index,'TMM_factor']
        counts[short+'_normalized_CPM']=1.e6*counts[source]/effective
    counts.reset_index().to_csv(output/'stat1_stat4_sample_counts.tsv',sep='\t',index=False)
    run_checks=[]
    for r in counts.reset_index().itertuples(index=False):
        other_path=work/'counts/cotton_rat'/r.run/'qc.json'
        split_path=stage/'counts/cotton_rat'/r.run/'qc.json'
        old_qc=json.loads(other_path.read_text())
        new_qc=json.loads(split_path.read_text())
        assert new_qc['input_md5']==old_qc['input_md5'] and new_qc['input_fragments']==old_qc['input_fragments']
        run_checks.append(dict(run=r.run,
                               uniquely_mapped_fragment_change=new_qc['uniquely_mapped_fragments']-old_qc['uniquely_mapped_fragments']))
    qc=dict(samples=len(counts),old_counted_genes=len(old),new_counted_genes=len(new),
            split_sum_matches_composite_in=int(counts.split_sum_minus_old_composite.eq(0).sum()),
            max_absolute_split_count_sum_difference=int(counts.split_sum_minus_old_composite.abs().max()),
            unaffected_gene_rows_with_changed_counts=int(delta.ne(0).any(axis=1).sum()),
            max_absolute_count_change_other_genes=int(delta.abs().max().max()),
            max_absolute_change_in_uniquely_mapped_fragments=max(abs(x['uniquely_mapped_fragment_change']) for x in run_checks))
    return counts, qc, run_checks


def compare_membership(work, atlas, output):
    prior = {g['human_ensembl']:g['rebuilt_direction'] for g in
             read_table(work/'reanalysis/results/rebuilt_CRRM.tsv')}
    current = {g['human_ensembl']:g['rebuilt_direction'] for g in read_table(output/'rebuilt_CRRM.tsv')}
    assert len(prior)==451
    source=atlas/'revisions/crrm_revision_20261111/phase05_mapping_corrected_reconstruction'
    graph=read_table(source/'mapping/babelgene22.9_mouse_human_one_to_one.csv')
    symbols={r['human_ensembl']:r['display_symbol']
             for r in read_table(source/'construction/experimental_consensus/all_mapped_gene_evidence.csv')}
    ids=prior.keys() | current.keys()
    rows=[]
    for ident in sorted(ids):
        old,new=prior.get(ident,''),current.get(ident,'')
        status='added' if not old else 'removed' if not new else 'direction_changed' if old!=new else 'retained'
        rows.append(dict(human_ensembl=ident,display_symbol=symbols.get(ident,''),
                         previous_451_direction=old,split_recount_direction=new,status=status))
    write_table(output/'split_recount_vs_451.tsv',rows)
    return prior,current,graph,[r for r in rows if r['status']!='retained']


def gene_evidence(stage, graph, panel):
    b=read_table(stage/'reanalysis/orthology/cotton_rat_mouse_gene_bridge.tsv')
    ct={r['mouse_ensembl']:r['cotton_rat_gene_id'] for r in b if r['cotton_rat_gene_id'] in REPLACEMENTS}
    hm={r['human_ensembl']:r['ensembl'] for r in graph}
    params=dict(fdr=.05,abs_logFC=.58)
    stats,_=native_evidence(stage/'reanalysis/de',params)
    rows=[]
    for symbol,human in REVIEW_GENES.items():
        mouse=hm.get(human,'')
        ids=(human,mouse,ct.get(mouse,''))
        for model,native in zip(MODELS,ids):
            result=stats[model].get(native)
            rows.append(dict(symbol=symbol,human_ensembl=human,model=model,native_gene=native,
                             tested=result is not None,log2FC=None if result is None else result[0],
                             FDR=None if result is None else result[1],
                             passes_original_thresholds=None if result is None else result[2],
                             split_recount_CRRM_direction=panel.get(human,'')))
    return rows


def verify_non_cotton_models(work, stage):
    result = {}
    for model in ('A549','mouse'):
        file = f'{model}_edgeR_QLF.tsv.gz'
        source = pd.read_csv(work/'reanalysis/de'/file,sep='\t').set_index('feature_id')
        current = pd.read_csv(stage/'reanalysis/de'/file,sep='\t').set_index('feature_id')
        assert source.index.equals(current.index)
        assert source.passes_original_thresholds.equals(current.passes_original_thresholds)
        columns = ['logFC','FDR']
        np.testing.assert_allclose(source[columns],current[columns],rtol=1e-8,atol=1e-10)
        result[model] = {
            'genes':len(source),
            'max_abs_log2FC_change':float((source.logFC-current.logFC).abs().max()),
            'max_abs_FDR_change':float((source.FDR-current.FDR).abs().max()),
        }
    return result


def compare_orthology(work, stage):
    table = 'reanalysis/orthology/cotton_rat_mouse_gene_bridge.tsv'
    prior, current = ({r['cotton_rat_gene_id']:r for r in read_table(root/table)}
                      for root in (work,stage))
    shared = prior.keys() & current.keys()
    fields = ('mouse_ensembl','passes_primary_score_gap')
    different = sorted(g for g in shared if any(prior[g][f]!=current[g][f] for f in fields))
    return {
        'previous_pairs': len(prior),
        'split_recount_pairs': len(current),
        'added_cotton_loci': sorted(current.keys()-prior.keys()),
        'lost_cotton_loci': sorted(prior.keys()-current.keys()),
        'shared_cotton_loci_with_changed_mouse_partner_or_gate': different,
    }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work',type=Path)
    parser.add_argument('atlas',type=Path)
    args=parser.parse_args()
    work,atlas=args.work.resolve(),args.atlas.resolve()
    stage=work/'reanalysis/cotton_stat1_stat4_recount'
    output=stage/'reanalysis/results'
    summarize(stage,atlas)
    replay = verify_non_cotton_models(work,stage)
    counts, qc, run_checks=count_comparison(work,stage,output)
    old,new,graph,changes=compare_membership(work,atlas,output)
    evidence=gene_evidence(stage,graph,new)
    write_table(output/'stat1_stat4_discovery_evidence.tsv',evidence)
    summary=dict(count_validation=qc, whole_library_alignment_checks=run_checks,
                 other_discovery_model_replay=replay,
                 orthology_comparison=compare_orthology(work,stage),
                 previous_members=len(old),split_recount_members=len(new),
                 upregulated=sum(s=='up' for s in new.values()),
                 downregulated=sum(s=='down' for s in new.values()),
                 membership_changes=changes,
                 gene_evidence=evidence,
                 normalized_CPM_medians_by_group=counts.groupby('group')[
                     ['Stat1_normalized_CPM','Stat4_normalized_CPM']].median().to_dict(orient='index'))
    write_json(output/'STAT1_STAT4_recount_summary.json',summary)
    print(json.dumps({k:v for k,v in summary.items() if k!='whole_library_alignment_checks'},indent=2),flush=True)


if __name__=='__main__':
    main()
