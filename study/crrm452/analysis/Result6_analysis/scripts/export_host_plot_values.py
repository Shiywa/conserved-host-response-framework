from pathlib import Path
from itertools import combinations
import ast,json
import numpy as np,pandas as pd
from scipy import stats
OUT=Path(__file__).resolve().parents[1]
R3=OUT.parent/'clinical'
source=ast.parse((OUT/'scripts/host_score_models.py').read_text())
node=next(n for n in source.body if isinstance(n,ast.FunctionDef) and n.name=='bh')
exec(compile(ast.Module(body=[node],type_ignores=[]),'<reused BH>','exec'))
core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv')
genes=core.human_ensembl.to_numpy()
sets=json.loads((OUT/'parameters/score_gene_sets.json').read_text())
meta=pd.read_csv(OUT/'data/human_sample_manifest.csv')
with np.load(OUT/'data/human_score_arrays.npz',allow_pickle=False) as z:
 assert np.array_equal(z['human_ensembl'],genes)
 assert np.array_equal(z['unit'],meta.unit.to_numpy())
 data={'BRD4_hSAEC':dict(meta=meta,expression=z['expression'],variable=z['variable'])}
# Human intervention-unit permutations preserve each complete correlated gene vector.
cg=pd.read_csv(R3/'tables/12_clinical_gene_effects.csv')
degran=sets['Neutrophil degranulation'];
pairs=pd.read_csv(R3/'tables/03_verified_recovery_pairs.csv');assert len(pairs)==15
cx=pd.read_csv(R3/'data/processed/GSE69606_log_expression.csv.gz',index_col=0)
recovery=(cx[pairs.recovery_sample].to_numpy()-cx[pairs.acute_sample].to_numpy()).mean(1)
rec=pd.DataFrame(dict(human_ensembl=cx.index,log_expression_effect=recovery)).set_index('human_ensembl')
human=data['BRD4_hSAEC'];hm=human['meta'];intervention=hm.group.isin(['RSV','RSV + BRD4i']);x=human['expression'][intervention]
group=hm.loc[intervention,'group'].to_numpy();case=group=='RSV + BRD4i';aids=np.array(list(combinations(range(8),4)))
null=np.array([x[ii].mean(0)-x[np.setdiff1d(np.arange(8),ii)].mean(0) for ii in aids]);effect=x[case].mean(0)-x[~case].mean(0)
clinical_vectors={key:cg[cg.contrast_key.eq(key)].set_index('human_ensembl') for key in ['GSE246622_Severe_Mild','GSE69606_Severe_Mild']}
clinical_vectors['GSE69606_Recovery_Acute']=rec
alignment=[];points=[]
for key,cv in clinical_vectors.items():
    common=[g for g in degran if g in cv.index and human['variable'][np.where(genes==g)[0][0]] and np.isfinite(cv.loc[g,'log_expression_effect'])]
    ix=np.array([np.where(genes==g)[0][0] for g in common]);yy=cv.loc[common,'log_expression_effect'].to_numpy();xx=effect[ix]
    r=float(stats.spearmanr(xx,yy)[0])
    rv=np.array([stats.spearmanr(n[ix],yy)[0] for n in null]);pe=float(np.mean(np.abs(rv)>=abs(r)-1e-12))
    direction='same as recovery' if 'Recovery' in key else 'opposite to severity'
    desired=(xx*yy>0) if 'Recovery' in key else (xx*yy<0)
    alignment.append(dict(clinical_contrast=key,members=len(ix),rho=r,permutation_P=pe,allocations=70,expected_alignment=direction,directionally_aligned=int(desired.sum()),nonzero_pairs=int(((xx!=0)&(yy!=0)).sum())))
    for j,g,xc,yc,yes in zip(ix,common,xx,yy,desired):points.append(dict(clinical_contrast=key,human_ensembl=g,display_symbol=core.iloc[j].display_symbol,intervention_log_effect=xc,clinical_log_effect=yc,aligned=bool(yes)))
al=pd.DataFrame(alignment);al['adjusted_P_BH3']=bh(al.permutation_P,3)

previous=pd.read_csv(OUT/'results/clinical_gene_alignment.csv')
pd.testing.assert_frame_equal(al,previous,check_exact=False,rtol=1e-10,atol=1e-12)
pd.DataFrame(points).to_csv(OUT/'results/clinical_gene_alignment_points.csv',index=False)
pd.DataFrame(dict(human_ensembl=cx.index,recovery_minus_acute_log_effect=recovery,n_pairs=15)).to_csv(OUT/'results/frozen_recovery_gene_vector.csv',index=False)

