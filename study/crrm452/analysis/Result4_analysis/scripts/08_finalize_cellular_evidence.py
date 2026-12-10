from pathlib import Path
from datetime import datetime, timezone
from itertools import combinations
from math import comb
import ast, hashlib, json, subprocess, os
import numpy as np
import pandas as pd
from scipy import stats

OUT=Path(__file__).resolve().parents[1]
def dump(path,data):
    path.write_text(json.dumps(data,indent=2,ensure_ascii=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+'\n')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()

plan=json.loads((OUT/'parameters/analysis_plan_v1.json').read_text())
scores=pd.read_csv(OUT/'results/profile_scores.csv'); permutation_cache={}
src=(OUT/'scripts/04_score_and_test_profiles.py').read_text();tree=ast.parse(src)
for name in ['unpaired_allocations','infer','contrast_rows','bh']:
    node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name==name);exec(ast.get_source_segment(src,node))

# Uniform shared-gene measurement sensitivity for the four-lineage decomposition.
supported=pd.read_csv(OUT/'results/detection_supported_score_profiles.csv')
patient=pd.read_csv(OUT/'results/PBMC_patient_composition_and_scores.csv')
types=['B_cell','T_cell','NK_cell','Monocyte'];units=patient.analysis_unit.tolist()
pb=supported[supported.source_label.eq('Infant_PBMC')&supported.view.eq('canonical')&supported.unit_resolved&supported.analysis_celltype.isin(types)&supported.analysis_unit.isin(units)]
idx=pd.MultiIndex.from_product([units,types],names=['analysis_unit','analysis_celltype'])
gg=pb.set_index(['analysis_unit','analysis_celltype']).reindex(idx)
assert len(gg)==144 and gg.cells.ge(30).all()
fractions=gg.cells.to_numpy().reshape(36,4);fractions=fractions/fractions.sum(axis=1,keepdims=True)
targets=['CRRM388','Outside IFN lists','Neutrophil degranulation'];cube=gg[targets].to_numpy().reshape(36,4,3)
ia=np.flatnonzero(patient.infection_status.ne('Healthy'));ib=np.flatnonzero(patient.infection_status.eq('Healthy'))
pref=fractions[ib].mean(axis=0);observed=np.einsum('ik,ikt->it',fractions,cube);fixed=np.einsum('k,ikt->it',pref,cube)
rng=np.random.default_rng(20261113);bo=[];bf=[]
for _ in range(2000):
    aa=rng.choice(ia,len(ia),replace=True);bb=rng.choice(ib,len(ib),replace=True)
    pr=fractions[bb].mean(axis=0);ff=np.einsum('k,ikt->it',pr,cube)
    bo.append(observed[aa].mean(axis=0)-observed[bb].mean(axis=0));bf.append(ff[aa].mean(axis=0)-ff[bb].mean(axis=0))
bo=np.array(bo);bf=np.array(bf);rows=[]
for j,target in enumerate(targets):
    for name,mat,boot in [('Observed composition',observed,bo),('Fixed healthy composition',fixed,bf)]:
        lo,hi=np.quantile(boot[:,j],[.025,.975]);rows.append(dict(score=target,model=name,estimate=mat[ia,j].mean()-mat[ib,j].mean(),lower=lo,upper=hi,case_units=19,control_units=17,measurement_method='Common source-shared expression-supported genes',status='Exploratory measurement sensitivity',interval='95% stratified-patient bootstrap;2000 draws'))
pd.DataFrame(rows).to_csv(OUT/'results/PBMC_composition_measurement_sensitivity.csv',index=False)

# Balanced three-state ALI summaries: all displayed states use the same donor/time strata.
ali=scores[scores.source_label.eq('Berg_ALI')&scores.view.eq('canonical')&scores.analysis_celltype.eq('Epithelial_cell')&scores.unit_resolved&scores.cells.ge(30)]
targets=['CRRM388','IFN-alpha','Outside IFN lists'];keys=['analysis_unit','time']
elig=ali[ali.infection_status.isin(['ctrl','bystdr','inf'])].groupby(keys).infection_status.nunique().eq(3)
common=elig[elig].index
balanced=ali.set_index(keys).loc[common].reset_index()
summary=balanced.groupby(['analysis_unit','infection_status'])[targets].mean().reset_index()
summary.to_csv(OUT/'results/Berg_three_state_matched_profiles.csv',index=False)
tests=[]
for case,control in [('inf','ctrl'),('bystdr','ctrl'),('inf','bystdr')]:
    for target in targets:
        a=summary[summary.infection_status.eq(case)].set_index('analysis_unit')[target]
        b=summary[summary.infection_status.eq(control)].set_index('analysis_unit')[target]
        units0=a.index.intersection(b.index);r=infer(a.loc[units0],b.loc[units0],paired=True)
        tests.append(dict(comparison=f'{case} minus {control}',score=target,paired_donors=len(units0),matched_donor_times=len(common),scope='Declared complete-common-time sensitivity; all three states balanced',**r))
tests=pd.DataFrame(tests)
for _,ix in tests.groupby('score').groups.items():tests.loc[ix,'adjusted_P']=bh(tests.loc[ix,'P'])
tests.to_csv(OUT/'results/Berg_three_state_matched_effects.csv',index=False)

