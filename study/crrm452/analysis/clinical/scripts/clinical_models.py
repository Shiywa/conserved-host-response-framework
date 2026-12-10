from pathlib import Path
import hashlib,itertools,json,math,os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np,pandas as pd
from scipy import stats
OUT=Path(__file__).resolve().parents[1]
def save(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
def write(x,name):x.to_csv(OUT/'tables'/name,index=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
cfg=json.loads((OUT/'parameters/clinical_analysis_plan_v1.json').read_text());receipt=json.loads((OUT/'parameters/declaration_receipt.json').read_text());assert sha(OUT/'parameters/clinical_analysis_plan_v1.json')==receipt['plan_sha256']
native=json.loads((OUT/'logs/native_matrix_verification.json').read_text());assert native['primary_matches_author_batch_workbook'] and native['RMA_export_matches_author_workbook']
core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv').set_index('human_ensembl');br=pd.read_csv(OUT/'parameters/frozen_functional_branches.csv');branches=br.branch.drop_duplicates().tolist();rng=np.random.default_rng(20261120)
def truth(x):return pd.Series(x).astype(str).str.lower().eq('true').to_numpy()
def padjust(p,method,n=None):
 p=np.asarray(p,float);good=np.flatnonzero(np.isfinite(p));out=np.full(len(p),np.nan);n=max(n or len(good),len(good))
 if not len(good):return out
 order=good[np.argsort(p[good],kind='stable')];rank=np.arange(1,len(order)+1);v=np.maximum.accumulate((n-rank+1)*p[order]) if method=='holm' else np.minimum.accumulate((p[order]*n/rank)[::-1])[::-1];out[order]=np.minimum(v,1);return out
def welch(y,g):
 y=np.asarray(y,float);g=np.asarray(g,bool);a=y[g];b=y[~g];empty=dict(effect=np.nan,se=np.nan,df=np.nan,CI95_low=np.nan,CI95_high=np.nan,p_value=np.nan)
 if min(len(a),len(b))<2 or not np.isfinite(y).all():return empty
 v1=np.var(a,ddof=1)/len(a);v0=np.var(b,ddof=1)/len(b);se=np.sqrt(v1+v0);eff=float(a.mean()-b.mean())
 if se<1e-15:return dict(effect=eff,se=0.,df=float(len(y)-2),CI95_low=eff,CI95_high=eff,p_value=1. if abs(eff)<1e-15 else 0.)
 df=(v1+v0)**2/(v1*v1/(len(a)-1)+v0*v0/(len(b)-1));q=stats.t.ppf(.975,df);return dict(effect=eff,se=float(se),df=float(df),CI95_low=float(eff-q*se),CI95_high=float(eff+q*se),p_value=float(2*stats.t.sf(abs(eff/se),df)))
def paired(v):
 v=np.asarray(v,float);n=len(v)
 if n<2 or not np.isfinite(v).all():return dict(effect=np.nan,se=np.nan,df=np.nan,CI95_low=np.nan,CI95_high=np.nan,p_value=np.nan)
 mean=float(v.mean());se=float(np.std(v,ddof=1)/np.sqrt(n));q=stats.t.ppf(.975,n-1);return dict(effect=mean,se=se,df=float(n-1),CI95_low=float(mean-q*se),CI95_high=float(mean+q*se),p_value=float(2*stats.t.sf(abs(mean/se),n-1)))
def ols_hc3(y,X,c):
 y=np.asarray(y,float);X=np.asarray(X,float);c=np.asarray(c,float);pinv=np.linalg.pinv(X);res=y-X@(pinv@y);h=np.einsum('ij,ji->i',X,pinv);w=c@pinv;se=float(np.sqrt(np.sum((w*res/(1-h))**2)));eff=float(w@y);df=len(y)-X.shape[1];q=stats.t.ppf(.975,df);return dict(effect=eff,se=se,df=float(df),CI95_low=float(eff-q*se),CI95_high=float(eff+q*se),p_value=float(2*stats.t.sf(abs(eff/se),df)))
def independent_permutation(y,g):
 y=np.asarray(y,float);g=np.asarray(g,bool);n=len(y);nt=int(g.sum());obs=abs(y[g].mean()-y[~g].mean());ncomb=math.comb(n,nt)
 if ncomb<=100000:
  ix=np.asarray(list(itertools.combinations(range(n),nt)));sums=y[ix].sum(axis=1);null=sums/nt-(y.sum()-sums)/(n-nt);return float(np.mean(np.abs(null)>=obs-1e-12)),len(null),'Exact group-label allocations'
 count=0
 for start in range(0,19999,1000):
  size=min(1000,19999-start);ix=np.argsort(rng.random((size,n)),axis=1)[:,:nt];sums=y[ix].sum(axis=1);null=sums/nt-(y.sum()-sums)/(n-nt);count+=int(np.sum(np.abs(null)>=obs-1e-12))
 return (1+count)/20000,19999,'Monte Carlo group-label permutation'
def signflip(v):
 v=np.asarray(v,float);n=len(v);obs=abs(v.mean());sign=np.asarray(list(itertools.product([-1,1],repeat=n)));null=sign@v/n;return float(np.mean(np.abs(null)>=obs-1e-12))

data={};sample_rows=[];fcov=[]
for ds in json.loads((OUT/'data/processed/datasets.json').read_text()):
 x=pd.read_csv(OUT/'data/processed'/f'{ds}_log_expression.csv.gz',index_col=0,float_precision='round_trip');m=pd.read_csv(OUT/'data/processed'/f'{ds}_metadata.csv');assert x.columns.tolist()==m.sample_id.tolist();ref=truth(m.reference_for_scaling);sd=x.loc[:,ref].std(axis=1,ddof=1);x=x.loc[np.isfinite(sd)&sd.gt(1e-8)];sd=sd.loc[x.index];z=x.sub(x.loc[:,ref].mean(axis=1),axis=0).div(sd,axis=0);sg=core.loc[x.index,'frozen_direction'].map({'up':1,'down':-1});dz=z.mul(sg,axis=0);up=sg.eq(1)
 scores=pd.DataFrame({'Total':dz.mean(axis=0),'Up contribution':dz.loc[up].sum(axis=0)/len(x),'Down contribution':dz.loc[~up].sum(axis=0)/len(x)})
 assert np.max(np.abs(scores.Total-scores['Up contribution']-scores['Down contribution']))<1e-12
 for branch in branches:
  ids=br.loc[br.branch.eq(branch),'human_ensembl'];hit=[g for g in ids if g in dz.index];eligible=len(hit)>=5 and len(hit)/len(ids)>=.5;scores[branch]=dz.loc[hit].mean(axis=0) if eligible else np.nan;fcov.append(dict(dataset=ds,branch=branch,n_frozen=len(ids),n_measured=len(hit),fraction_measured=len(hit)/len(ids),eligible=eligible))
 scores=scores.reset_index(drop=True);sample_rows.append(pd.concat([m,scores.add_prefix('score_')],axis=1));data[ds]=dict(x=x,z=z,m=m,scores=scores);z.to_csv(OUT/'data/processed'/f'{ds}_gene_z.csv.gz',index_label='human_ensembl',compression='gzip')
write(pd.concat(sample_rows,ignore_index=True),'07_sample_scores.csv');fcov=pd.DataFrame(fcov);write(fcov,'08_functional_branch_coverage.csv')
def spec(ds,positive,reference,visit='Acute',key=None,role='Primary'):
 o=data[ds];keep=o['m'].group.isin([positive,reference])&o['m'].visit.eq(visit);ix=np.flatnonzero(keep);m=o['m'].iloc[ix];return dict(key=key or f'{ds}_{positive}_{reference}',dataset=ds,positive=positive,reference=reference,role=role,indices=ix,group=m.group.eq(positive).to_numpy(),Y=o['scores'].iloc[ix].reset_index(drop=True),genes=o['x'].iloc[:,ix].to_numpy().T,units=m.unit_id.to_numpy())
primary_specs=[spec('GSE246622','Severe','Mild'),spec('GSE69606','Severe','Mild')];care=spec('GSE105450','Inpatient','Outpatient',role='Hospitalization sensitivity');specs=primary_specs+[care]
def common(s):return dict(contrast_key=s['key'],dataset=s['dataset'],positive=s['positive'],reference=s['reference'],role=s['role'],n_positive=int(s['group'].sum()),n_reference=int((~s['group']).sum()),n_measured=len(data[s['dataset']]['x']))
rows=[];functions=[];components=[];gene_rows=[];influence=[]
for s in specs:
 c=common(s);r=welch(s['Y'].Total,s['group']);perm,nperm,method=independent_permutation(s['Y'].Total,s['group']);rows.append(dict(**c,**r,resampling_P=perm,n_resamples=nperm,resampling_method=method))
 for b in branches:functions.append(dict(**c,branch=b,**welch(s['Y'][b],s['group'])))
 for b in ['Up contribution','Down contribution']:components.append(dict(**c,component=b,**welch(s['Y'][b],s['group'])))
 eff=s['genes'][s['group']].mean(axis=0)-s['genes'][~s['group']].mean(axis=0)
 for g,e in zip(data[s['dataset']]['x'].index,eff):gene_rows.append(dict(contrast_key=s['key'],dataset=s['dataset'],human_ensembl=g,display_symbol=core.loc[g,'display_symbol'],frozen_direction=core.loc[g,'frozen_direction'],log_expression_effect=float(e)))
 for i,unit in enumerate(s['units']):
  keep=np.arange(len(s['Y']))!=i;r=welch(s['Y'].Total.to_numpy()[keep],s['group'][keep]);influence.append(dict(contrast_key=s['key'],removed_unit=unit,full_effect=rows[-1]['effect'],**r))
effects=pd.DataFrame(rows);effects['primary_Holm_P']=np.nan;effects['resampling_Holm_P']=np.nan;idx=effects.role.eq('Primary');effects.loc[idx,'primary_Holm_P']=padjust(effects.loc[idx,'p_value'],'holm',2);effects.loc[idx,'resampling_Holm_P']=padjust(effects.loc[idx,'resampling_P'],'holm',2);write(effects,'09_total_clinical_effects.csv')
functions=pd.DataFrame(functions);functions['BH_adjusted_P']=np.nan;functions['adjustment_family']=functions.role.map({'Primary':'BH14 strict severity branches','Hospitalization sensitivity':'BH7 hospitalization branches'})
for role,n in [('Primary',14),('Hospitalization sensitivity',7)]:
 ix=functions.role.eq(role);functions.loc[ix,'BH_adjusted_P']=padjust(functions.loc[ix,'p_value'],'BH',n)
functions=functions.merge(fcov[['dataset','branch','n_frozen','n_measured']],on=['dataset','branch'],suffixes=('_total','_branch'),validate='many_to_one');write(functions,'10_functional_clinical_effects.csv')
components=pd.DataFrame(components);components['BH_adjusted_P']=np.nan
for role,n in [('Primary',4),('Hospitalization sensitivity',2)]:
 ix=components.role.eq(role);components.loc[ix,'BH_adjusted_P']=padjust(components.loc[ix,'p_value'],'BH',n)
write(components,'11_directional_contributions.csv');write(pd.DataFrame(gene_rows),'12_clinical_gene_effects.csv');write(pd.DataFrame(influence),'13_patient_deletion_influence.csv')

groups=[];trends=[];grade_pairs=[]
for ds,o in data.items():
 d=pd.concat([o['m'],o['scores'].add_prefix('score_')],axis=1)
 for (visit,group),v in d.groupby(['visit','group'],sort=False):
  y=v.score_Total;se=y.std(ddof=1)/np.sqrt(len(v));q=stats.t.ppf(.975,len(v)-1);groups.append(dict(dataset=ds,visit=visit,group=group,n=len(v),mean=y.mean(),SD=y.std(ddof=1),median=y.median(),CI95_low=y.mean()-q*se,CI95_high=y.mean()+q*se))
 if ds in ['GSE246622','GSE69606']:
  d=d[d.visit.eq('Acute')];rank=d.group.map({'Mild':1,'Moderate':2,'Severe':3});rr=stats.spearmanr(rank,d.score_Total);kw=stats.kruskal(*(d.loc[d.group.eq(g),'score_Total'] for g in ['Mild','Moderate','Severe']));trends.append(dict(dataset=ds,n=len(d),Spearman_rho=float(rr[0]),Spearman_P=float(rr.pvalue),Kruskal_Wallis=float(kw.statistic),Kruskal_P=float(kw.pvalue)))
  for pos,ref in [('Moderate','Mild'),('Severe','Mild'),('Severe','Moderate')]:
   s=spec(ds,pos,ref,role='Secondary grade comparison');grade_pairs.append(dict(**common(s),**welch(s['Y'].Total,s['group'])))
write(pd.DataFrame(groups),'14_group_score_summary.csv');write(pd.DataFrame(trends),'15_RSV_only_grade_patterns.csv');grade=pd.DataFrame(grade_pairs);grade['BH3_within_cohort']=np.nan
for ds in grade.dataset.unique():
 ix=grade.dataset.eq(ds);grade.loc[ix,'BH3_within_cohort']=padjust(grade.loc[ix,'p_value'],'BH',3)
write(grade,'16_secondary_grade_comparisons.csv')

adjusted=[]
for ds in ['GSE246622','GSE105450']:
 for model in ['unadjusted','adjusted']:
  d=pd.read_csv(OUT/'models'/f'{ds}_{model}_design.csv');names=d.columns[1:].tolist();X=d.iloc[:,1:].to_numpy();c=np.zeros(X.shape[1]);c[names.index('high')]=1;lookup=data[ds]['m'].reset_index().set_index('sample_id')['index'];ix=lookup.loc[d.sample_id].to_numpy();y=data[ds]['scores'].Total.iloc[ix].to_numpy();adjusted.append(dict(dataset=ds,model=model,n=len(y),covariates='None' if model=='unadjusted' else ('Age spline (3 df), sex' if ds=='GSE246622' else 'Age, sex, original study stratum'),SE_method='HC3',**ols_hc3(y,X,c)))
adjusted=pd.DataFrame(adjusted);adjusted['adjusted_model_BH2_P']=np.nan;ix=adjusted.model.eq('adjusted');adjusted.loc[ix,'adjusted_model_BH2_P']=padjust(adjusted.loc[ix,'p_value'],'BH',2);write(adjusted,'17_covariate_adjusted_effects.csv')

# Paired recovery stays in the same GSE69606 study family and on the acute scaling reference.
pairs=pd.read_csv(OUT/'tables/03_verified_recovery_pairs.csv');o=data['GSE69606'];lookup=o['m'].reset_index().set_index('sample_id')['index'];i0=lookup.loc[pairs.acute_sample].to_numpy();i1=lookup.loc[pairs.recovery_sample].to_numpy();deltas=o['scores'].iloc[i1].reset_index(drop=True)-o['scores'].iloc[i0].reset_index(drop=True);pr=pd.concat([pairs,deltas.add_prefix('delta_')],axis=1);pr['acute_Total']=o['scores'].Total.iloc[i0].to_numpy();pr['recovery_Total']=o['scores'].Total.iloc[i1].to_numpy();write(pr,'18_paired_recovery_values.csv')
recovery=[]
for metric in ['Total']+branches:
 v=deltas[metric].to_numpy();recovery.append(dict(metric=metric,n_pairs=len(v),contrast='Recovery minus acute',**paired(v),exact_signflip_P=signflip(v)))
recovery=pd.DataFrame(recovery);recovery['branch_BH7_P']=np.nan;recovery['branch_signflip_BH7_P']=np.nan;ix=recovery.metric.ne('Total');recovery.loc[ix,'branch_BH7_P']=padjust(recovery.loc[ix,'p_value'],'BH',7);recovery.loc[ix,'branch_signflip_BH7_P']=padjust(recovery.loc[ix,'exact_signflip_P'],'BH',7);write(recovery,'19_paired_recovery_effects.csv')
rec_strata=[]
for group in ['Moderate','Severe']:
 v=deltas.loc[pairs.group.eq(group),'Total'].to_numpy();rec_strata.append(dict(initial_group=group,n_pairs=len(v),**paired(v),exact_signflip_P=signflip(v)))
write(pd.DataFrame(rec_strata),'20_recovery_initial_grade_strata.csv')

common_genes=set.intersection(*(set(data[ds]['x'].index) for ds in ['GSE246622','GSE69606','GSE105450']));cscores={}
for ds,o in data.items():
 ids=[g for g in o['z'].index if g in common_genes];sg=core.loc[ids,'frozen_direction'].map({'up':1,'down':-1});cscores[ds]=o['z'].loc[ids].mul(sg,axis=0).mean(axis=0).to_numpy()
common_rows=[]
for s in specs:
 ds=s['dataset'];common_rows.append(dict(**common(s),n_common=len(common_genes),n_common_up=sum(core.loc[g,'frozen_direction']=='up' for g in common_genes),n_common_down=sum(core.loc[g,'frozen_direction']=='down' for g in common_genes),full_score_correlation=float(np.corrcoef(data[ds]['scores'].Total,cscores[ds])[0,1]),**welch(cscores[ds][s['indices']],s['group'])))
write(pd.DataFrame(common_rows),'21_common_member_sensitivity.csv');write(core.loc[sorted(common_genes)].reset_index()[['human_ensembl','display_symbol','frozen_direction']],'22_common_measured_members.csv')
s=spec('GSE246622_RMA','Severe','Mild',role='RMA-only sensitivity');rma=dict(**common(s),primary_score_correlation=float(np.corrcoef(data['GSE246622']['scores'].Total,data['GSE246622_RMA']['scores'].Total)[0,1]),**welch(s['Y'].Total,s['group']));write(pd.DataFrame([rma]),'23_RMA_source_sensitivity.csv')

stratum_rows=[]
for stratum in ['Discovery','Validation']:
 s=care;keep=data['GSE105450']['m'].stratum.iloc[s['indices']].eq(stratum).to_numpy();g=s['group'][keep];stratum_rows.append(dict(stratum=stratum,n_positive=int(g.sum()),n_reference=int((~g).sum()),**welch(s['Y'].Total.to_numpy()[keep],g)))
write(pd.DataFrame(stratum_rows),'24_hospitalization_study_strata.csv')
covdist=[];subgroups=[]
for ds in ['GSE246622','GSE105450']:
 o=data[ds];m=o['m'];agecol='age_days' if ds=='GSE246622' else 'age_months';unit='days' if ds=='GSE246622' else 'months'
 for group,v in m.groupby('group',sort=False):
  age=v[agecol];covdist.append(dict(dataset=ds,group=group,n=len(v),age_unit=unit,age_median=age.median(),age_Q1=age.quantile(.25),age_Q3=age.quantile(.75),n_female=int(v.sex.eq('Female').sum()),n_age_missing=int(age.isna().sum()),n_sex_missing=int(v.sex.isna().sum())))
 s=next(v for v in specs if v['dataset']==ds);m=m.iloc[s['indices']];cut=90 if ds=='GSE246622' else 3;agelabel=np.where(m[agecol].lt(cut),'Younger','Older');subsets=[('Age',lab,agelabel==lab) for lab in ['Younger','Older']]+[('Sex',lab,m.sex.eq(lab).to_numpy()) for lab in ['Female','Male']]
 for variable,level,keep in subsets:
  g=s['group'][keep];subgroups.append(dict(dataset=ds,variable=variable,level=level,age_cutoff=f'{cut} {unit}' if variable=='Age' else '',n_positive=int(g.sum()),n_reference=int((~g).sum()),**welch(s['Y'].Total.to_numpy()[keep],g)))
sub=pd.DataFrame(subgroups);sub['BH4_within_cohort']=np.nan
for ds in sub.dataset.unique():
 ix=sub.dataset.eq(ds);sub.loc[ix,'BH4_within_cohort']=padjust(sub.loc[ix,'p_value'],'BH',4)
write(pd.DataFrame(covdist),'25_clinical_covariate_summary.csv');write(sub,'26_age_sex_subgroup_effects.csv')

# Gene-level infection/severity map: jointly adjusted, with shared-Mild sampling preserved.
rng=np.random.default_rng(20261120)
_wb=primary_specs[0]
independent_permutation(_wb['Y'].Total,_wb['group'])

d=pd.read_csv(OUT/'models/GSE246622_gene_comparison_design.csv');X=d.iloc[:,1:].to_numpy();names=d.columns[1:].tolist();o=data['GSE246622'];lookup=o['m'].reset_index().set_index('sample_id')['index'];ix=lookup.loc[d.sample_id].to_numpy();Y=o['x'].iloc[:,ix].to_numpy().T;cI=np.zeros(X.shape[1]);cI[names.index('groupMild')]=1;cS=np.zeros(X.shape[1]);cS[names.index('groupSevere')]=1;cS[names.index('groupMild')]=-1;C=np.vstack([cI,cS]);coef=C@np.linalg.pinv(X)@Y;rho=float(stats.spearmanr(coef[0],coef[1])[0])
gene_map=pd.DataFrame({'human_ensembl':o['x'].index,'display_symbol':core.loc[o['x'].index,'display_symbol'].to_numpy(),'frozen_direction':core.loc[o['x'].index,'frozen_direction'].to_numpy(),'Mild_minus_Healthy_adjusted_log_effect':coef[0],'Severe_minus_Mild_adjusted_log_effect':coef[1]});write(gene_map,'27_infection_severity_gene_map.csv')
groups=o['m'].group.to_numpy()[ix];indices=[np.flatnonzero(groups==g) for g in ['Healthy','Mild','Moderate','Severe']];boot=[]
for k in range(1000):
 sample=np.concatenate([rng.choice(v,len(v),replace=True) for v in indices]);w=np.bincount(sample,minlength=len(X));xwx=X.T@(X*w[:,None])
 try:W=C@np.linalg.solve(xwx,X.T);bb=(W*w[None,:])@Y;rr=float(stats.spearmanr(bb[0],bb[1])[0])
 except np.linalg.LinAlgError:rr=np.nan
 boot.append(dict(draw=k+1,Spearman_rho=rr))
boot=pd.DataFrame(boot);write(boot,'28_patient_bootstrap_gene_map.csv');valid=boot.Spearman_rho.dropna();ci=np.quantile(valid,[.025,.975]);print('Gene map bootstrap done',len(valid),flush=True)
mild=indices[1];healthy=indices[0];severe=indices[3];covcols=[0]+[i for i,n in enumerate(names) if n.startswith('ns(') or n.startswith('sex')];rows=[]
def disjoint_effect(refids,positiveids):
 ids=np.r_[refids,positiveids];A=np.column_stack([np.ones(len(ids)),np.r_[np.zeros(len(refids)),np.ones(len(positiveids))],X[ids][:,covcols[1:]]]);return (np.linalg.pinv(A)@Y[ids])[1]
for k in range(200):
 shuffled=rng.permutation(mild);a,b=np.array_split(shuffled,2);r1=float(stats.spearmanr(disjoint_effect(healthy,a),disjoint_effect(b,severe))[0]);r2=float(stats.spearmanr(disjoint_effect(healthy,b),disjoint_effect(a,severe))[0]);rows.append(dict(split=k+1,rho_first_half_infection=r1,rho_second_half_infection=r2,mean_swapped_rho=(r1+r2)/2))
split=pd.DataFrame(rows);write(split,'29_disjoint_Mild_split_sensitivity.csv');relation=dict(n_genes=len(Y.T),Spearman_rho=rho,patient_bootstrap_CI95_low=float(ci[0]),patient_bootstrap_CI95_high=float(ci[1]),bootstrap_draws=1000,valid_draws=len(valid),correlated_gene_P_not_computed=True,shared_Mild_samples_resampled_jointly=True,disjoint_splits=200,disjoint_split_median_rho=float(split.mean_swapped_rho.median()),disjoint_split_min_rho=float(split.mean_swapped_rho.min()),disjoint_split_max_rho=float(split.mean_swapped_rho.max()),covariates='Natural cubic age spline3df and sex;fixed model basis');save(OUT/'gene_relationship_summary.json',relation)
summary=dict(status='ANALYZED',frozen_members=len(core),study_families=3,primary_strict_tests=2,primary_Holm_supported=int((effects.primary_Holm_P<.05).sum()),primary_resampling_Holm_supported=int((effects.resampling_Holm_P<.05).sum()),primary_effect_signs={r.dataset:float(r.effect) for _,r in effects.iterrows()},n_common_genes=len(common_genes),recovery_pairs=len(pairs),recovery_total=recovery[recovery.metric.eq('Total')].replace({np.nan:None}).to_dict('records')[0],strict_functional_BH_supported=int(((functions.role=='Primary')&(functions.BH_adjusted_P<.05)).sum()),gene_relationship=relation,legacy_70_scores_used=False,full_single_cell_started=False)
save(OUT/'analysis_summary.json',summary);print(effects.to_string(index=False));print(adjusted.to_string(index=False));print(recovery.to_string(index=False));print(json.dumps(summary,indent=2))

afrows=[]

for ds in ['GSE246622','GSE105450']:
 d=pd.read_csv(OUT/'models'/f'{ds}_adjusted_design.csv');names=d.columns[1:].tolist();X=d.iloc[:,1:];c=np.zeros(X.shape[1]);c[names.index('high')]=1
 o=data[ds];lookup=o['m'].reset_index().set_index('sample_id')['index'];ix=lookup.loc[d.sample_id].to_numpy()
 for b in branches:
  afrows.append(dict(dataset=ds,branch=b,n=len(d),**ols_hc3(o['scores'][b].iloc[ix],X,c)))
af=pd.DataFrame(afrows);af['BH14_adjusted_branch_sensitivity_P']=padjust(af.p_value,'BH',14);write(af,'30_covariate_adjusted_branch_sensitivity.csv')
o=data['GSE246622'];g=o['m'].group
ar=[]
for condition in ('Mild','Moderate','Severe'):
 use=g.isin([condition,'Healthy']);r=welch(o['scores'].loc[use,'Total'],g[use].eq(condition))
 ar.append(dict(contrast=condition+' minus Healthy',**r))
write(pd.DataFrame(ar),'31_acute_vs_healthy.csv')
