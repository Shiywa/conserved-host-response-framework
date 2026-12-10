from pathlib import Path
import hashlib,itertools,json,math,os,re
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import expit

OUT=Path(__file__).resolve().parents[1]
OLD=OUT.parent/'clinical'

sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
cfg=json.loads((OUT/'parameters/exploration_plan_v1.json').read_text());receipt=json.loads((OUT/'parameters/declaration_receipt.json').read_text())
assert sha(OUT/'parameters/exploration_plan_v1.json')==receipt['plan_sha256']
for f in cfg['inputs']:assert sha(OUT.parent / f['path'])==f['sha256'],f['path']
am=json.loads((OUT/'parameters/primary_assembly_panel_annotation_amendment.json').read_text());assert am['declared_before_any_new_scores_or_tests'] and am['parent_plan_sha256']==receipt['plan_sha256']
def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    if isinstance(x,np.generic):return clean(x.item())
    if isinstance(x,float) and not math.isfinite(x):return None
    return x
def dump(p,x):p.write_text(json.dumps(clean(x),ensure_ascii=False,indent=2,allow_nan=False)+'\n')
def write(d,f):pd.DataFrame(d).to_csv(OUT/'tables'/f,index=False)
def adjust(p,method='holm',n=None):
    p=np.asarray(p,float);ok=np.flatnonzero(np.isfinite(p));out=np.full(len(p),np.nan);n=max(n or len(ok),len(ok))
    if not len(ok):return out
    ids=ok[np.argsort(p[ok],kind='stable')];r=np.arange(1,len(ids)+1)
    v=np.maximum.accumulate((n-r+1)*p[ids]) if method=='holm' else np.minimum.accumulate((p[ids]*n/r)[::-1])[::-1]
    out[ids]=np.minimum(v,1);return out
def welch(y,g):
    y=np.asarray(y,float);g=np.asarray(g,bool);a=y[g];b=y[~g];v1=a.var(ddof=1)/len(a);v0=b.var(ddof=1)/len(b);se=np.sqrt(v1+v0);eff=a.mean()-b.mean();df=(v1+v0)**2/(v1*v1/(len(a)-1)+v0*v0/(len(b)-1));q=stats.t.ppf(.975,df)
    return dict(effect=eff,se=se,df=df,CI95_low=eff-q*se,CI95_high=eff+q*se,p_value=2*stats.t.sf(abs(eff/se),df))
def hc3(y,X,names,min_df=10):
    y=np.asarray(y,float);X=np.asarray(X,float);j=names.index('high');n=len(y);rank=np.linalg.matrix_rank(X) if np.isfinite(X).all() else 0;df=n-X.shape[1]
    basic=dict(n=n,n_positive=int(X[:,j].sum()),n_reference=int(n-X[:,j].sum()),n_parameters=X.shape[1],rank=rank,df=df)
    if not np.isfinite(y).all() or not np.isfinite(X).all() or rank<X.shape[1] or df<min_df or min(basic['n_positive'],basic['n_reference'])<5:
        return dict(**basic,status='UNAVAILABLE',reason='Incomplete score,rank,group-size,or residual-df gate',effect=np.nan,se=np.nan,CI95_low=np.nan,CI95_high=np.nan,p_value=np.nan,partial_R2=np.nan)
    pinv=np.linalg.pinv(X);beta=pinv@y;res=y-X@beta;hat=np.einsum('ij,ji->i',X,pinv);w=pinv[j];se=np.sqrt(np.sum((w*res/(1-hat))**2));eff=beta[j];q=stats.t.ppf(.975,df);red=np.delete(X,j,axis=1);rred=y-red@(np.linalg.pinv(red)@y);ssered=np.sum(rred*rred)
    return dict(**basic,status='OK',reason='',effect=eff,se=se,CI95_low=eff-q*se,CI95_high=eff+q*se,p_value=2*stats.t.sf(abs(eff/se),df),partial_R2=max(0.,1-np.sum(res*res)/ssered),max_leverage=hat.max())
def fit_export(ds,target,model,y,X,names,sample_ids,role):
    rec=dict(dataset=ds,target=target,model=model,role=role,**hc3(y,X,names))
    tag=re.sub(r'[^A-Za-z0-9_]+','_',f'{ds}_{target}_{model}')
    f=OUT/'models'/f'{tag}.csv';z=pd.DataFrame(X,columns=names);z.insert(0,'sample_id',sample_ids);z['outcome_score']=y;z.to_csv(f,index=False);rec['design_file']=str(f.relative_to(OUT));return rec
truth=lambda x:pd.Series(x).astype(str).str.lower().eq('true').to_numpy()
members=pd.read_csv(OUT/'parameters/resolved_score_members.csv');sets={n:d.human_ensembl.tolist() for n,d in members.groupby('set_name',sort=False)}
nominal=json.loads((OUT/'parameters/nominal_set_sizes.json').read_text());core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv').set_index('human_ensembl');coverage=pd.read_csv(OUT/'tables/02_comparator_coverage.csv')
data={};score_rows=[];elig_rows=[];checks=[]
old_scores=pd.read_csv(OLD/'tables/07_sample_scores.csv').set_index(['dataset','sample_id'])
for ds in ['GSE246622','GSE69606','GSE105450','GSE246622_RMA']:
    x=pd.read_csv(OUT/'data/processed'/f'{ds}_target_log_expression.csv.gz',index_col=0,float_precision='round_trip');m=pd.read_csv(OUT/'data/processed'/f'{ds}_metadata.csv');assert x.columns.tolist()==m.sample_id.tolist();ref=truth(m.reference_for_scaling);sd=x.loc[:,ref].std(axis=1,ddof=1);x=x.loc[sd.gt(1e-8)&np.isfinite(sd)];z=x.sub(x.loc[:,ref].mean(axis=1),axis=0).div(x.loc[:,ref].std(axis=1,ddof=1),axis=0);scores=pd.DataFrame(index=m.sample_id)
    for name,ids in sets.items():
        hit=[g for g in ids if g in z.index];nn=nominal[name]
        if name.startswith('MCP'):eligible=len(hit)>=3 and len(hit)/nn>=.5
        elif name=='Zhang10':eligible=len(hit)>=7
        elif name=='ZhangSeverityPair':eligible=len(hit)==2
        elif name=='IFNUnion':eligible=len(hit)/nn>=.7
        elif name=='CRRM388':eligible=len(hit)/nn>=.7
        else:eligible=len(hit)>=5 and len(hit)/nn>=.5
        if eligible:
            if name.startswith('MCP'):scores[name]=x.loc[hit].mean(axis=0)
            elif name=='CRRM388':scores[name]=z.loc[hit].mul(core.loc[hit,'frozen_direction'].map({'up':1,'down':-1}),axis=0).mean(axis=0)
            else:scores[name]=z.loc[hit].mean(axis=0)
        else:scores[name]=np.nan
        elig_rows.append(dict(dataset=ds,set_name=name,n_nominal=nn,n_measured=len(hit),eligible=eligible,algorithm='Native mean log-expression disjoint marker proxy' if name.startswith('MCP') else 'Equal-weight mean gene-z;388signed'))
    for new,old in [('CRRM388','Total'),('CRRM25','Neutrophil degranulation')]:
        delta=np.max(np.abs(scores[new].to_numpy()-old_scores.loc[(ds,m.sample_id.tolist()),'score_'+old].to_numpy()));assert delta<1e-12,(ds,new,delta);checks.append(dict(dataset=ds,metric=new,max_abs_difference=delta))
    z.to_csv(OUT/'data/processed'/f'{ds}_target_gene_z.csv.gz');score_rows.append(pd.concat([m.reset_index(drop=True),scores.reset_index(drop=True).add_prefix('score_')],axis=1));data[ds]=dict(x=x,z=z,m=m,scores=scores,ref=ref)
write(pd.concat(score_rows,ignore_index=True),'05_exploratory_sample_scores.csv');write(elig_rows,'06_score_eligibility.csv');dump(OUT/'logs/frozen_score_reconstruction.json',dict(status='PASS',comparisons=checks))
dump(OUT/'parameters/execution_receipt.json',dict(plan_sha256=receipt['plan_sha256'],amendment_sha256=sha(OUT/'parameters/primary_assembly_panel_annotation_amendment.json'),resolved_members_sha256=sha(OUT/'parameters/resolved_score_members.csv'),prior_scientific_results_unchanged=True))

contexts={}
for ds,o in data.items():
    if ds=='GSE69606':
        m=o['m'];m=m[m.visit.eq('Acute')&m.group.isin(['Mild','Severe'])].copy();ids=m.sample_id.tolist();X=np.c_[np.ones(len(m)),m.group.eq('Severe').astype(float)];names=['Intercept','high'];role='Strict severity'
    else:
        source='GSE246622' if ds=='GSE246622_RMA' else ds;d=pd.read_csv(OLD/'models'/f'{source}_adjusted_design.csv');ids=d.sample_id.tolist();m=o['m'].set_index('sample_id').loc[ids].reset_index();X=d.iloc[:,1:].to_numpy();names=d.columns[1:].tolist();role='Hospitalization sensitivity' if ds=='GSE105450' else ('Same-family RMA sensitivity' if ds.endswith('RMA') else 'Strict severity')
    Y=o['scores'].loc[ids].copy();contexts[ds]=dict(meta=m,ids=ids,X=X,names=names,Y=Y,high=X[:,names.index('high')].astype(bool),role=role)

models=[];abl=[];direct=[];influence=[];patient_influence=[];gene_rows=[];correlations=[];recovery_rows=[]
for ds,c in contexts.items():
    Y=c['Y'];base=c['X'];bn=c['names'];role=c['role'];g=c['high']
    for target in ['CRRM25','CRRM24','CRRMDisjoint']:
        if np.isfinite(Y[target]).all():abl.append(dict(dataset=ds,target=target,role=role,n_positive=int(g.sum()),n_reference=int((~g).sum()),n_measured=int(next(r['n_measured'] for r in elig_rows if r['dataset']==ds and r['set_name']==target)),**welch(Y[target],g)))
    nested=[('Clinical',[]),('Clinical+Zhang10',['Zhang10']),('Clinical+IFNUnion',['IFNUnion']),('Clinical+Zhang10+IFNUnion',['Zhang10','IFNUnion'])]
    for model,extra in nested:
        X=np.c_[base,Y[extra].to_numpy()] if extra else base;names=bn+extra;models.append(fit_export(ds,'CRRM24',model,Y.CRRM24.to_numpy(),X,names,c['ids'],role))
    X=np.c_[base,Y[['Zhang10','IFNUnion']].to_numpy()];names=bn+['Zhang10','IFNUnion']
    for target in ['CRRMDisjoint','CRRM388']:models.append(fit_export(ds,target,'Clinical+Zhang10+IFNUnion',Y[target].to_numpy(),X,names,c['ids'],role))
    models.append(fit_export(ds,'CRRM24','Clinical+ZhangSeverityPair+IFNUnion',Y.CRRM24.to_numpy(),np.c_[base,Y[['ZhangSeverityPair','IFNUnion']].to_numpy()],bn+['ZhangSeverityPair','IFNUnion'],c['ids'],role))
    direct.append(fit_export(ds,'CRRM24minusIFNUnion','Clinical',Y.CRRM24.to_numpy()-Y.IFNUnion.to_numpy(),base,bn,c['ids'],role))
    hit=[i for i in sets['CRRM24'] if i in data[ds]['z'].index];Z=data[ds]['z'].loc[hit,c['ids']];summed=Z.sum(axis=0).to_numpy()
    for gene in hit:
        yy=(summed-Z.loc[gene].to_numpy())/(len(hit)-1)
        for label,XX,nn in [('Clinical',base,bn),('Conditional',X,names)]:influence.append(dict(dataset=ds,omitted_gene=gene,omitted_symbol=core.loc[gene,'display_symbol'],model=label,n_remaining=len(hit)-1,**hc3(yy,XX,nn)))
    for i,sid in enumerate(c['ids']):
        keep=np.arange(len(Y))!=i;patient_influence.append(dict(dataset=ds,omitted_sample=sid,**hc3(Y.CRRM24.to_numpy()[keep],X[keep],names)))
    if role=='Strict severity':
        for gene in sets['CRRM25']:
            if gene in data[ds]['z'].index:
                y=data[ds]['z'].loc[gene,c['ids']].to_numpy();r=hc3(y,base,bn);cc=hc3(y,X,names);rec=dict(dataset=ds,human_ensembl=gene,display_symbol=core.loc[gene,'display_symbol'],measured=True,**r,conditional_coefficient=cc['effect'],CRRM24_conditional_contribution=cc['effect']/len(hit) if gene in hit else np.nan)
            else:rec=dict(dataset=ds,human_ensembl=gene,display_symbol=core.loc[gene,'display_symbol'],measured=False,p_value=np.nan)
            gene_rows.append(rec)
    # Descriptive correlations use identical strict/care samples. No gene-independent P values.
    for left,right in itertools.combinations(['CRRM24','Zhang10','IFNUnion','MCPNeutrophils','MCPMonocytic'],2):
        correlations.append(dict(dataset=ds,left=left,right=right,n=len(Y),Pearson_r=float(Y[left].corr(Y[right])),Spearman_rho=float(Y[left].corr(Y[right],method='spearman'))))

models=pd.DataFrame(models);models['strict_Holm2_P']=np.nan
for target,model in [('CRRM24','Clinical+Zhang10+IFNUnion'),('CRRMDisjoint','Clinical+Zhang10+IFNUnion'),('CRRM388','Clinical+Zhang10+IFNUnion'),('CRRM24','Clinical+ZhangSeverityPair+IFNUnion')]:
    ix=models.role.eq('Strict severity')&models.target.eq(target)&models.model.eq(model);assert ix.sum()==2;models.loc[ix,'strict_Holm2_P']=adjust(models.loc[ix,'p_value'],n=2)
write(models,'08_conditional_clinical_models.csv')
abl=pd.DataFrame(abl);abl['ablation_Holm2_P']=np.nan
ix=abl.role.eq('Strict severity')&abl.target.eq('CRRM24');abl.loc[ix,'ablation_Holm2_P']=adjust(abl.loc[ix,'p_value'],n=2);write(abl,'07_LCN2_ablation_effects.csv')
direct=pd.DataFrame(direct);direct['strict_Holm2_P']=np.nan;ix=direct.role.eq('Strict severity');direct.loc[ix,'strict_Holm2_P']=adjust(direct.loc[ix,'p_value'],n=2);write(direct,'09_direct_branch_difference.csv')
write(influence,'10_every_gene_omission_influence.csv');write(patient_influence,'11_every_patient_omission_influence.csv')
gene_rows=pd.DataFrame(gene_rows);gene_rows['BH50_P']=adjust(gene_rows.p_value,'BH',n=2*len(sets['CRRM25']));write(gene_rows,'12_all25_member_clinical_effects.csv');write(correlations,'13_score_correlations.csv')

# Paired recovery: one new, declared LCN2-ablation test; the other score changes provide context.
pairs=pd.read_csv(OLD/'tables/03_verified_recovery_pairs.csv');s=data['GSE69606']['scores'];signs=np.asarray(list(itertools.product([-1,1],repeat=15)))
for metric in ['CRRM25','CRRM24','CRRMDisjoint','Zhang10','IFNUnion']:
    v=s.loc[pairs.recovery_sample,metric].to_numpy()-s.loc[pairs.acute_sample,metric].to_numpy();n=len(v);eff=v.mean();se=v.std(ddof=1)/np.sqrt(n);q=stats.t.ppf(.975,n-1)
    rec=dict(metric=metric,n_pairs=n,effect=eff,se=se,CI95_low=eff-q*se,CI95_high=eff+q*se,role='New planned ablation recovery test' if metric=='CRRM24' else 'Descriptive comparison of paired changes')
    if metric=='CRRM24':rec.update(p_value=2*stats.t.sf(abs(eff/se),n-1),exact_signflip_P=np.mean(np.abs(signs@v/n)>=abs(eff)-1e-12))
    recovery_rows.append(rec)
write(recovery_rows,'14_paired_recovery_ablation.csv')

# Author-measured composition; retain original categorical labels and match exact sample IDs.
freq=pd.read_csv(OUT/'tables/03_author_CyTOF_cluster_frequencies.csv').set_index('sample_id');traits=pd.read_csv(OUT/'tables/04_author_clinical_traits.csv').set_index('Aros.code');meta=data['GSE246622']['m'].set_index('sample_id')
assert not freq.index.duplicated().any();matched=freq.loc[freq.index.intersection(meta.index)].copy();assert len(matched)>0
ledger=pd.DataFrame(index=freq.index);ledger['matched_frozen_transcriptome']=ledger.index.isin(meta.index);ledger['frozen_group']=meta.group.reindex(ledger.index);ledger['targeted_complete']=freq[['113','114','221']].notna().all(axis=1);ledger['all256_complete']=freq[[str(i) for i in range(1,257)]].notna().all(axis=1);ledger['SUBJECT.VISIT']=freq['SUBJECT.VISIT'];write(ledger.reset_index(),'15_measured_composition_alignment.csv')
ids=meta.index.intersection(traits.index);age_diff=(meta.loc[ids,'age_days']-traits.loc[ids,'Age_days']).abs();sex_code=meta.loc[ids,'sex'].map({'Female':0,'Male':1});sex_agree=(sex_code==traits.loc[ids,'Sex']);assert age_diff.max()==0 and sex_agree.all()
composition=[];coord=matched.dropna(subset=['113','114','221']).copy();coord['Neutrophil_progenitor_fraction']=coord['113']+coord['114'];coord['Monocyte_progenitor_fraction']=coord['221'];assert coord[['Neutrophil_progenitor_fraction','Monocyte_progenitor_fraction']].ge(0).all().all() and coord[['Neutrophil_progenitor_fraction','Monocyte_progenitor_fraction']].le(1).all().all()
coords={};coords['Measured_myeloid']=pd.DataFrame({'asin_sqrt_neutrophil_progenitor':np.arcsin(np.sqrt(coord.Neutrophil_progenitor_fraction)),'asin_sqrt_monocyte_progenitor':np.arcsin(np.sqrt(coord.Monocyte_progenitor_fraction))},index=coord.index)
complete=matched[[str(i) for i in range(1,257)]].dropna();assert len(complete)>=4;A=complete.to_numpy();assert np.isfinite(A).all() and (A>=0).all();A=A/A.sum(axis=1)[:,None];clr=np.log(A+1e-6);clr-=clr.mean(axis=1)[:,None];center=clr.mean(axis=0);u,sv,vt=np.linalg.svd(clr-center,full_matrices=False);pc=(clr-center)@vt[:3].T;coords['Measured_CLR3']=pd.DataFrame(pc,index=complete.index,columns=['CLR_PC1','CLR_PC2','CLR_PC3']);pca=dict(n=42,clusters=256,pseudocount=1e-6,components=3,explained_fraction=(sv[:3]**2/(sv**2).sum()).tolist(),clinical_labels_used=False)
write(pd.concat([coord[['Neutrophil_progenitor_fraction','Monocyte_progenitor_fraction']],coords['Measured_CLR3']],axis=1).reset_index(),'16_measured_composition_covariates.csv');dump(OUT/'logs/composition_source_checks.json',dict(status='PASS',exact_matches=60,complete_targeted_matches=len(coord),complete_all256=42,age_sex_crosschecks=len(ids),age_max_abs_difference=age_diff.max(),sex_all_agree=sex_agree.all(),PCA=pca,raw_FCS_analyzed=False))
c=contexts['GSE246622'];Y=c['Y'];X=np.c_[c['X'],Y[['Zhang10','IFNUnion']].to_numpy()];names=c['names']+['Zhang10','IFNUnion']
for typ,C in coords.items():
    keep=np.asarray([sid in C.index for sid in c['ids']]);sid=np.asarray(c['ids'])[keep].tolist();xx=X[keep];yy=Y.CRRM24.to_numpy()[keep];cc=C.loc[sid].to_numpy()
    for model,A,nn in [('Same_cases_before_composition',xx,names),('Same_cases_after_composition',np.c_[xx,cc],names+C.columns.tolist())]:composition.append(fit_export('GSE246622','CRRM24',typ+'__'+model,yy,A,nn,sid,'Measured composition sensitivity'))
composition=pd.DataFrame(composition);composition['composition_Holm2_P']=np.nan;ix=composition.model.str.contains('after_composition');composition.loc[ix,'composition_Holm2_P']=adjust(composition.loc[ix,'p_value'],n=2);write(composition,'17_measured_composition_models.csv')

proxies=[]
for ds,c in contexts.items():
    Y=c['Y'];extra=['Zhang10','IFNUnion','MCPNeutrophils','MCPMonocytic'];proxies.append(fit_export(ds,'CRRM24','Clinical+Zhang10+IFNUnion+MCP2',Y.CRRM24.to_numpy(),np.c_[c['X'],Y[extra].to_numpy()],c['names']+extra,c['ids'],c['role']))
proxies=pd.DataFrame(proxies);proxies['strict_Holm2_P']=np.nan;ix=proxies.role.eq('Strict severity');proxies.loc[ix,'strict_Holm2_P']=adjust(proxies.loc[ix,'p_value'],n=2);write(proxies,'18_disjoint_expression_proxy_models.csv')

# Fixed ridge-logistic leave-one-unit-out comparisons. Recompute gene reference scaling
# excluding the held-out profile, then fit model-variable standardization on training only.
def ridge_logistic(X,y,penalty=1.):
    pen=np.ones(X.shape[1])*penalty;pen[0]=0;beta=np.zeros(X.shape[1]);beta[0]=math.log(y.mean()/(1-y.mean()))
    def value(b):eta=X@b;return np.sum(np.logaddexp(0,eta)-y*eta)+.5*np.sum(pen*b*b)
    for k in range(100):
        eta=X@beta;p=expit(eta);grad=X.T@(p-y)+pen*beta
        if np.max(np.abs(grad))<1e-8:return beta,k+1,np.max(np.abs(grad))
        H=X.T@(X*(p*(1-p))[:,None])+np.diag(pen);step=np.linalg.solve(H,grad);rate=1.;old=value(beta)
        while value(beta-rate*step)>old-1e-4*rate*(grad@step) and rate>1e-8:rate*=.5
        beta-=rate*step
    assert np.max(np.abs(grad))<1e-6,('Ridge convergence',np.max(np.abs(grad)))
    return beta,100,np.max(np.abs(grad))
oof=[];perf=[]
for ds,c in contexts.items():
    o=data[ds];x=o['x'];lookup={s:i for i,s in enumerate(x.columns)};casecols=np.asarray([lookup[s] for s in c['ids']]);raw=x.to_numpy();refcols=np.flatnonzero(o['ref']);yp=c['high'].astype(float);clinical=np.delete(c['X'],c['names'].index('high'),axis=1);preds={n:[] for n in ['Baseline','Augmented']}
    geneix={n:np.asarray([x.index.get_loc(g) for g in sets[n] if g in x.index]) for n in ['CRRM24','Zhang10','IFNUnion']}
    for i,sid in enumerate(c['ids']):
        train=np.arange(len(yp))!=i;rr=refcols[refcols!=casecols[i]];mu=raw[:,rr].mean(axis=1);sd=raw[:,rr].std(axis=1,ddof=1);assert (sd[np.unique(np.concatenate(list(geneix.values())))]>1e-8).all();zz=(raw[:,casecols]-mu[:,None])/sd[:,None];sc={n:zz[ix].mean(axis=0) for n,ix in geneix.items()};basic=np.c_[clinical,sc['Zhang10'],sc['IFNUnion']]
        for label,A in [('Baseline',basic),('Augmented',np.c_[basic,sc['CRRM24']])]:
            aa=A.copy();means=aa[train,1:].mean(axis=0);sds=aa[train,1:].std(axis=0,ddof=1);sds[sds<1e-12]=1;aa[:,1:]=(aa[:,1:]-means)/sds;beta,nit,grad=ridge_logistic(aa[train],yp[train]);prob=float(expit(aa[i]@beta));preds[label].append(prob);oof.append(dict(dataset=ds,role=c['role'],sample_id=sid,high=int(yp[i]),model=label,held_out_probability=prob,training_n=int(train.sum()),reference_n=len(rr),lambda_fixed=1,iterations=nit,max_gradient=grad,gene_reference_excludes_test=True,model_scaling_fitted_on_training=True))
    metric={}
    for label,p in preds.items():
        p=np.asarray(p);metric[label+'_logloss']=float(-np.mean(yp*np.log(np.clip(p,1e-12,1))+(1-yp)*np.log(np.clip(1-p,1e-12,1))));metric[label+'_Brier']=float(np.mean((p-yp)**2));r=stats.rankdata(p);metric[label+'_AUC']=float((r[yp==1].sum()-yp.sum()*(yp.sum()+1)/2)/(yp.sum()*(len(yp)-yp.sum())))
    perf.append(dict(dataset=ds,role=c['role'],n=len(yp),**metric,logloss_improvement=metric['Baseline_logloss']-metric['Augmented_logloss'],Brier_improvement=metric['Baseline_Brier']-metric['Augmented_Brier'],AUC_difference=metric['Augmented_AUC']-metric['Baseline_AUC'],formal_performance_P_or_CI_computed=False));print('OOF complete',ds,flush=True)
write(oof,'19_leave_one_unit_out_predictions.csv');write(perf,'20_descriptive_out_of_fold_comparison.csv')

focal=models[(models.target=='CRRM24')&(models.model=='Clinical+Zhang10+IFNUnion')];gdf=pd.DataFrame(influence);summary=dict(status='ANALYZED',exploratory=True,original_CRRM388_unchanged=True,original_scores_unchanged=True,norm_blocks=4,study_families=3,LCN2_ablation=abl[abl.target.eq('CRRM24')].to_dict('records'),focal_conditional=focal.to_dict('records'),measured_composition=composition.to_dict('records'),proxy_composition=proxies.to_dict('records'),out_of_fold=perf,recovery_ablation=next(r for r in recovery_rows if r['metric']=='CRRM24'),nominal_sizes=nominal,actual_myeloid_complete_strict_n=int(composition.iloc[0]['n']),gene_omission_ranges=gdf.groupby(['dataset','model']).effect.agg(['min','max']).reset_index().to_dict('records'),no_new_selected_gene_set=True,no_full_single_cell_analysis=True)
dump(OUT/'analysis_summary.json',summary)
print('FOCAL CONDITIONAL\n',focal[['dataset','effect','CI95_low','CI95_high','p_value','strict_Holm2_P','partial_R2']].to_string(index=False))
print('MEASURED COMPOSITION\n',composition[['model','n','effect','CI95_low','CI95_high','p_value','composition_Holm2_P']].to_string(index=False))
print('OOF\n',pd.DataFrame(perf).to_string(index=False))
