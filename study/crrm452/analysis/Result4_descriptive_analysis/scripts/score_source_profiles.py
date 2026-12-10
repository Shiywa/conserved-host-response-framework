from pathlib import Path
from datetime import datetime,timezone
from itertools import combinations
from math import comb
import hashlib,json
import numpy as np,pandas as pd
from scipy import stats

OUT=Path(__file__).resolve().parents[1]
plan=json.loads((OUT/'parameters/analysis_plan_v1.json').read_text());receipt=json.loads((OUT/'parameters/declaration_receipt.json').read_text())
assert receipt['analysis_plan_sha256']==hashlib.sha256((OUT/'parameters/analysis_plan_v1.json').read_bytes()).hexdigest()
assert json.loads((OUT/'audit/expression_extraction_receipt.json').read_text())['status']=='PASS'
meta=pd.read_csv(OUT/'data/profile_metadata.csv');core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv');sets=json.loads((OUT/'parameters/score_gene_sets.json').read_text());branches=pd.read_csv(OUT/'parameters/frozen_functional_branches.csv').branch.drop_duplicates().tolist()
sign=np.where(core.frozen_direction=='up',1.,-1.);geneid=core.human_ensembl.to_numpy();score_frames=[];measurement=[];references=[]
for label in sorted(meta.source_label.unique()):
    with np.load(OUT/'data'/('native_profiles_'+label+'.npz'),allow_pickle=False) as z:
        gp=meta.set_index('profile_id').loc[z['profile_ids']].reset_index();x=z['mean_log_expression'];measured=z['common_measured'];depth=z['mean_log_host_depth']
        for study,ix in gp.groupby('study_id',sort=False).groups.items():
            ix=np.array(list(ix));gg=gp.loc[ix].copy();xx=x[ix];eligible=(gg.view=='canonical')&(gg.cells>=30)
            if label in ['Berg_ALI','CD1c_DC','Infant_PBMC']:eligible&=gg.unit_resolved
            elif (eligible&gg.unit_resolved).any():eligible&=gg.unit_resolved
            if label=='Infant_PBMC':eligible&=gg.infection_status.isin(['Healthy','Mild RSV','Moderate RSV','Severe RSV'])
            rr=gg.loc[eligible];weights=1./rr.groupby('analysis_unit').analysis_unit.transform('size').to_numpy() if len(rr) else np.array([])
            if len(rr)>=2:
                weights/=weights.sum();ref=xx[eligible.to_numpy()];ref0=np.nan_to_num(ref,nan=0.);mu=np.sum(weights[:,None]*ref0,axis=0);sd=np.sqrt(np.sum(weights[:,None]*(ref0-mu)**2,axis=0));variable=measured&np.isfinite(sd)&(sd>1e-8)
            else:mu=np.zeros(len(core));sd=np.zeros(len(core));variable=np.zeros(len(core),dtype=bool)
            zz=np.full_like(xx,np.nan);zz[:,variable]=(xx[:,variable]-mu[variable])/sd[variable];signed=zz*sign
            for j,g in enumerate(geneid):references.append(dict(source_label=label,study_id=study,human_ensembl=g,display_symbol=core.iloc[j].display_symbol,measured=bool(measured[j]),reference_variable=bool(variable[j]),reference_mean=mu[j],reference_SD=sd[j],reference_profiles=len(rr),reference_units=rr.analysis_unit.nunique()))
            for target,genes in sets.items():
                mask=np.isin(geneid,genes)&variable;n=int(mask.sum());nominal=len(genes)
                if target=='CRRM388':eligible_target=n>=np.ceil(.7*len(core)) and int((mask&(sign>0)).sum())>=.5*sum(sign>0) and int((mask&(sign<0)).sum())>=.5*sum(sign<0)
                else:eligible_target=n>=max(5,np.ceil(.5*nominal))
                gg[target]=np.mean(signed[:,mask],axis=1) if eligible_target else np.nan
                measurement.append(dict(source_label=label,study_id=study,score=target,nominal_members=nominal,measured_members=int((np.isin(geneid,genes)&measured).sum()),scored_variable_members=n,eligible=bool(eligible_target),reference_profiles=len(rr),reference_units=rr.analysis_unit.nunique()))
            nu=int((variable&(sign>0)).sum());nd=int((variable&(sign<0)).sum());total=nu+nd
            gg['Up contribution']=gg.Up*nu/total if total else np.nan;gg['Down contribution']=gg.Down*nd/total if total else np.nan
            ok=gg.CRRM388.notna();assert np.allclose((gg.loc[ok,'Up contribution']+gg.loc[ok,'Down contribution']),gg.loc[ok,'CRRM388'],atol=1e-12),label
            gg['mean_log_host_depth']=depth[ix];score_frames.append(gg)
scores=pd.concat(score_frames,ignore_index=True).sort_values('profile_id');scores.to_csv(OUT/'results/profile_scores.csv',index=False);pd.DataFrame(measurement).to_csv(OUT/'results/score_measurement_coverage.csv',index=False);pd.DataFrame(references).to_csv(OUT/'data/gene_reference_parameters.csv',index=False)

