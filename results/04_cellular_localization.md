# 3.4 Cellular localization

Figures 4 and S5. Table S5.

## Figure generation

### figures/author_scope.py

<!-- source-file {"path":"results/04_cellular_localization/figures/author_scope.py","bytes":5222,"sha256":"3e1b87003ac13b0e1e19ee483afc14614feedd945acb9bd23472b62d0ac921e3"} -->
~~~~~~~~python
import os
from pathlib import Path
from datetime import datetime,timezone
from itertools import combinations
from math import comb
import ast,json
import h5py,numpy as np,pandas as pd
from scipy import sparse,stats
OUT=Path(__file__).resolve().parents[1];RESOURCE=Path(os.environ['CRRM_RESOURCE_ROOT'])
plan=json.loads((OUT/'parameters/analysis_plan_v1.json').read_text());core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv');sets=json.loads((OUT/'parameters/score_gene_sets.json').read_text())
meta=pd.read_csv(OUT/'data/profile_metadata.csv');original=pd.read_csv(OUT/'results/profile_scores.csv');gp=meta[meta.source_label.eq('Infant_PBMC')&meta.view.eq('canonical')&meta.unit_resolved].sort_values('profile_id').copy()
cells=pd.read_parquet(OUT/'data/atlas_cell_metadata.parquet',columns=['cell_uid','source_label','expression_row_index','author_intent_sensitivity_included'])
cells=cells[cells.source_label.eq('Infant_PBMC')]
mp=pd.read_parquet(OUT/'data/profile_row_membership.parquet');mp=mp[mp.source_label.eq('Infant_PBMC')&mp.view.eq('canonical')&mp.profile_id.isin(gp.profile_id)]
mp=mp.merge(cells[['cell_uid','author_intent_sensitivity_included']],on='cell_uid',validate='one_to_one');mp=mp[mp.author_intent_sensitivity_included.astype(str).str.lower().eq('true')]
assert len(mp)==222725,('Unexpected author-intent scope',len(mp))
local={v:i for i,v in enumerate(gp.profile_id)}
var=pd.read_parquet(RESOURCE/'DATA/curated_metadata/features/Infant_PBMC_var.parquet')
with np.load(RESOURCE/'DATA/curated_metadata/features/gene_availability/Infant_PBMC.npz') as z:av=z['availability'].all(axis=0)
idx={g:i for i,g in enumerate(var.native_gene_id.astype(str).str.replace(r'\.\d+$','',regex=True))}
j=np.array([idx.get(g,-1) for g in core.human_ensembl]);measured=np.array([k>=0 and av[k] for k in j]);pos=np.flatnonzero(measured);host=var.host_gene_flag.to_numpy(bool)
with h5py.File(RESOURCE/'DATA/expression/Infant_PBMC.h5ad','r') as h:
    n,p=map(int,h['X'].attrs['shape']);ptr=h['X/indptr'][:];m=np.full(n,-1,dtype=int);m[mp.expression_row_index.to_numpy()]=mp.profile_id.map(local).to_numpy()
    sums=np.zeros((len(gp),len(core)));counts=np.zeros(len(gp),dtype=int)
    for a in range(0,n,10000):
        b=min(a+10000,n);lo,hi=int(ptr[a]),int(ptr[b]);x=sparse.csr_matrix((h['X/data'][lo:hi],h['X/indices'][lo:hi],ptr[a:b+1]-lo),shape=(b-a,p));total=np.asarray(x[:,host].sum(axis=1)).ravel();r=np.flatnonzero((m[a:b]>=0)&(total>0))
        if not len(r):continue
        selected=x[:,j[pos]].toarray().astype(float);np.divide(selected*10000,total[:,None],out=selected,where=total[:,None]>0);np.log1p(selected,out=selected)
        agg=sparse.csr_matrix((np.ones(len(r)),(m[a:b][r],r)),shape=(len(gp),b-a));sums[:,pos]+=agg@selected;counts+=np.bincount(m[a:b][r],minlength=len(gp))
        if b==n:print('Author-scope extraction complete:',int(counts.sum()),'cells',flush=True)
means=np.full_like(sums,np.nan);np.divide(sums,counts[:,None],out=means,where=counts[:,None]>0)
assert counts.sum()==222725 and np.any(counts>=30)
refs=pd.read_csv(OUT/'data/gene_reference_parameters.csv');rr=refs[refs.source_label.eq('Infant_PBMC')].set_index('human_ensembl').reindex(core.human_ensembl);variable=rr.reference_variable.to_numpy();sign=np.where(core.frozen_direction.eq('up'),1.,-1.);zz=np.full_like(means,np.nan);zz[:,variable]=(means[:,variable]-rr.reference_mean.to_numpy()[variable])/rr.reference_SD.to_numpy()[variable]*sign[variable]
gp['cells']=counts
for target,genes in sets.items():
    mask=variable&core.human_ensembl.isin(genes).to_numpy();gp[target]=np.mean(zz[:,mask],axis=1) if mask.sum()>=5 else np.nan
gp.to_csv(OUT/'results/PBMC_author_scope_profile_scores.csv',index=False)
scores=gp;permutation_cache={};src=(OUT/'scripts/04_score_and_test_profiles.py').read_text();tree=ast.parse(src)
for name in ['unpaired_allocations','infer','contrast_rows','bh']:
    node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name==name);exec(ast.get_source_segment(src,node))
rows=[]
for spec in plan['primary_comparisons']:
    if spec['source']!='Infant_PBMC':continue
    for target in ['CRRM388','Outside IFN lists','Neutrophil degranulation']:
        row,_=contrast_rows(spec,target);row['scope']='Predeclared author-intent cell subset; primary gene scaling fixed';rows.append(row)
r=pd.DataFrame(rows)
assert r.status.eq('OK').all() and r.case_units.ge(3).all() and r.control_units.ge(3).all()
for _,ix in r.groupby('score').groups.items():r.loc[ix,'adjusted_P']=bh(r.loc[ix,'P'])
r.to_csv(OUT/'results/PBMC_author_scope_effects.csv',index=False)
(OUT/'audit/author_scope_sensitivity_receipt.json').write_text(json.dumps(dict(status='PASS',completed_at=datetime.now(timezone.utc).isoformat(),retained_known_HC_RSV_cells=int(counts.sum()),original_known_HC_RSV_cells=229699,cell_flag='author_intent_sensitivity_included',original_scaling_preserved=True,author_published_DE_population_independently_confirmed=False,interpretation='Uses the descriptor author-intent sensitivity flag; it does not assert exact reconstruction of the published DE cell set.'),indent=2)+'\n')
print(r[['comparison_id','score','case_units','control_units','estimate','adjusted_P']].to_string(index=False))
~~~~~~~~

### figures/figure_04_and_s05.py

<!-- source-file {"path":"results/04_cellular_localization/figures/figure_04_and_s05.py","bytes":19648,"sha256":"63a7c56b3f2cea6ce30c2e182593c8d8cc0c1c1fce3cd4c49b1e2599244366e5"} -->
~~~~~~~~python
"""Reorganize existing CRRM results; no score fitting or statistical tests."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,zipfile
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch,Rectangle
from matplotlib.text import Text

OUT=Path(__file__).resolve().parents[1];TAG='CRRM452';F=OUT/'figures'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,d):p.write_text(json.dumps(d,indent=2,ensure_ascii=False,allow_nan=True,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+'\n')
plt.rcParams.update({'font.family':'Arial','font.size':7,'axes.labelsize':7,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'legend.title_fontsize':7,'axes.titlesize':7,'axes.linewidth':.5,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2,'ytick.major.size':2,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
P=pd.read_csv(OUT/'results/primary_cellular_effects.csv');M=pd.read_csv(OUT/'results/measurement_method_sensitivities.csv');V=pd.read_csv(OUT/'results/minimum_cell_sensitivities.csv');G=pd.read_csv(OUT/'results/fixed_gene_contributions.csv')
ids=['PBMC_B_cell','PBMC_T_cell','PBMC_NK_cell','PBMC_Monocyte','Berg_Epithelial_cell','DC_Dendritic_cell','DC_Monocyte']
short=['B','T','NK','Mono.','Airway','DC','Mono. (DC)'];heat_labels=['B','T','NK','Mono.','Airway','DC','Mono.\n(DC)']
source_order=['Berg_ALI','CD1c_DC','Down_syndrome','HLCA','Infant_PBMC','Infant_adult_ALI','RSV_history_wheeze','Sunshine','Yoshida_airway','iAT2_macrophage','iPSC_organoid','nasal_submerged_model','pathogen_specific_TRM']
source_names=['Berg ALI','CD1c DC','Down syndrome','HLCA','Infant PBMC','Infant/adult ALI','Prior RSV / wheeze','Sunshine','Yoshida airway','iAT2/macrophage','iPSC organoid','Nasal submerged','Pathogen-specific TRM']
TEAL='#287D8E';ORANGE='#D7813D';BLUE='#486F9A';PURPLE='#81649A';GRAY='#666666';colors=[TEAL]*4+['#C76730',PURPLE,PURPLE]
branches=['IFN-alpha','IFN-gamma','TNF / NF-kB','TLR signaling','Neutrophil degranulation','RTK signaling','Microtubule'];branch_labels=['IFN-α','IFN-γ','TNF / NF-κB','TLR','Granule annotation','RTK (down-directed)','Microtubule (down-directed)']
payload={'version':TAG,'statistics_recomputed':False,'panel_mapping':{'4A':'old4B','4B':'old4G','4C':'old4C','4D':'old4D','4E':'old4E','4F':'old4F','S5A':'old4A','S5B':'oldS5B','S5C':'oldS5C','S5D':'oldS5D','S5E':'oldS5E','S5F':'oldS5F'},'panels':{},'omitted_primary_ciliated':P[P.comparison_id.eq('Berg_Ciliated')&P.score.eq('CRRM388')].to_dict('records')}
def new(height,label):
    fig=plt.figure(figsize=(210/25.4,height/25.4));fig._mm_height=height;fig.text(204/210,1-2/height,'Liu et al. '+label,ha='right',va='top',fontsize=12);return fig
def ax(fig,x,y,w,h,gid):
    a=fig.add_axes([x/210,1-(y+h)/fig._mm_height,w/210,h/fig._mm_height]);a.set_gid(gid);return a
def letter(fig,label,x,y):fig.text(x/210,1-y/fig._mm_height,label,fontsize=12,fontweight='bold',va='top')
def clean(a):a.spines[['top','right']].set_visible(False)
def zero(a):a.axvline(0,color='#777777',lw=.6,zorder=0)
def heatmap(a,values,cmap,vmin,vmax):
    values=np.asarray(values);nr,nc=values.shape
    mesh=a.pcolormesh(np.arange(nc+1)-.5,np.arange(nr+1)-.5,np.ma.masked_invalid(values),cmap=cmap,vmin=vmin,vmax=vmax,shading='flat',edgecolors='none',rasterized=False)
    a.set(xlim=(-.5,nc-.5),ylim=(nr-.5,-.5));return mesh
def effect(a,r,y,color,marker='o',filled=True):
    result=a.errorbar(r.estimate,y,xerr=[[r.estimate-r.lower],[r.upper-r.estimate]],fmt=marker,ms=3,color=color,mfc=color if filled else 'white',mec=color,mew=.7,elinewidth=.7,capsize=1.4)
    result.lines[0].set_gid(str(r.comparison_id) if hasattr(r,'comparison_id') else str(r.score)+'|'+str(getattr(r,'model','')));return result
def save(fig,stem):
    fig.canvas.draw();renderer=fig.canvas.get_renderer();boxes=[];clipped=[];tiny=[];off_axis_labels=set();artists={}
    for a in fig.axes:
        for c in a.collections:c.set_rasterized(False)
        for axis in [a.xaxis,a.yaxis]:
            lo,hi=sorted(axis.get_view_interval())
            for tick in list(axis.get_major_ticks())+list(axis.get_minor_ticks()):
                if not lo-1e-9<=tick.get_loc()<=hi+1e-9:off_axis_labels.update([id(tick.label1),id(tick.label2)])
        artists[a.get_gid()]={'lines':[{'gid':l.get_gid(),'x':np.asarray(l.get_xdata()).tolist(),'y':np.asarray(l.get_ydata()).tolist(),'marker':l.get_marker(),'facecolor':str(l.get_markerfacecolor())} for l in a.lines], 'interval_segments':[[np.asarray(v).tolist() for v in c.get_segments()] for c in a.collections if hasattr(c,'get_segments')], 'meshes':[np.asarray(c.get_array()).tolist() for c in a.collections if type(c).__name__=='QuadMesh'], 'bars':[{'x':p.get_x(),'y':p.get_y(),'width':p.get_width(),'height':p.get_height()} for p in a.patches if isinstance(p,Rectangle)]}
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text() or id(t) in off_axis_labels:continue
        b=t.get_window_extent(renderer)
        if t.get_fontsize()<6.99:tiny.append(t.get_text())
        if b.x0<-.5 or b.y0<-.5 or b.x1>fig.bbox.width+.5 or b.y1>fig.bbox.height+.5:clipped.append(t.get_text())
        boxes.append({'text':t.get_text(),'size_pt':t.get_fontsize(),'bbox_px':[b.x0,b.y0,b.x1,b.y1]})
    assert not tiny,('Text below7pt',tiny)
    assert not clipped,('Clipped text',stem,clipped)
    for ext in ['pdf','svg','png']:fig.savefig(F/(stem+'.'+ext),dpi=600)
    dump(F/(stem+'_layout.json'),dict(width_mm=210,height_mm=fig._mm_height,ordinary_pt=7,panel_pt=12,identifier_pt=12,clipped=clipped,text_boxes=boxes,artists=artists,axes=[dict(id=a.get_gid(),position=a.get_position().bounds) for a in fig.axes]))
    plt.close(fig);print('Exported',stem,flush=True)

# Figure4: the three inferential studies and their biological findings.
fig=new(184,'Fig4');letter(fig,'A',4,8);a=ax(fig,49,14,56,38,'4A')
labels=['B cells (19 RSV, 17 HC)','T cells (19 RSV, 17 HC)','NK cells (19 RSV, 17 HC)','Monocytes (19 RSV, 17 HC)','Airway epithelium (6 donors)','DCs (3 donors)','Monocytes, DC culture (3 donors)']
totals=P[P.score.eq('CRRM388')].set_index('comparison_id').loc[ids].reset_index();payload['panels']['4A']=totals.to_dict('records')
for y,r in enumerate(totals.itertuples(index=False)):effect(a,r,y,colors[y],'o' if y<4 else 's',r.adjusted_P<.05)
zero(a);a.set(yticks=range(7),yticklabels=labels,ylim=(6.65,-.65),xlim=(-.08,1.12),xticks=[0,.5,1],xlabel='Within-study CRRM change');clean(a)
a.legend([Line2D([],[],marker=m,color=c,ls='',ms=3) for c,m in [(TEAL,'o'),('#C76730','s'),(PURPLE,'s')]],['Infant PBMC','Airway culture','DC culture'],ncol=3,frameon=False,loc='lower left',bbox_to_anchor=(-.02,1.02),borderpad=0,handlelength=.8,handletextpad=.25,columnspacing=.6)

letter(fig,'B',113,8);a=ax(fig,137,14,65,38,'4B');contributions=[]
for y,c in enumerate(ids):
    up=P[P.comparison_id.eq(c)&P.score.eq('Up contribution')].iloc[0];down=P[P.comparison_id.eq(c)&P.score.eq('Down contribution')].iloc[0];total=totals.iloc[y]
    assert abs(up.estimate+down.estimate-total.estimate)<1e-12
    a.barh(y-.16,up.estimate,height=.29,color=ORANGE);a.barh(y+.16,down.estimate,height=.29,color=BLUE);a.plot(up.estimate+down.estimate,y,'D',color='black',ms=2.3)
    contributions.append(dict(comparison_id=c,up=up.estimate,down=down.estimate,total=total.estimate,case_units=int(total.case_units),control_units=int(total.control_units)))
payload['panels']['4B']=contributions
zero(a);a.set(yticks=range(7),yticklabels=short,ylim=(6.65,-.65),xlim=(-.06,1.0),xticks=[0,.4,.8],xlabel='Contribution to total CRRM change');clean(a)
a.legend([Patch(color=ORANGE),Patch(color=BLUE),Line2D([],[],marker='D',color='black',ls='',ms=2.5)],['Up-directed','Down-directed','Total'],frameon=False,ncol=3,loc='lower right',bbox_to_anchor=(1.01,1.02),borderpad=0,handlelength=.8,handletextpad=.3,columnspacing=.7)

letter(fig,'C',4,65);a=ax(fig,43,71,64,31,'4C')
z=P[P.comparison_id.isin(ids)&P.score.isin(branches)].pivot(index='score',columns='comparison_id',values='estimate').reindex(index=branches,columns=ids)
q=P[P.comparison_id.isin(ids)&P.score.isin(branches)].pivot(index='score',columns='comparison_id',values='adjusted_P').reindex(index=branches,columns=ids)
im=heatmap(a,z,'RdBu_r',-2,2);a.set(xticks=range(7),xticklabels=heat_labels,yticks=range(7),yticklabels=branch_labels);a.tick_params(length=0)
for y,x in np.argwhere(q.to_numpy()<.05):a.plot(x,y,'o',ms=1.5,color='black')
payload['panels']['4C']={'columns':ids,'rows':branches,'estimates':z.to_numpy().tolist(),'q':q.to_numpy().tolist(),'original_correction_family_tests':56}
cb=fig.colorbar(im,cax=ax(fig,43,112,64,2,'4C:colorbar'),orientation='horizontal',ticks=[-2,0,2]);cb.set_label('Signed branch change',labelpad=0);cb.ax.tick_params(pad=1,length=1)

letter(fig,'D',113,65);a=ax(fig,135,71,67,31,'4D');rows=[]
for j,target in enumerate(['IFN-list overlap','Outside IFN lists']):
    for y,c in enumerate(ids):
        r=P[P.comparison_id.eq(c)&P.score.eq(target)].iloc[0];effect(a,r,y+(j-.5)*.25,TEAL if j==0 else ORANGE,'o' if j==0 else 's');rows.append(r.to_dict())
payload['panels']['4D']=rows
zero(a);a.set(yticks=range(7),yticklabels=short,ylim=(6.6,-.6),xlim=(-.1,2.35),xticks=[0,1,2],xlabel='Within-study component change');clean(a)
a.legend([Line2D([],[],color=TEAL,marker='o',ls='',ms=3),Line2D([],[],color=ORANGE,marker='s',ls='',ms=3)],['IFN-list overlap','Outside IFN lists'],frameon=False,ncol=2,loc='lower right',bbox_to_anchor=(1.01,1.02),borderpad=0,handletextpad=.25,columnspacing=.6)

letter(fig,'E',4,128);a=ax(fig,29,135,53,33,'4E');cc=pd.read_csv(OUT/'results/PBMC_composition_standardization.csv');cc=cc[cc.endpoint.eq('RSV_vs_Healthy')];rows=[]
for y,target in enumerate(['CRRM388','Outside IFN lists']):
    for j,model in enumerate(['Observed composition','Fixed healthy composition']):
        r=cc[cc.score.eq(target)&cc.model.eq(model)].iloc[0];effect(a,r,y+(j-.5)*.25,ORANGE if j==0 else TEAL,'o' if j==0 else 's');rows.append(r.to_dict())
payload['panels']['4E']=rows
zero(a);a.set(yticks=[0,1],yticklabels=['CRRM','Outside IFN lists'],ylim=(1.6,-.7),xlim=(0,.28),xticks=[0,.1,.2],xlabel='RSV − healthy, four-lineage PBMC');clean(a)
a.legend([Line2D([],[],color=ORANGE,marker='o',ls='',ms=3),Line2D([],[],color=TEAL,marker='s',ls='',ms=3)],['Observed composition','Fixed healthy composition'],frameon=False,ncol=1,loc='lower left',bbox_to_anchor=(-.02,1.04),borderpad=0,handletextpad=.25,labelspacing=.3)

letter(fig,'F',92,128);balanced=pd.read_csv(OUT/'results/Berg_three_state_matched_profiles.csv');state=['ctrl','bystdr','inf'];state_names=['Control','Bystander','Infected'];assert balanced.analysis_unit.nunique()==6
payload['panels']['4F']={'profiles':balanced.to_dict('records'),'independent_donors':6,'matched_donor_time_strata':22,'aggregation':'equal matched-time mean within donor'}
for k,(target,x) in enumerate(zip(['CRRM388','IFN-alpha','Outside IFN lists'],[105,140,175])):
    a=ax(fig,x,135,27,33,'4F:'+target);pivot=balanced.pivot(index='analysis_unit',columns='infection_status',values=target).reindex(columns=state)
    for donor,r in pivot.iterrows():a.plot(range(3),r.to_numpy(),color='#b8b8b8',lw=.6,marker='o',ms=1.8,gid='donor:'+donor)
    a.plot(range(3),pivot.mean().to_numpy(),color=TEAL,lw=1.2,marker='o',ms=3,gid='mean')
    a.set(xticks=range(3),xticklabels=state_names,xlim=(-.25,2.25),xlabel=['CRRM','IFN-α','Outside IFN\nlists'][k]);a.xaxis.labelpad=1;clean(a)
    if k==0:
        a.set_ylabel('Relative score',labelpad=1)
        a.legend([Line2D([],[],color='#b8b8b8',lw=.6,marker='o',ms=2),Line2D([],[],color=TEAL,lw=1.2,marker='o',ms=3)],['Donor','Mean'],frameon=False,ncol=2,loc='lower left',bbox_to_anchor=(1.45,1.04),borderpad=0,handletextpad=.3,columnspacing=.7)
save(fig,'Figure4_'+TAG)

# FigureS5: descriptive background and all existing substantive checks.
fig=new(214,'FigS5');letter(fig,'A',4,8);a=ax(fig,35,16,62,41,'S5A')
d=pd.read_csv(OUT/'results/atlas_human_lineage_footprint.csv');local=pd.read_csv(OUT/'results/atlas_source_relative_localization.csv');local=local.set_index(['source_label','display_lineage']).relative_CRRM388
lineages=['Epithelial','Myeloid','B','T / NK','Stromal','Other'];norm=plt.Normalize(-1.5,1.5)
for iy,source in enumerate(source_order):
    for ix,lin in enumerate(lineages):
        z=d[d.source_label.eq(source)&d.display_lineage.eq(lin)]
        if len(z) and int(z.cells.iloc[0]):
            n=int(z.cells.iloc[0]);s=3+7*np.log10(max(n,1))**1.35;value=local.get((source,lin),np.nan)
            a.scatter(ix,iy,s=s,c=[value] if np.isfinite(value) else ['#dddddd'],cmap='RdBu_r' if np.isfinite(value) else None,norm=norm if np.isfinite(value) else None,lw=0)
a.set(xticks=range(6),xticklabels=['Epi.','Myeloid','B','T/NK','Stroma','Other'],yticks=range(13),yticklabels=source_names,xlim=(-.65,5.65),ylim=(12.65,-.65),xlabel='Descriptive cellular background');a.tick_params(length=0)
for spine in a.spines.values():spine.set_visible(False)
handles=[a.scatter([],[],s=3+7*np.log10(n)**1.35,c=TEAL,lw=0,label=f'{n:,}') for n in [1000,10000,100000]]
a.legend(handles=handles,title='Indexed cells',loc='lower center',bbox_to_anchor=(.5,1.02),ncol=3,frameon=False,handletextpad=.25,columnspacing=.7,borderpad=0,labelspacing=.1)
sm=plt.cm.ScalarMappable(norm=norm,cmap='RdBu_r');cb=fig.colorbar(sm,cax=ax(fig,100,16,2,41,'S5A:colorbar'),ticks=[-1.5,0,1.5]);cb.set_label('Within-source CRRM (descriptive)',labelpad=1);cb.ax.tick_params(pad=1,length=1)
payload['panels']['S5A']={'cells':d.to_dict('records'),'localization':local.reset_index().to_dict('records'),'role':'descriptive only','source_objects':13,'human_cells':int(d.cells.sum())}

letter(fig,'B',116,8);a=ax(fig,140,16,62,41,'S5B');order=ids[:5]+['Berg_Ciliated']+ids[5:];rows=[]
for j,threshold in enumerate([15,30,50]):
    frame=P if threshold==30 else V[V.minimum_cells.eq(threshold)]
    for y,c in enumerate(order):
        r=frame[frame.comparison_id.eq(c)&frame.score.eq('CRRM388')].iloc[0];rows.append(r.to_dict())
        if np.isfinite(r.estimate):effect(a,r,y+(j-1)*.2,[ORANGE,TEAL,BLUE][j],['^','o','s'][j])
payload['panels']['S5B']=rows
zero(a);a.set(yticks=range(8),yticklabels=['B','T','NK','Monocytes','Airway','Ciliated','DC','Mono. (DC)'],ylim=(7.7,-.7),xlim=(-.1,1.7),xticks=[0,.5,1,1.5],xlabel='Within-study CRRM change');clean(a)
a.legend([Line2D([],[],color=c,marker=m,ms=3,ls='') for c,m in zip([ORANGE,TEAL,BLUE],['^','o','s'])],['15 cells','30 cells','50 cells'],frameon=False,ncol=3,loc='lower right',bbox_to_anchor=(1.01,1.02),borderpad=0,handletextpad=.1,columnspacing=.5)

letter(fig,'C',4,70);a=ax(fig,36,74,65,29,'S5C');matrix=[];rlab=[];records=[]
for target,tname in [('CRRM388','Total'),('Outside IFN lists','Outside'),('Neutrophil degranulation','Granule')]:
    for method,mname in [('Primary','Z'),('Common expression-supported genes','Supported'),('Signed transcriptome rank','Rank')]:
        frame=P if method=='Primary' else M[M.measurement_method.eq(method)];qcol='adjusted_P' if method=='Primary' else 'descriptive_BH8_P';values=[]
        for c in ids:
            r=frame[frame.comparison_id.eq(c)&frame.score.eq(target)].iloc[0];positive=r.estimate>=0;support=r[qcol]<.05;values.append(3 if positive and support else 2 if positive else 0 if support else 1);records.append(dict(comparison_id=c,score=target,method=method,estimate=r.estimate,q=r[qcol],color_category=values[-1]))
        matrix.append(values);rlab.append(f'{tname} / {mname}')
im=heatmap(a,matrix,ListedColormap(['#b34f26','#f3d3bb','#c8dfe4',TEAL]),-.5,3.5);a.set(xticks=range(7),xticklabels=heat_labels,yticks=range(9),yticklabels=rlab);a.tick_params(length=0)
for y in [2.5,5.5]:a.axhline(y,color='white',lw=1)
fig.text(36/210,1-114/214,'Dark: BH < 0.05; light: BH ≥ 0.05',fontsize=7);fig.text(36/210,1-118/214,'Teal: positive; orange: negative',fontsize=7)
payload['panels']['S5C']={'rows':rlab,'columns':ids,'categories':matrix,'statistics':records}

letter(fig,'D',109,70);a=ax(fig,131,74,71,29,'S5D');adjusted=pd.read_csv(OUT/'results/PBMC_covariate_adjusted_effects.csv');author=pd.read_csv(OUT/'results/PBMC_author_scope_effects.csv');rows=[]
for j,kind in enumerate(['Primary','Age / sex','Source subset']):
    for y,c in enumerate(ids[:4]):
        if j==0:r=P[P.comparison_id.eq(c)&P.score.eq('CRRM388')].iloc[0]
        elif j==1:r=adjusted[adjusted.endpoint.eq('RSV_vs_Healthy')&adjusted.cell_identity.eq(c[5:])&adjusted.score.eq('CRRM388')].iloc[0]
        else:r=author[author.comparison_id.eq(c)&author.score.eq('CRRM388')].iloc[0]
        effect(a,r,y+(j-1)*.2,[TEAL,BLUE,ORANGE][j],['o','s','^'][j]);rows.append({**r.to_dict(),'comparison_id':c,'method':kind})
payload['panels']['S5D']=rows
zero(a);a.set(yticks=range(4),yticklabels=['B','T','NK','Monocytes'],ylim=(3.6,-.6),xlim=(0,.55),xticks=[0,.25,.5],xlabel='RSV − healthy CRRM change');clean(a)
a.legend([Line2D([],[],color=c,marker=m,ms=3,ls='') for c,m in zip([TEAL,BLUE,ORANGE],['o','s','^'])],['Primary','Age / sex','Source subset'],frameon=False,loc='lower right',bbox_to_anchor=(1.01,1.03),ncol=3,borderpad=0,handletextpad=.1,columnspacing=.7)

degran=G[G.in_degranulation].display_symbol.drop_duplicates().sort_values().tolist();gd=G[G.in_degranulation].copy();gd['mean_detection']=(gd.case_detection_fraction+gd.control_detection_fraction)/2;assert len(degran)==24
for side,x,target,scale,cmap_name,limits,clabel in [('E',23,'mean_detection',100,'Blues',(0,100),'Cells with detected RNA (%)'),('F',124,'degranulation_score_contribution',1,'RdBu_r',(-.1,.1),'Gene contribution to branch change')]:
    letter(fig,side,4 if side=='E' else 109,123);a=ax(fig,x,126,77,65,'S5'+side)
    z=gd.pivot(index='display_symbol',columns='comparison_id',values=target).reindex(index=degran,columns=ids)*scale;cm=plt.get_cmap(cmap_name).copy();cm.set_bad('#bdbdbd')
    im=heatmap(a,z,cm,limits[0],limits[1]);a.set(yticks=range(len(degran)),yticklabels=degran,xticks=range(7),xticklabels=heat_labels);a.tick_params(length=0)
    cb=fig.colorbar(im,cax=ax(fig,x,200,77,2,'S5'+side+':colorbar'),orientation='horizontal',ticks=[0,50,100] if side=='E' else [-.1,0,.1]);cb.set_label(clabel,labelpad=0);cb.ax.tick_params(pad=1,length=1)
    payload['panels']['S5'+side]={'genes':degran,'columns':ids,'values':z.to_numpy().tolist(),'source_column':target}
save(fig,'FigureS5_'+TAG)

# Coverage is already a compact resource field in unchanged TableS5. Add one
# source-data summary including reference-stratum variable-member ranges.
coverage=pd.read_csv(OUT/'results/score_measurement_coverage.csv');rows=[]
for source in source_order:
    g=coverage[coverage.source_label.eq(source)&coverage.score.eq('CRRM388')];assert g.measured_members.nunique()==1
    rows.append(dict(source_label=source,nominal_members=452,common_measured_members=int(g.measured_members.iloc[0]),scored_variable_members_min=int(g.scored_variable_members.min()),scored_variable_members_max=int(g.scored_variable_members.max()),reference_strata=int(g.study_id.nunique()),role='Descriptive measurement coverage; not independent validation count',table_location='TableS5: Resource rows, Measured genes'))
pd.DataFrame(rows).to_csv(OUT/'results'/f'CRRM_measurement_coverage_{TAG}.csv',index=False)
dump(OUT/'audit'/f'plot_payload_{TAG}.json',payload)
print('No statistics recomputed. Seven finite main comparisons retain the original BH8/BH56/BH16 families.',flush=True)
~~~~~~~~

## Analysis and supplementary workflows

### analysis/Result4_analysis/parameters/measurement_robustness_amendment.json

<!-- source-file {"path":"results/04_cellular_localization/analysis/Result4_analysis/parameters/measurement_robustness_amendment.json","bytes":828,"sha256":"b1228ad77e3f33e9768106810d8a84f556540a569150116e26ee3a71f7b3782c"} -->
~~~~~~~~json
{
  "declared_at": "2026-12-08T09:26:48.065509+00:00",
  "status": "EXPLORATORY_AFTER_PRIMARY_CELLULAR_RESULTS",
  "trigger": "Contribution audit identified a substantial PIGR contribution despite detection in fewer than1%of PBMC B cells; evaluate measurement sensitivity uniformly, not a gene-set reconstruction",
  "rank_method": "Equal-member signed percentile rank of frozen genes within all commonly measured host features of each unit/cell-type count-pseudobulk; no gene-wise variance scaling",
  "expression_supported": "Gene detected in at least10%of cells in at least3 biological units, with conditions/time pooled without selecting contrast sign; same gene z-reference as primary",
  "scope": "All eight declared comparisons; original primary estimates and BH8/BH56 families unchanged",
  "outcome_selection": false
}
~~~~~~~~

### analysis/Result4_analysis/parameters/measurement_robustness_clarification.json

<!-- source-file {"path":"results/04_cellular_localization/analysis/Result4_analysis/parameters/measurement_robustness_clarification.json","bytes":734,"sha256":"47d940b3302b7fa494a830c4be6419ae3d5ec572be6d8451fed1c2d29824d4a4"} -->
~~~~~~~~json
{
  "declared_at": "2026-12-08T09:26:48.065730+00:00",
  "before_inspection_of_measurement_sensitivity_results": true,
  "primary_cellular_results_already_known": true,
  "rank_definition": "(average transcriptome rank - 1)/(number of common host features - 1), centered at0.5",
  "source_shared_mask": "Union of expression-supported genes across the canonical cell identities already declared for inference in that source; use the SAME mask for all its cell identities, permitting composition sensitivity without cell-specific score definitions",
  "gene_support": ">=10% detected cells in >=3 units within any declared canonical identity; same primary gene-Z reference; no new core membership",
  "primary_results_changed": false
}
~~~~~~~~

### analysis/Result4_analysis/scripts/04_score_and_test_profiles.py

<!-- source-file {"path":"results/04_cellular_localization/analysis/Result4_analysis/scripts/04_score_and_test_profiles.py","bytes":11167,"sha256":"3644c11db1815b975531661bea99f717172f9b6eed8d5c08caa4db7ffab616eb"} -->
~~~~~~~~python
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

permutation_cache={}
def unpaired_allocations(n,na):
    key=(n,na)
    if key not in permutation_cache:
        total=comb(n,na);exact=total<=100000
        indices=np.array(list(combinations(range(n),na))) if exact else np.argsort(np.random.default_rng(20261113).random((19999,n)),axis=1)[:,:na]
        w=np.zeros((len(indices),n));w[np.arange(len(indices))[:,None],indices]=1.;permutation_cache[key]=(w,exact)
    return permutation_cache[key]
def infer(a,b=None,paired=False):
    a=np.asarray(a,dtype=float);b=np.asarray(b,dtype=float) if b is not None else None
    if paired:
        delta=a-b if b is not None else a;n=len(delta)
        if n<3:return dict(status='INSUFFICIENT_UNITS',estimate=np.nan,lower=np.nan,upper=np.nan,P=np.nan,resampling_P=np.nan)
        estimate=delta.mean();se=stats.sem(delta);df=n-1;p=stats.ttest_1samp(delta,0).pvalue
        signs=((np.arange(2**n)[:,None]>>np.arange(n))&1)*2-1 if n<=15 else np.random.default_rng(20261113).choice([-1,1],size=(19999,n))
        perm=signs@delta/n;resample=float(np.mean(np.abs(perm)>=abs(estimate)-1e-12)) if n<=15 else float((1+np.sum(np.abs(perm)>=abs(estimate)-1e-12))/(len(perm)+1))
    else:
        n,m=len(a),len(b)
        if min(n,m)<3:return dict(status='INSUFFICIENT_UNITS',estimate=np.nan,lower=np.nan,upper=np.nan,P=np.nan,resampling_P=np.nan)
        va=a.var(ddof=1)/n;vb=b.var(ddof=1)/m;se=np.sqrt(va+vb);df=(va+vb)**2/(va**2/(n-1)+vb**2/(m-1));estimate=a.mean()-b.mean();p=stats.ttest_ind(a,b,equal_var=False).pvalue
        y=np.r_[a,b];w,exact=unpaired_allocations(n+m,n);ma=w@y/n;mb=(y.sum()-w@y)/m;sa=(w@(y*y)-n*ma*ma)/(n-1);sb=((y*y).sum()-w@(y*y)-m*mb*mb)/(m-1);t=(ma-mb)/np.sqrt(np.maximum(sa/n+sb/m,1e-20));obs=estimate/max(se,1e-12);count=np.sum(np.abs(t)>=abs(obs)-1e-10);resample=float(count/len(t)) if exact else float((count+1)/(len(t)+1))
    ci=stats.t.ppf(.975,df)*se
    return dict(status='OK',estimate=float(estimate),lower=float(estimate-ci),upper=float(estimate+ci),P=float(p),resampling_P=resample)

def contrast_rows(spec,target,min_cells=30):
    g=scores[(scores.source_label==spec['source'])&(scores.view==spec['view'])&(scores.analysis_celltype==spec['celltype'])&scores.unit_resolved&(scores.cells>=min_cells)].dropna(subset=[target])
    a=g[g.infection_status.isin(spec['case'])];b=g[g.infection_status.isin(spec['control'])]
    if spec['design'] in ['within_donor_time_balanced','paired_donors']:
        aa=a.groupby(['analysis_unit','time'])[target].mean();bb=b.groupby(['analysis_unit','time'])[target].mean();pair=pd.concat([aa.rename('case'),bb.rename('control')],axis=1).dropna();units=pair.groupby(level=0)[['case','control']].mean();timecounts=pair.groupby(level=0).size()
    else:
        aa=a.groupby('analysis_unit')[target].mean();bb=b.groupby('analysis_unit')[target].mean();units=pd.concat([aa.rename('case'),bb.rename('control')],axis=1);timecounts=pd.Series(dtype=int)
    paired=spec['design']!='unpaired_participants'
    if paired:units=units.dropna();result=infer(units['case'],units['control'],paired=True);ncase=ncontrol=len(units)
    else:result=infer(units['case'].dropna(),units['control'].dropna());ncase=int(units['case'].notna().sum());ncontrol=int(units['control'].notna().sum())
    row=dict(comparison_id=spec['id'],source_label=spec['source'],view=spec['view'],cell_identity=spec['celltype'],score=target,comparison=' + '.join(spec['case'])+' minus '+' + '.join(spec['control']),design=spec['design'],minimum_cells=min_cells,case_units=ncase,control_units=ncontrol,**result)
    unitrows=[dict(comparison_id=spec['id'],score=target,analysis_unit=u,case_score=r['case'],control_score=r['control'],paired_difference=r['case']-r['control'] if paired else np.nan,matched_time_points=int(timecounts.get(u,0))) for u,r in units.iterrows()]
    return row,unitrows

def bh(values):
    p=np.array(values,dtype=float);valid=np.isfinite(p);p0=np.where(valid,p,1.);order=np.argsort(p0);q=np.minimum.accumulate((p0[order]*len(p0)/np.arange(1,len(p0)+1))[::-1])[::-1];out=np.empty(len(p0));out[order]=np.minimum(q,1);out[~valid]=np.nan;return out

out=[];unitdata=[]
targets=list(sets)+['Up contribution','Down contribution']
for spec in plan['primary_comparisons']:
    for target in targets:
        row,units=contrast_rows(spec,target);row['scope']='Primary contrast';out.append(row);unitdata+=units
    print('Primary contrast completed',spec['id'],flush=True)
results=pd.DataFrame(out)
families={'Primary total (BH8)':['CRRM388'],'Fixed branches (BH56)':branches,'IFN-list components (BH16)':['IFN-list overlap','Outside IFN lists'],'LCN2 omission (BH8)':['Degranulation without LCN2'],'Up/down contributions (BH16)':['Up contribution','Down contribution'],'Direction means (BH16)':['Up','Down']}
for name,targets_ in families.items():
    mask=results.score.isin(targets_);results.loc[mask,'correction_family']=name;results.loc[mask,'adjusted_P']=bh(results.loc[mask,'P']);results.loc[mask,'resampling_adjusted_P']=bh(results.loc[mask,'resampling_P'])
results.to_csv(OUT/'results/primary_cellular_effects.csv',index=False);pd.DataFrame(unitdata).to_csv(OUT/'results/primary_unit_effects.csv',index=False)

secondary=[];secondary_units=[]
for spec in plan['primary_comparisons']:
    if spec['source']=='Berg_ALI':
        changes=[('bystander_vs_control',['bystdr'],['ctrl']),('infected_vs_bystander',['inf'],['bystdr'])]
    elif spec['source']=='Infant_PBMC':changes=[('Severe_vs_Mild',['Severe RSV'],['Mild RSV'])]
    else:continue
    for suffix,case,control in changes:
        ss=dict(spec,id=spec['id']+'_'+suffix,case=case,control=control)
        for target in ['CRRM388','Outside IFN lists','Degranulation without LCN2']+branches:
            row,units=contrast_rows(ss,target);row['scope']=suffix;secondary.append(row);secondary_units+=units
sec=pd.DataFrame(secondary)
for (scope,targetkind),ix in sec.groupby(['scope',sec.score.map(lambda x:'branches' if x in branches else x)]).groups.items():sec.loc[ix,'correction_family']=str(scope)+' | '+str(targetkind);sec.loc[ix,'adjusted_P']=bh(sec.loc[ix,'P']);sec.loc[ix,'resampling_adjusted_P']=bh(sec.loc[ix,'resampling_P'])
sec.to_csv(OUT/'results/secondary_cellular_effects.csv',index=False);pd.DataFrame(secondary_units).to_csv(OUT/'results/secondary_unit_effects.csv',index=False)

qc={'status':'PASS','completed_at':datetime.now(timezone.utc).isoformat(),'physical_human_cells':2119831,'source_labels':13,'profile_rows':len(scores),'primary_total_tests':8,'primary_branch_tests':56,'frozen_gene_members':388,'new_score_gene_selection':False,'reference_gene_SD_guard':1e-8,'primary_total_results':results[results.score=='CRRM388'][['comparison_id','case_units','control_units','estimate','P','adjusted_P','resampling_P','status']].to_dict('records')}
(OUT/'audit/scoring_and_primary_tests.json').write_text(json.dumps(qc,indent=2)+'\n');print(json.dumps(qc,indent=2),flush=True)
~~~~~~~~

### analysis/Result4_analysis/scripts/05_cellular_interpretation.py

<!-- source-file {"path":"results/04_cellular_localization/analysis/Result4_analysis/scripts/05_cellular_interpretation.py","bytes":12866,"sha256":"c13d70464cc56fa09e4bdc17c5195e96036262a3a177a18ecb4564e8c22502a6"} -->
~~~~~~~~python
from pathlib import Path
from datetime import datetime,timezone
import ast,json
import numpy as np,pandas as pd
from scipy import stats
from itertools import combinations
from math import comb

OUT=Path(__file__).resolve().parents[1];plan=json.loads((OUT/'parameters/analysis_plan_v1.json').read_text());scores=pd.read_csv(OUT/'results/profile_scores.csv');core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv');sets=json.loads((OUT/'parameters/score_gene_sets.json').read_text());branches=pd.read_csv(OUT/'parameters/frozen_functional_branches.csv').branch.drop_duplicates().tolist();permutation_cache={}
src=(OUT/'scripts/04_score_and_test_profiles.py').read_text();tree=ast.parse(src)
for name in ['unpaired_allocations','infer','contrast_rows','bh']:
    node=next(x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name==name);exec(ast.get_source_segment(src,node))
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+'\n')
def available_mean(x,axis=0):
    count=np.isfinite(x).sum(axis=axis);total=np.nansum(x,axis=axis);out=np.full_like(total,np.nan,dtype=float);np.divide(total,count,out=out,where=count>0);return out

sens=[]
for threshold in [15,50]:
    for spec in plan['primary_comparisons']:
        for target in ['CRRM388','Outside IFN lists','Degranulation without LCN2']+branches:
            row,_=contrast_rows(spec,target,min_cells=threshold);row['scope']='Minimum-cell sensitivity';sens.append(row)
s=pd.DataFrame(sens)
for (threshold,targetkind),ix in s.groupby(['minimum_cells',s.score.map(lambda x:'branches' if x in branches else x)]).groups.items():s.loc[ix,'correction_family']=f'Threshold{threshold} | '+str(targetkind);s.loc[ix,'adjusted_P']=bh(s.loc[ix,'P'])
s.to_csv(OUT/'results/minimum_cell_sensitivities.csv',index=False)

def ols_hc3(y,x,coefficient=1):
    if len(y)-x.shape[1]<5 or np.linalg.matrix_rank(x)<x.shape[1]:return dict(status='UNIDENTIFIABLE_MODEL',estimate=np.nan,lower=np.nan,upper=np.nan,P=np.nan)
    beta=np.linalg.lstsq(x,y,rcond=None)[0];xx=np.linalg.inv(x.T@x);res=y-x@beta;h=np.einsum('ij,jk,ik->i',x,xx,x);u=res/np.maximum(1-h,1e-8);cov=xx@((x.T*(u*u))@x)@xx;se=np.sqrt(cov[coefficient,coefficient]);df=len(y)-x.shape[1];estimate=beta[coefficient];ci=stats.t.ppf(.975,df)*se
    return dict(status='OK',estimate=float(estimate),lower=float(estimate-ci),upper=float(estimate+ci),P=float(2*stats.t.sf(abs(estimate/se),df)))
cov=pd.read_csv(OUT/'data/patient_covariates_internal.csv');adjusted=[]
for spec in plan['primary_comparisons']:
    if spec['source']!='Infant_PBMC':continue
    for endpoint,case,control in [('RSV_vs_Healthy',['Mild RSV','Moderate RSV','Severe RSV'],['Healthy']),('Severe_vs_Mild',['Severe RSV'],['Mild RSV'])]:
        g=scores[(scores.source_label=='Infant_PBMC')&(scores.view=='canonical')&(scores.analysis_celltype==spec['celltype'])&scores.unit_resolved&(scores.cells>=30)&scores.infection_status.isin(case+control)].merge(cov,on='analysis_unit',validate='one_to_one')
        for target in list(dict.fromkeys(['CRRM388','Outside IFN lists','Degranulation without LCN2']+branches)):
            gg=g.dropna(subset=[target,'age_months','sex']);x=np.column_stack([np.ones(len(gg)),gg.infection_status.isin(case).astype(int),gg.age_months.to_numpy(),(gg.sex=='M').astype(int)]);r=ols_hc3(gg[target].to_numpy(),x);adjusted.append(dict(endpoint=endpoint,cell_identity=spec['celltype'],score=target,case_units=int(gg.infection_status.isin(case).sum()),control_units=int(gg.infection_status.isin(control).sum()),covariates='public GEO age in months and sex',**r))
a=pd.DataFrame(adjusted)
for (endpoint,targetkind),ix in a.groupby(['endpoint',a.score.map(lambda x:'branches' if x in branches else x)]).groups.items():a.loc[ix,'correction_family']=endpoint+' | age/sex adjusted | '+str(targetkind);a.loc[ix,'adjusted_P']=bh(a.loc[ix,'P'])
a.to_csv(OUT/'results/PBMC_covariate_adjusted_effects.csv',index=False)

types=['B_cell','T_cell','NK_cell','Monocyte'];targets=list(dict.fromkeys(['CRRM388','IFN-list overlap','Outside IFN lists','Degranulation without LCN2']+branches))
pb=scores[(scores.source_label=='Infant_PBMC')&(scores.view=='canonical')&scores.unit_resolved&scores.infection_status.isin(['Healthy','Mild RSV','Moderate RSV','Severe RSV'])]
units=sorted(pb.analysis_unit.unique());gg=pb[pb.analysis_celltype.isin(types)].set_index(['analysis_unit','analysis_celltype']).reindex(pd.MultiIndex.from_product([units,types],names=['analysis_unit','analysis_celltype']));assert len(units)==36 and gg.cells.notna().all() and (gg.cells>=30).all()
counts=gg.cells.to_numpy().reshape(36,4);fractions=counts/counts.sum(axis=1,keepdims=True);patient=pd.DataFrame({'analysis_unit':units});patient=patient.merge(pb[['analysis_unit','infection_status']].drop_duplicates(),validate='one_to_one');conditions=patient.infection_status.to_numpy();healthy=np.flatnonzero(conditions=='Healthy');pref=fractions[healthy].mean(axis=0);cube=gg[targets].to_numpy().reshape(36,4,len(targets));observed=np.einsum('ik,ikt->it',fractions,cube);fixed=np.einsum('k,ikt->it',pref,cube)
allcounts=pb.groupby('analysis_unit').cells.sum().reindex(units).to_numpy();patient['four_lineage_cells']=counts.sum(axis=1);patient['all_observed_PBMC_cells']=allcounts;patient['four_lineage_fraction']=counts.sum(axis=1)/allcounts
for k,name in enumerate(types):patient[name+'_fraction']=fractions[:,k]
for j,target in enumerate(targets):patient[target+'_observed']=observed[:,j];patient[target+'_fixed_composition']=fixed[:,j]
patient.to_csv(OUT/'results/PBMC_patient_composition_and_scores.csv',index=False)
pd.DataFrame({'cell_identity':types,'reference_healthy_fraction':pref}).to_csv(OUT/'results/PBMC_fixed_reference_composition.csv',index=False)
composition=[];rng=np.random.default_rng(20261113)
for endpoint,case,control in [('RSV_vs_Healthy',['Mild RSV','Moderate RSV','Severe RSV'],['Healthy']),('Severe_vs_Mild',['Severe RSV'],['Mild RSV'])]:
    ia=np.flatnonzero(np.isin(conditions,case));ib=np.flatnonzero(np.isin(conditions,control));boot_observed=[];boot_fixed=[]
    for _ in range(2000):
        aa=rng.choice(ia,len(ia),replace=True);bb=rng.choice(ib,len(ib),replace=True);hh=bb if endpoint=='RSV_vs_Healthy' else rng.choice(healthy,len(healthy),replace=True);pr=fractions[hh].mean(axis=0);sf=np.einsum('k,ikt->it',pr,cube);boot_observed.append(observed[aa].mean(axis=0)-observed[bb].mean(axis=0));boot_fixed.append(sf[aa].mean(axis=0)-sf[bb].mean(axis=0))
    bo=np.array(boot_observed);bf=np.array(boot_fixed)
    for j,target in enumerate(targets):
        for label,matrix,boots in [('Observed composition',observed,bo),('Fixed healthy composition',fixed,bf)]:
            va=matrix[ia,j];vb=matrix[ib,j]
            if not np.isfinite(np.r_[va,vb]).all():continue
            r=infer(va,vb);low,high=np.quantile(boots[:,j],[.025,.975]);composition.append(dict(endpoint=endpoint,score=target,model=label,case_units=len(ia),control_units=len(ib),estimate=r['estimate'],lower=low,upper=high,interval='95% stratified-patient bootstrap;2000 draws',P=r['P'],welch_lower=r['lower'],welch_upper=r['upper'],four_lineage_population='B/T/NK/Monocyte',minimum_four_lineage_fraction=float(patient.four_lineage_fraction.min())))
        diff=(observed[ia,j]-fixed[ia,j]).mean()-(observed[ib,j]-fixed[ib,j]).mean();lo,hi=np.quantile((bo-bf)[:,j],[.025,.975]);composition.append(dict(endpoint=endpoint,score=target,model='Observed minus fixed effect; descriptive',case_units=len(ia),control_units=len(ib),estimate=diff,lower=lo,upper=hi,interval='95% joint stratified-patient bootstrap',P=np.nan,four_lineage_population='B/T/NK/Monocyte'))
pd.DataFrame(composition).to_csv(OUT/'results/PBMC_composition_standardization.csv',index=False)

# Fixed-gene contribution descriptions are explanatory follow-up, not a new gene-set selection.
references=pd.read_csv(OUT/'data/gene_reference_parameters.csv');contrib=[];sgn=np.where(core.frozen_direction=='up',1.,-1.);degran=set(sets['Neutrophil degranulation']);outside=set(sets['Outside IFN lists'])
for spec in plan['primary_comparisons']:
    source=spec['source']
    with np.load(OUT/'data'/('native_profiles_'+source+'.npz'),allow_pickle=False) as z:
        gp=scores.set_index('profile_id').loc[z['profile_ids']].reset_index();x=z['mean_log_expression'];detect=z['expressing_cells']/z['cells'][:,None];measured=z['common_measured'];detect[:,~measured]=np.nan
    selected=(gp.view==spec['view'])&(gp.analysis_celltype==spec['celltype'])&gp.unit_resolved&(gp.cells>=30)
    ref=references[references.source_label==source].set_index('human_ensembl').reindex(core.human_ensembl);assert ref.index.is_unique
    variable=ref.reference_variable.to_numpy();zz=np.full_like(x,np.nan);zz[:,variable]=(x[:,variable]-ref.reference_mean.to_numpy()[variable])/ref.reference_SD.to_numpy()[variable]*sgn[variable]
    ai=np.flatnonzero(selected&gp.infection_status.isin(spec['case']));bi=np.flatnonzero(selected&gp.infection_status.isin(spec['control']))
    if spec['design'] in ['within_donor_time_balanced','paired_donors']:
        fa=gp.loc[ai,['analysis_unit','time']].copy();fa['ix']=ai;fb=gp.loc[bi,['analysis_unit','time']].copy();fb['ix']=bi;paired=fa.merge(fb,on=['analysis_unit','time'],suffixes=('_case','_control'));rows=[]
        for unit,g in paired.groupby('analysis_unit'):
            rows.append((available_mean(zz[g.ix_case.to_numpy()]),available_mean(zz[g.ix_control.to_numpy()]),available_mean(detect[g.ix_case.to_numpy()]),available_mean(detect[g.ix_control.to_numpy()])))
    elif spec['design']=='paired_donors':
        aa=gp.loc[ai,['analysis_unit']].copy();aa['ix']=ai;bb=gp.loc[bi,['analysis_unit']].copy();bb['ix']=bi;rows=[]
        for unit in sorted(set(aa.analysis_unit)&set(bb.analysis_unit)):
            ia=aa.loc[aa.analysis_unit==unit,'ix'].to_numpy();ib=bb.loc[bb.analysis_unit==unit,'ix'].to_numpy();rows.append((available_mean(zz[ia]),available_mean(zz[ib]),available_mean(detect[ia]),available_mean(detect[ib])))
    else:
        case_ix=[g.index.to_numpy() for _,g in gp.loc[ai].groupby('analysis_unit')];control_ix=[g.index.to_numpy() for _,g in gp.loc[bi].groupby('analysis_unit')]
        rows=[(available_mean(np.array([available_mean(zz[v]) for v in case_ix])),available_mean(np.array([available_mean(zz[v]) for v in control_ix])),available_mean(np.array([available_mean(detect[v]) for v in case_ix])),available_mean(np.array([available_mean(detect[v]) for v in control_ix])))]
    if len(rows)<(3 if spec['design']!='unpaired_participants' else 1):continue
    casez=available_mean(np.array([r[0] for r in rows]));ctrlz=available_mean(np.array([r[1] for r in rows]));case_detect=available_mean(np.array([r[2] for r in rows]));ctrl_detect=available_mean(np.array([r[3] for r in rows]))
    totaln=int(variable.sum());dn=int(sum(g in degran and v for g,v in zip(core.human_ensembl,variable)))
    for j,r in enumerate(core.itertuples()):contrib.append(dict(comparison_id=spec['id'],source_label=source,cell_identity=spec['celltype'],human_ensembl=r.human_ensembl,display_symbol=r.display_symbol,frozen_direction=r.frozen_direction,feature_measured=bool(measured[j]),scored_variable=bool(variable[j]),signed_gene_effect=casez[j]-ctrlz[j],total_score_contribution=(casez[j]-ctrlz[j])/totaln if variable[j] else np.nan,in_degranulation=r.human_ensembl in degran,degranulation_score_contribution=(casez[j]-ctrlz[j])/dn if r.human_ensembl in degran and variable[j] else np.nan,outside_IFN_lists=r.human_ensembl in outside,case_detection_fraction=case_detect[j],control_detection_fraction=ctrl_detect[j]))
genes=pd.DataFrame(contrib);genes.to_csv(OUT/'results/fixed_gene_contributions.csv',index=False)
primary=pd.read_csv(OUT/'results/primary_cellular_effects.csv');checks=[]
for comparison,g in genes.groupby('comparison_id'):
    for target,col in [('CRRM388','total_score_contribution'),('Neutrophil degranulation','degranulation_score_contribution')]:
        expected=primary[(primary.comparison_id==comparison)&(primary.score==target)].estimate.iloc[0];actual=g[col].sum()
        if np.isfinite(expected):assert abs(expected-actual)<1e-10,(comparison,target,expected,actual);checks.append((comparison,target))
dump(OUT/'audit/cellular_interpretation_checks.json',dict(status='PASS',completed_at=datetime.now(timezone.utc).isoformat(),clinical_participants=36,fixed_composition_lineages=types,reference_fraction_sum=float(pref.sum()),minimum_observed_cell_coverage=float(patient.four_lineage_fraction.min()),patient_bootstraps=2000,gene_contribution_additivity_checks=len(checks),gene_members_changed=False))
print(pd.DataFrame(composition).query('endpoint == "RSV_vs_Healthy" and score in ["CRRM388","Outside IFN lists","Neutrophil degranulation"]')[['score','model','estimate','lower','upper']].to_string(index=False),flush=True)
~~~~~~~~

### analysis/Result4_analysis/scripts/07_measurement_robustness.py

<!-- source-file {"path":"results/04_cellular_localization/analysis/Result4_analysis/scripts/07_measurement_robustness.py","bytes":8564,"sha256":"20ee739a6c8f32d5022331c4c607a1b797e35c8c7c3fb5f8d6a1046facbd3dd5"} -->
~~~~~~~~python
import os
from pathlib import Path
from datetime import datetime,timezone
import ast,hashlib,json
from itertools import combinations
from math import comb
import h5py,numpy as np,pandas as pd
from scipy import sparse,stats

OUT=Path(__file__).resolve().parents[1];RESOURCE=Path(os.environ['CRRM_RESOURCE_ROOT']);META=RESOURCE/'DATA/curated_metadata'
plan=json.loads((OUT/'parameters/analysis_plan_v1.json').read_text());core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv');sets=json.loads((OUT/'parameters/score_gene_sets.json').read_text());scores=pd.read_csv(OUT/'results/profile_scores.csv');membership=pd.read_parquet(OUT/'data/profile_row_membership.parquet');refs=pd.read_csv(OUT/'data/gene_reference_parameters.csv');permutation_cache={}
src=(OUT/'scripts/04_score_and_test_profiles.py').read_text();tree=ast.parse(src)
for name in ['unpaired_allocations','infer','contrast_rows','bh']:
 node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name==name);exec(ast.get_source_segment(src,node))
amendment=OUT/'parameters/measurement_robustness_amendment.json'
if not amendment.exists():amendment.write_text(json.dumps(dict(declared_at=datetime.now(timezone.utc).isoformat(),status='EXPLORATORY_AFTER_PRIMARY_CELLULAR_RESULTS',trigger='Contribution audit identified a substantial PIGR contribution despite detection in fewer than1%of PBMC B cells; evaluate measurement sensitivity uniformly, not a gene-set reconstruction',rank_method='Equal-member signed percentile rank of frozen genes within all commonly measured host features of each unit/cell-type count-pseudobulk; no gene-wise variance scaling',expression_supported='Gene detected in at least10%of cells in at least3 biological units, with conditions/time pooled without selecting contrast sign; same gene z-reference as primary',scope='All eight declared comparisons; original primary estimates and BH8/BH56 families unchanged',outcome_selection=False),indent=2)+'\n')
clarification=OUT/'parameters/measurement_robustness_clarification.json'
if not clarification.exists():
 clarification.write_text(json.dumps(dict(declared_at=datetime.now(timezone.utc).isoformat(),before_inspection_of_measurement_sensitivity_results=True,primary_cellular_results_already_known=True,rank_definition='(average transcriptome rank - 1)/(number of common host features - 1), centered at0.5',source_shared_mask='Union of expression-supported genes across the canonical cell identities already declared for inference in that source; use the SAME mask for all its cell identities, permitting composition sensitivity without cell-specific score definitions',gene_support='>=10% detected cells in >=3 units within any declared canonical identity; same primary gene-Z reference; no new core membership',primary_results_changed=False),indent=2)+'\n')
sign=np.where(core.frozen_direction=='up',1.,-1.);rankframes=[];supportframes=[];supportaudit=[]
for source in ['Berg_ALI','CD1c_DC','Infant_PBMC']:
 dest=OUT/'data'/('pseudobulk_host_counts_'+source+'.npz');gp=scores[scores.source_label==source].sort_values('profile_id').drop(columns=['Up contribution','Down contribution']).copy();gids=gp.profile_id.to_numpy();local={g:i for i,g in enumerate(gids)};mp=membership[membership.source_label==source]
 var=pd.read_parquet(META/'features'/(source+'_var.parquet'));npz=META/'features/gene_availability'/(source+'.npz')
 with np.load(npz,allow_pickle=False) as z:host=var.host_gene_flag.to_numpy(bool)&z['availability'].all(axis=0)
 if dest.exists():
  with np.load(dest,allow_pickle=False) as z:full=z['sum_host_counts'];assert np.array_equal(z['profile_ids'],gids)
 else:
  with h5py.File(RESOURCE/'DATA/expression'/(source+'.h5ad'),'r') as h:
   n,p=map(int,h['X'].attrs['shape']);indptr=h['X/indptr'][:];maps=[]
   for _,mm in mp.groupby('view'):
    ids=np.full(n,-1,dtype=int);ids[mm.expression_row_index.to_numpy()]=[local[g] for g in mm.profile_id];maps.append(ids)
   full=np.zeros((len(gp),int(host.sum())))
   for a in range(0,n,10000):
    b=min(n,a+10000);lo,hi=int(indptr[a]),int(indptr[b]);x=sparse.csr_matrix((h['X/data'][lo:hi],h['X/indices'][lo:hi],indptr[a:b+1]-lo),shape=(b-a,p))[:,host]
    for ids in maps:
     idx=ids[a:b];r=np.flatnonzero(idx>=0)
     if len(r):agg=sparse.csr_matrix((np.ones(len(r)),(idx[r],r)),shape=(len(gp),b-a));full+= (agg@x).toarray()
  np.savez_compressed(dest,sum_host_counts=full,profile_ids=gids)
 hostgenes=var.loc[host,'native_gene_id'].astype(str).str.replace(r'\.\d+$','',regex=True).to_numpy();jmap={g:i for i,g in enumerate(hostgenes)};encoded=np.array([g in jmap for g in core.human_ensembl]);pos=np.flatnonzero(encoded);ix=np.array([jmap[g] for g in core.human_ensembl[encoded]])
 rank=(stats.rankdata(full,axis=1,method='average')-1)/max(full.shape[1]-1,1)-.5
 for target,genes in sets.items():
  selected=encoded&core.human_ensembl.isin(genes).to_numpy();columns=[jmap[g] for g in core.human_ensembl[selected]];gp[target]=np.mean(rank[:,columns]*sign[selected],axis=1) if len(columns)>=5 else np.nan
 rankframes.append(gp)
 with np.load(OUT/'data'/('native_profiles_'+source+'.npz'),allow_pickle=False) as z:mean=z['mean_log_expression'];detect=z['expressing_cells']/z['cells'][:,None]
 original=scores.set_index('profile_id').loc[gids].reset_index().drop(columns=['Up contribution','Down contribution']);r=refs[refs.source_label==source].set_index('human_ensembl').reindex(core.human_ensembl);variable=r.reference_variable.to_numpy();zexpr=np.full_like(mean,np.nan);zexpr[:,variable]=(mean[:,variable]-r.reference_mean.to_numpy()[variable])/r.reference_SD.to_numpy()[variable]*sign[variable]
 source_supported=np.zeros(len(core),dtype=bool)
 primary_types={s['celltype'] for s in plan['primary_comparisons'] if s['source']==source and s['view']=='canonical'}
 for cell in primary_types:
  use=(original.analysis_celltype==cell)&(original.view=='canonical')&original.unit_resolved&(original.cells>=30)
  if source=='Infant_PBMC':use&=original.infection_status.isin(['Healthy','Mild RSV','Moderate RSV','Severe RSV'])
  unitvectors=[np.mean(detect[np.array(list(rows))],axis=0) for _,rows in original.loc[use].groupby('analysis_unit').groups.items()]
  if unitvectors:source_supported|=np.sum(np.array(unitvectors)>=.1,axis=0)>=3
 source_supported&=variable
 for cell,view in original[['analysis_celltype','view']].drop_duplicates().itertuples(index=False,name=None):
  selected=(original.analysis_celltype==cell)&(original.view==view)&original.unit_resolved&(original.cells>=30)
  if source=='Infant_PBMC':selected&=original.infection_status.isin(['Healthy','Mild RSV','Moderate RSV','Severe RSV'])
  unitvectors=[]
  for unit,rows in original.loc[selected].groupby('analysis_unit').groups.items():unitvectors.append(np.mean(detect[np.array(list(rows))],axis=0))
  supported=source_supported
  gg=original[(original.analysis_celltype==cell)&(original.view==view)].copy();rows=gg.index.to_numpy()
  for target,genes in sets.items():
   mask=supported&core.human_ensembl.isin(genes).to_numpy();gg[target]=np.mean(zexpr[rows][:,mask],axis=1) if mask.sum()>=5 else np.nan;supportaudit.append(dict(source_label=source,cell_identity=cell,view=view,score=target,supported_genes=int(mask.sum()),nominal_members=len(genes)))
  supportframes.append(gg)
 print(source,'rank and detection-supported profiles complete',flush=True)
allrank=pd.concat(rankframes,ignore_index=True);allsupport=pd.concat(supportframes,ignore_index=True);allrank.to_csv(OUT/'results/rank_score_profiles.csv',index=False);allsupport.to_csv(OUT/'results/detection_supported_score_profiles.csv',index=False);pd.DataFrame(supportaudit).to_csv(OUT/'results/detection_supported_gene_counts.csv',index=False)
out=[]
for method,data in [('Signed transcriptome rank',allrank),('Common expression-supported genes',allsupport)]:
 scores=data
 for spec in plan['primary_comparisons']:
  for target in ['CRRM388','IFN-list overlap','Outside IFN lists','Neutrophil degranulation','Degranulation without LCN2']:
   row,_=contrast_rows(spec,target);row['measurement_method']=method;row['status_of_analysis']='Exploratory measurement sensitivity; original primary analyses retained';out.append(row)
result=pd.DataFrame(out)
for (_,target),ix in result.groupby(['measurement_method','score']).groups.items():result.loc[ix,'descriptive_BH8_P']=bh(result.loc[ix,'P'])
result.to_csv(OUT/'results/measurement_method_sensitivities.csv',index=False)
print(result[(result.score=='CRRM388')][['comparison_id','measurement_method','estimate','P','descriptive_BH8_P','status']].to_string(index=False),flush=True)
~~~~~~~~

### analysis/Result4_analysis/scripts/08_finalize_cellular_evidence.py

<!-- source-file {"path":"results/04_cellular_localization/analysis/Result4_analysis/scripts/08_finalize_cellular_evidence.py","bytes":4524,"sha256":"0eac12cc99c49da510e056744014141dfd4bcd950b59128c8485778f6b7d7d93"} -->
~~~~~~~~python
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

~~~~~~~~

### analysis/Result4_descriptive_analysis/scripts/extract_profiles.py

<!-- source-file {"path":"results/04_cellular_localization/analysis/Result4_descriptive_analysis/scripts/extract_profiles.py","bytes":4955,"sha256":"103b43160132d874048591ef388163bdba04657d3eb9c40472949fa32b97fd8a"} -->
~~~~~~~~python
import os
from pathlib import Path
from datetime import datetime,timezone
import json,time
import h5py,numpy as np,pandas as pd
from scipy import sparse

OUT=Path(__file__).resolve().parents[1];RESOURCE=Path(os.environ['CRRM_RESOURCE_ROOT']);META=RESOURCE/'DATA/curated_metadata'
plan=json.loads((OUT/'parameters/analysis_plan_v1.json').read_text());assert plan['status']=='FROZEN_BEFORE_NEW_CRRM388_SCORING'
core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv');groups=pd.read_csv(OUT/'data/profile_metadata.csv');members=pd.read_parquet(OUT/'data/profile_row_membership.parquet')
receipts=[]
for label in sorted(members.source_label.unique()):
    start=time.monotonic();dest=OUT/'data'/('native_profiles_'+label+'.npz');gp=groups[groups.source_label==label].sort_values('profile_id');groupids=gp.profile_id.to_numpy();global_to_local={g:i for i,g in enumerate(groupids)}
    mp=members[members.source_label==label];var=pd.read_parquet(META/'features'/(label+'_var.parquet'));index={x:i for i,x in enumerate(var.native_gene_id.astype(str).str.replace(r'\.\d+$','',regex=True))}
    feature_indices=np.array([index.get(g,-1) for g in core.human_ensembl],dtype=np.int64);mask_path=META/'features/gene_availability'/(label+'.npz')
    if not mask_path.exists():mask_path=RESOURCE/'DATA/features/gene_availability'/(label+'.npz')
    with np.load(mask_path,allow_pickle=False) as z:
        av=z['availability'].all(axis=0);measured=np.array([i>=0 and av[i] for i in feature_indices])
    positions=np.flatnonzero(measured);target_cols=feature_indices[positions];host=var.host_gene_flag.to_numpy(dtype=bool)
    path=RESOURCE/'DATA/expression'/(label+'.h5ad')
    if dest.exists():
        old=json.loads(dest.with_suffix('.json').read_text());assert old['status']=='PASS' and old['plan_declared_at']==plan['declared_at'];receipts.append(old);print(label,'existing verified extraction',flush=True);continue
    with h5py.File(path,'r') as h:
        n,p=map(int,h['X'].attrs['shape']);indptr=h['X/indptr'][:]
        memberships=[]
        for view,vs in mp.groupby('view',sort=False):
            ids=np.full(n,-1,dtype=np.int32);ids[vs.expression_row_index.to_numpy()]=[global_to_local[g] for g in vs.profile_id];memberships.append(ids)
        sums=np.zeros((len(gp),len(core)));raw_sums=np.zeros_like(sums);detected=np.zeros_like(sums);counts=np.zeros(len(gp),dtype=np.int64);host_sums=np.zeros(len(gp));log_host_sums=np.zeros(len(gp));zero_library=0
        for a in range(0,n,10000):
            b=min(a+10000,n);lo,hi=int(indptr[a]),int(indptr[b]);x=sparse.csr_matrix((h['X/data'][lo:hi],h['X/indices'][lo:hi],indptr[a:b+1]-lo),shape=(b-a,p));total=np.asarray(x.sum(axis=1) if host.all() else x[:,host].sum(axis=1)).ravel().astype(float);valid=total>0;zero_library+=int((~valid).sum())
            selected=x[:,target_cols].toarray().astype(float);log=np.zeros_like(selected);np.divide(10000*selected,total[:,None],out=log,where=valid[:,None]);np.log1p(log,out=log)
            for mem in memberships:
                ids=mem[a:b];ok=(ids>=0)&valid;rows=np.flatnonzero(ok)
                if not len(rows):continue
                agg=sparse.csr_matrix((np.ones(len(rows)),(ids[rows],rows)),shape=(len(gp),b-a))
                sums[:,positions]+=agg@log;raw_sums[:,positions]+=agg@selected;detected[:,positions]+=agg@(selected>0).astype(float)
                counts+=np.bincount(ids[rows],minlength=len(gp));host_sums+=np.bincount(ids[rows],weights=total[rows],minlength=len(gp));log_host_sums+=np.bincount(ids[rows],weights=np.log1p(total[rows]),minlength=len(gp))
            if a==0 or b==n or (b%100000==0):print(label,b,'/',n,'cells;',round(time.monotonic()-start,1),'seconds',flush=True)
        assert zero_library==0,(label,zero_library)
        assert np.array_equal(counts,gp.cells.to_numpy()),label
        means=sums/counts[:,None];means[:,~measured]=np.nan
        np.savez_compressed(dest,profile_ids=groupids,mean_log_expression=means,sum_native_counts=raw_sums,expressing_cells=detected,cells=counts,host_counts=host_sums,mean_log_host_depth=log_host_sums/counts,common_measured=measured,human_ensembl=core.human_ensembl.to_numpy(dtype=str))
        receipt=dict(status='PASS',source=label,physical_cells=n,profile_rows=len(gp),mean_expression_dimensions=list(means.shape),common_measured_core_genes=int(measured.sum()),zero_host_library_cells=zero_library,plan_declared_at=plan['declared_at'],completed_at=datetime.now(timezone.utc).isoformat(),wall_seconds=time.monotonic()-start)
        dest.with_suffix('.json').write_text(json.dumps(receipt,indent=2)+'\n');receipts.append(receipt)
(OUT/'audit/expression_extraction_receipt.json').write_text(json.dumps(dict(status='PASS',human_sources=len(receipts),physical_human_cells=sum(r['physical_cells'] for r in receipts),sources=receipts,original_counts_rewritten=False),indent=2)+'\n')
print('COMPLETE:',sum(r['physical_cells'] for r in receipts),'physical human cells',flush=True)
~~~~~~~~

### analysis/Result4_descriptive_analysis/scripts/score_source_profiles.py

<!-- source-file {"path":"results/04_cellular_localization/analysis/Result4_descriptive_analysis/scripts/score_source_profiles.py","bytes":4270,"sha256":"c70a9b4d3a7b5e1796bd50b5c0fd8cc20acf5addbbc80da47799ea2a3118ca01"} -->
~~~~~~~~python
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

~~~~~~~~

### analysis/Result4_descriptive_analysis/scripts/summarize_atlas.py

<!-- source-file {"path":"results/04_cellular_localization/analysis/Result4_descriptive_analysis/scripts/summarize_atlas.py","bytes":1894,"sha256":"f6368302f8bcf527180836c19c68c797ccb6a6f479846cdeecf732fe997653e0"} -->
~~~~~~~~python
"""Summarize the original source-by-lineage atlas score footprint."""

from pathlib import Path
import pandas as pd

OUT = Path(__file__).resolve().parents[1]
scores = pd.read_csv(OUT / 'results/profile_scores.csv')
source = OUT.parent / 'Result4_analysis' / 'data/atlas_cell_metadata.parquet'
cellmeta = pd.read_parquet(source, columns=['species_namespace','identity_level2','source_label'])

human=cellmeta[cellmeta.species_namespace.eq('human')].copy()
mapping={'Epithelial_cell':'Epithelial','Monocyte':'Myeloid','Macrophage':'Myeloid','Dendritic_cell':'Myeloid','Neutrophil':'Myeloid','B_cell':'B','Plasma_cell':'B','T_cell':'T / NK','NK_cell':'T / NK','Fibroblast':'Stromal','Endothelial_cell':'Stromal','Smooth_muscle_cell':'Stromal','Pericyte':'Stromal','Mural_cell':'Stromal','Mesothelial_cell':'Stromal','Stromal_unresolved':'Stromal'}
human['display_lineage']=human.identity_level2.astype(str).map(mapping).fillna('Other')
footprint=human.groupby(['source_label','display_lineage'],observed=True).size().rename('cells').reset_index()
assert footprint.cells.sum()==2119831
footprint.to_csv(OUT/'results/atlas_human_lineage_footprint.csv',index=False)
localization=scores[scores.view.eq('canonical')&scores.cells.ge(30)].copy()
localization['display_lineage']=localization.analysis_celltype.map(mapping).fillna('Other')
# Equal unit within component; equal component within source. These are descriptive
# relative expression summaries across heterogeneous contexts, not infection effects.
unitmeans=localization.groupby(['source_label','study_id','analysis_unit','display_lineage'])['CRRM388'].mean()
studymeans=unitmeans.groupby(['source_label','study_id','display_lineage']).mean()
sourcemeans=studymeans.groupby(['source_label','display_lineage']).mean().rename('relative_CRRM388').reset_index()
sourcemeans.to_csv(OUT/'results/atlas_source_relative_localization.csv',index=False)
~~~~~~~~

