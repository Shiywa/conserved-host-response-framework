# 3.6 Host perturbations

Figures 6 and S7. Table S7.

## Figure generation

### figures/figure_06_and_s07.py

<!-- source-file {"path":"results/06_host_perturbations/figures/figure_06_and_s07.py","bytes":14974,"sha256":"db2672b727112cbbaf961036f0c3ddc79a90fb6f643bde76c373809fc6ff3990"} -->
~~~~~~~~python
"""Polish r2 figure labels/layout only; no manuscript, scoring, testing or FDR changes."""
from pathlib import Path
import json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap
from matplotlib.text import Text

OUT=Path(__file__).resolve().parents[1];F=OUT/'figures';TAG='CRRM452';FS=8.2;WIDTH=210
plt.rcParams.update({'font.family':'Arial','font.size':FS,'axes.labelsize':FS,'xtick.labelsize':FS,'ytick.labelsize':FS,'legend.fontsize':FS,'legend.title_fontsize':FS,'axes.titlesize':FS,'axes.linewidth':.5,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2,'ytick.major.size':2,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
TEAL='#287D8E';ORANGE='#D7813D';BLUE='#486F9A';PURPLE='#81649A';GRAY='#777777'
E=pd.read_csv(OUT/'results/score_effects.csv');S=pd.read_csv(OUT/'results/profile_scores.csv');C=pd.read_csv(OUT/'results/mouse_identity_composition_effects.csv');A=pd.read_csv(OUT/'results/clinical_gene_alignment.csv');G=pd.read_csv(OUT/'results/clinical_gene_alignment_points.csv');O=pd.read_csv(OUT/'results/member_omission_ranges.csv');TH=pd.read_csv(OUT/'results/threshold_sensitivities.csv')
branches=['IFN-alpha','IFN-gamma','TNF / NF-kB','TLR signaling','Neutrophil degranulation','RTK signaling','Microtubule']
bn=['IFN-α','IFN-γ','TNF/NF-κB','TLR','Granule annotation','RTK (down-directed)','Microtubule (down-directed)']
lineages=['Epithelial_cell','Endothelial_cell','Fibroblast','Mural_cell','Monocyte','Macrophage','Dendritic_cell','Neutrophil','B_cell','T_cell','NK_cell']
ln=['Epithelium','Endothelium','Fibroblasts','Mural cells','Monocytes','Macrophages','DCs','Neutrophils','B cells','T cells','NK cells']
relative=['TNF / NF-kB minus IFN-list overlap','Neutrophil degranulation minus IFN-list overlap','TNF / NF-kB outside IFN lists minus IFN-list overlap','Neutrophil degranulation outside IFN lists minus IFN-list overlap']
payload={'revision':TAG,'statistics_recomputed':False,'main':{},'supplement':{},'panel_mapping':{'6A':'old6A','6B':'old6B','6C':'old6C','6D':'old6D_epithelium + oldS7C','S7A':'oldS7A','S7B':'old6D_all11lineages','S7C':'oldS7B_rank_only','S7D':'oldS7D','S7E':'old6E','removed':'old6F manuscript-summary boxes'}}
def dump(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False,default=lambda a:a.item() if isinstance(a,np.generic) else str(a))+'\n')
def new(height,label):
    fig=plt.figure(figsize=(WIDTH/25.4,height/25.4));fig._mm_height=height;fig.text(204/WIDTH,1-2/height,'Liu et al. '+label,ha='right',va='top',fontsize=12);return fig
def ax(fig,x,y,w,h,gid):
    a=fig.add_axes([x/WIDTH,1-(y+h)/fig._mm_height,w/WIDTH,h/fig._mm_height]);a.set_gid(gid);return a
def letter(fig,label,x,y):fig.text(x/WIDTH,1-y/fig._mm_height,label,fontsize=12,fontweight='bold',va='top')
def clean(a):a.spines[['top','right']].set_visible(False)
def zero(a):a.axvline(0,color=GRAY,lw=.55,zorder=0)
def get(key,score='CRRM388',method='Primary'):
    x=E[E.key.eq(key)&E.score.eq(score)&E.method.eq(method)&E.scope.eq('Intervention')];assert len(x)==1;return x.iloc[0]
def ef(a,r,y,color=TEAL,marker='o',q='adjusted_P'):
    if not np.isfinite(r.estimate):return
    h=a.errorbar(r.estimate,y,xerr=[[r.estimate-r.lower],[r.upper-r.estimate]],fmt=marker,ms=3.3,color=color,mfc=color if r[q]<.05 else 'white',mec=color,mew=.75,elinewidth=.75,capsize=1.4)
    h.lines[0].set_gid(str(r.get('test_id',r.get('method','')))+'|'+str(r.get('score','')))
def rec(key,value,supp=False):payload['supplement' if supp else 'main'][key]=value
def score_legend(a,anchor=(1.02,1.04)):
    a.legend([Line2D([],[],marker=m,color=c,ls='',ms=3.3) for c,m in [('black','D'),(PURPLE,'o'),(TEAL,'s')]],['Total','IFN overlap','Outside IFN lists'],frameon=False,ncol=3,loc='lower right',bbox_to_anchor=anchor,borderpad=0,handlelength=.7,handletextpad=.25,columnspacing=.6)
def component_groups(a):
    """One heading per two-row block; use existing row order and colors."""
    a.set(yticks=[0,1,3,4],
          yticklabels=['TNF/NF-κB','Granule annotation']*2,
          ylim=(4.65,-1.15))
    a.axhline(1.65,color='#bbbbbb',lw=.5)
    # Headings sit in otherwise empty inter-row bands inside the widened plot.
    for y,label in [(-.8,'Original subsets'),(2.2,'Shared IFN members removed')]:
        a.text(.015,y,label,transform=a.get_yaxis_transform(),
               ha='left',va='center',fontweight='bold',zorder=4,
               bbox=dict(facecolor='white',edgecolor='none',pad=.6))
def save(fig,stem):
    fig.canvas.draw();ren=fig.canvas.get_renderer();off=set();boxes=[];clipped=[];artists={}
    for a in fig.axes:
        for axis in [a.xaxis,a.yaxis]:
            lo,hi=sorted(axis.get_view_interval())
            for t in axis.get_major_ticks():
                if not lo-1e-8<=t.get_loc()<=hi+1e-8:off.update([id(t.label1),id(t.label2)])
        artists[a.get_gid()]=dict(xlim=list(a.get_xlim()),ylim=list(a.get_ylim()),lines=[dict(gid=l.get_gid(),x=np.asarray(l.get_xdata()).tolist(),y=np.asarray(l.get_ydata()).tolist(),marker=l.get_marker(),mfc=str(l.get_markerfacecolor())) for l in a.lines],intervals=[[np.asarray(v).tolist() for v in c.get_segments()] for c in a.collections if hasattr(c,'get_segments')],scatters=[np.asarray(c.get_offsets()).tolist() for c in a.collections if type(c).__name__=='PathCollection'],meshes=[np.asarray(c.get_array()).tolist() for c in a.collections if type(c).__name__=='QuadMesh'])
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text() or id(t) in off:continue
        b=t.get_window_extent(ren);boxes.append(dict(text=t.get_text(),size_pt=t.get_fontsize(),bbox_px=[b.x0,b.y0,b.x1,b.y1]))
        assert t.get_fontsize()*180/WIDTH>=6.99,('Small at180mm',t.get_text())
        if b.x0<-.5 or b.y0<-.5 or b.x1>fig.bbox.width+.5 or b.y1>fig.bbox.height+.5:clipped.append(t.get_text())
    assert not clipped,(stem,clipped)
    for ext in ['pdf','svg','png']:fig.savefig(F/(stem+'.'+ext),dpi=600)
    dump(F/(stem+'_layout.json'),dict(width_mm=WIDTH,height_mm=fig._mm_height,ordinary_pt=FS,effective_pt_at180mm=FS*180/WIDTH,panel_pt=12,identifier_pt=12,text_boxes=boxes,clipped=clipped,artists=artists,axes=[dict(id=a.get_gid(),position=a.get_position().bounds) for a in fig.axes]))
    plt.close(fig);print('Exported',stem,flush=True)

# Four main panels: three views of BRD4 response and one combined late-lung diagnostic.
fig=new(155,'Fig6');letter(fig,'A',4,10);a=ax(fig,18,18,53,29,'6A');rr=[];rng=np.random.default_rng(13)
for i,(group,col) in enumerate([('Uninfected baseline',GRAY),('RSV',ORANGE),('RSV + BRD4i',TEAL)]):
    g=S[S.source.eq('BRD4_hSAEC')&S.method.eq('Primary')&S.group.eq(group)]
    a.scatter(i+rng.uniform(-.12,.12,4),g.CRRM388,s=14,c=col,lw=0,zorder=3);a.plot([i-.20,i+.20],[g.CRRM388.mean()]*2,color=col,lw=1.2)
    rr.append(dict(group=group,n=len(g),units=g.unit.tolist(),values=g.CRRM388.tolist()))
a.axhline(0,color='#aaaaaa',lw=.5);a.set(xticks=[0,1,2],xticklabels=['Uninfected\nbaseline, 0 h','RSV\n24 h','RSV + ZL0454\n24 h'],ylabel='CRRM score (gene-z)',xlim=(-.5,2.55),ylim=(-.94,1.05));clean(a)
a.text(.02,1.05,'4 published culture replicates per group',transform=a.transAxes,ha='left',va='bottom');a.plot([1,1,2,2],[.82,.88,.88,.82],color='black',lw=.6);a.text(1.5,.89,'*',ha='center',va='bottom');rec('6A',dict(groups=rr,intervention=get('BRD4_Airway').to_dict()))

letter(fig,'B',108,10);a=ax(fig,145,18,57,36,'6B');rr=[]
for i,target in enumerate(branches+['IFN-list overlap','Outside IFN lists']):
    r=get('BRD4_Airway',target);ef(a,r,i,TEAL if i<7 else PURPLE);rr.append(r.to_dict())
a.axhline(6.5,color='#aaaaaa',lw=.5);zero(a);clean(a);a.set(yticks=range(9),yticklabels=bn+['IFN-list overlap','Outside IFN lists'],ylim=(8.6,-.6),xlabel='BRD4i − RSV (gene-z)',xlim=(-1.6,.2),xticks=[-1.5,-1,-.5,0]);rec('6B',rr)
a.legend([Line2D([],[],marker='o',color=TEAL,ls='',ms=3.3),Line2D([],[],marker='o',color=TEAL,mfc='white',ls='',ms=3.3)],['BH < 0.05','BH ≥ 0.05'],frameon=False,ncol=2,loc='lower right',bbox_to_anchor=(1.02,1.04),borderpad=0,handlelength=.7,handletextpad=.3,columnspacing=.8)

letter(fig,'C',4,72);a=ax(fig,42,88,60,45,'6C');rr=[]
for i,(y,t) in enumerate(zip([0,1,3,4],relative)):
    r=get('BRD4_Airway',t);ef(a,r,y,BLUE if i<2 else TEAL);rr.append(r.to_dict())
component_groups(a);zero(a);clean(a);a.set(xlabel='Effect difference vs IFN overlap\n(gene-z)',xlim=(-.25,.60),xticks=[-.2,0,.2,.4,.6]);a.text(.5,1.09,'Positive = smaller decrease',transform=a.transAxes,ha='center',va='bottom');rec('6C',rr)

letter(fig,'D',108,72);a=ax(fig,148,88,54,45,'6D');rr=[]
methods=['Original epithelial compartment','Exclude flagged mixed cluster','Three-type observed composition','Three-type fixed healthy composition']
for i,method in enumerate(methods):
    for off,target,col,marker in [(-.2,'CRRM388','black','D'),(0,'IFN-list overlap',PURPLE,'o'),(.2,'Outside IFN lists',TEAL,'s')]:
        if i==0:r=get('RelA_Epithelial_cell',target).copy();r['display_family']='BH12' if target=='CRRM388' else 'BH24';qcol='adjusted_P'
        else:r=C[C.method.eq(method)&C.score.eq(target)].iloc[0].copy();r['display_family']='BH9';qcol='adjusted_P_BH9'
        ef(a,r,i+off,col,marker,q=qcol);rr.append(dict(**r.to_dict(),row_scope=method,display_adjusted_P=r[qcol],display_q_column=qcol))
a.axhline(.5,color='#888888',lw=.7,ls='--');zero(a);clean(a)
a.set(yticks=range(4),yticklabels=['Original compartment','Mixed cluster excluded','Three subtypes: observed','Three subtypes: fixed'],ylim=(3.7,-.7),xlim=(-.20,.26),xticks=[-.15,0,.15],xlabel='RelA CKO − RSV vehicle, day 21\n(gene-z; 4 vs 3 lung samples)');score_legend(a,anchor=(1.02,1.055));rec('6D',rr)
save(fig,'Figure6_'+TAG)

# One supplement with complete checks, full lineages, rank-only component tests,
# omission ranges, and all three original clinical gene-effect scatterplots.
fig=new(258,'FigS7');letter(fig,'A',4,10);a=ax(fig,51,21,151,43,'S7A');keys=['BRD4_Airway']+['RelA_'+ct for ct in lineages];methods=['Primary','Rank','Exact test','Minimum15cells','Minimum50cells','Detection-supported','Abundance rescaling'];matrix=np.full((12,7),np.nan);rr=[]
for i,key in enumerate(keys):
    for j,method in enumerate(methods):
        if method.startswith('Minimum'):
            if key.startswith('BRD4'):continue
            r=TH[TH.key.eq(key)&TH.score.eq('CRRM388')&TH.method.eq(method)].iloc[0]
        else:r=get(key,method='Primary' if method=='Exact test' else method)
        if not np.isfinite(r.estimate):continue
        q=r.exact_adjusted_P if method=='Exact test' else r.adjusted_P
        matrix[i,j]=np.sign(r.estimate)*(1 if q<.05 else .35);rr.append(dict(key=key,method=method,estimate=r.estimate,adjusted_P=q))
a.pcolormesh(np.arange(8)-.5,np.arange(13)-.5,np.ma.masked_invalid(matrix),cmap=ListedColormap([BLUE,'#c7d6e5','white','#e7cfb7',ORANGE]),vmin=-1,vmax=1,shading='flat')
for i in range(12):
    for j in range(7):
        if not np.isfinite(matrix[i,j]):a.text(j,i,'—',ha='center',va='center',color=GRAY)
        elif abs(matrix[i,j])==1:a.text(j,i,'*',ha='center',va='center',color='white')
a.set(xlim=(-.5,6.5),ylim=(11.5,-.5),yticks=range(12),yticklabels=['Human BRD4i']+['Mouse: '+n for n in ln],xticks=range(7),xticklabels=['Gene-z','Rank','Exact\npermutation','≥15 cells','≥50 cells','Detection-\nsupported','TPM\nrescaling']);a.tick_params(length=0)
for y in [.5,1.5]:a.axhline(y,color='#555555',lw=.7 if y==.5 else .5)
a.legend([Patch(color=BLUE),Patch(color=ORANGE),Line2D([],[],marker='*',color=GRAY,ls='',ms=4),Line2D([],[],color=GRAY,lw=.7)],['Lower','Higher','BH < 0.05','Unavailable / inapplicable'],frameon=False,ncol=4,loc='lower right',bbox_to_anchor=(1.01,1.055),borderpad=0,handlelength=.7,handletextpad=.3,columnspacing=1);rec('S7A',dict(matrix=matrix.tolist(),rows=rr,keys=keys,methods=methods),True)

letter(fig,'B',4,82);a=ax(fig,41,94,61,68,'S7B');rr=[]
for i,ct in enumerate(lineages):
    for off,target,col,marker in [(-.20,'CRRM388','black','D'),(0,'IFN-list overlap',PURPLE,'o'),(.20,'Outside IFN lists',TEAL,'s')]:
        r=get('RelA_'+ct,target);ef(a,r,i+off,col,marker);rr.append(r.to_dict())
zero(a);clean(a);a.set(yticks=range(11),yticklabels=ln,ylim=(10.7,-.7),xlabel='RelA CKO − RSV vehicle, day 21\n(gene-z; same 4 vs 3 lung samples)',xlim=(-.9,.6),xticks=[-.8,-.4,0,.4]);score_legend(a);rec('S7B',rr,True)

letter(fig,'C',113,82);a=ax(fig,148,94,54,38,'S7C');rr=[]
for i,(y,t) in enumerate(zip([0,1,3,4],relative)):
    r=get('BRD4_Airway',t,'Rank');ef(a,r,y,BLUE if i<2 else TEAL);rr.append(r.to_dict())
component_groups(a);zero(a);clean(a)
# Preserve the exact r2 auto-range; add a readable positive tick within it.
rank_xlim=(min(-.06,min(i['lower'] for i in rr)-.004),max(.033,max(i['upper'] for i in rr)+.004))
a.set(xlabel='Effect difference vs IFN overlap\n(percentile-rank units)',
      xlim=rank_xlim,xticks=[-.05,-.025,0,.025]);rec('S7C',rr,True)

letter(fig,'D',113,145);rr=[]
for j,(key,x,w,col,label) in enumerate([('BRD4_Airway',136,26,TEAL,'Human BRD4i'),('RelA_Epithelial_cell',178,24,ORANGE,'Mouse epithelium')]):
    a=ax(fig,x,157,w,18,'S7D_'+str(j))
    for i,target in enumerate(['CRRM388','Neutrophil degranulation']):
        g=O[O.key.eq(key)&O.score.eq(target)];full=float(g.estimate.iloc[0]);lo=float(g.omission_min.iloc[0]);hi=float(g.omission_max.iloc[0]);a.plot([lo,hi],[i,i],color=col,lw=2);a.plot(full,i,'D',color='black',ms=3.3);rr.append(dict(key=key,score=target,full=full,minimum=lo,maximum=hi,gene_omissions=int(g.members.iloc[0])))
    clean(a);a.set(yticks=[0,1],yticklabels=['Total','Granule'] if j==0 else [],ylim=(1.5,-.5),xlabel='Gene-z effect\nInfluence range');a.locator_params(axis='x',nbins=3);a.text(.5,1.04,label,transform=a.transAxes,ha='center',va='bottom')
rec('S7D',rr,True)

letter(fig,'E',4,195);rr=[]
for j,(key,x,label) in enumerate([('GSE246622_Severe_Mild',18,'Whole blood: Severe−Mild'),('GSE69606_Severe_Mild',85,'PBMC: Severe−Mild'),('GSE69606_Recovery_Acute',152,'PBMC: Recovery−Acute')]):
    a=ax(fig,x,207,50,32,'S7E_'+str(j));g=G[G.clinical_contrast.eq(key)];r=A[A.clinical_contrast.eq(key)].iloc[0]
    a.scatter(g.clinical_log_effect,g.intervention_log_effect,c=GRAY,s=10,lw=0,alpha=.85);a.axhline(0,color='#aaaaaa',lw=.5);a.axvline(0,color='#aaaaaa',lw=.5);clean(a);a.set(xlabel=label+'\nLog-expression difference',ylim=(-6.7,1.5));a.locator_params(axis='x',nbins=3);a.set_yticks([-6,-3,0])
    if j==0:a.set_ylabel('BRD4i − RSV\nLog-expression difference')
    a.text(.02,1.04,'n = '+str(r.members)+' genes\nρ = '+f'{r.rho:.2f}'+'; BH P = '+f'{r.adjusted_P_BH3:.2f}',transform=a.transAxes,ha='left',va='bottom');rr.append(dict(statistic=r.to_dict(),points=g.to_dict('records')))
rec('S7E',rr,True);save(fig,'FigureS7_'+TAG)
dump(OUT/'audit'/f'figure_payload_{TAG}.json',payload)
~~~~~~~~

## Analysis and supplementary workflows

### analysis/Result6_analysis/parameters/analysis_plan_v1.json

<!-- source-file {"path":"results/06_host_perturbations/analysis/Result6_analysis/parameters/analysis_plan_v1.json","bytes":8564,"sha256":"89e02ce2cf6b497cbb1ba1363ec78f3830f884014a8c56bbdc29f3fbbe9d0bfc"} -->
~~~~~~~~json
{
  "version": "host_perturbation_r1",
  "declared_at": "2026-11-13T15:17:29.744674+00:00",
  "status": "FROZEN_BEFORE_NEW_CRRM388_SCORING",
  "objective": "Test perturbation responsiveness and direct component differences within frozen CRRM388; use clinical associations as a separate cross-context comparison",
  "design": {
    "human": "12 independent experimental replicates, not 12 donors; unpaired 4 vs 4 intervention comparison. Baseline deposited as 0h; no uninfected drug arm. No intervention-by-infection interaction or restoration claim.",
    "mouse": "Frozen 84967-cell source, 11 lung source units (4 uninfected vehicle, 3 RSV vehicle, 4 RSV TMX/RelA CKO), day21; no uninfected TMX arm in these transcriptomes. Not an acute replication of the human drug contrast.",
    "missing_mouse_sample": "GSM8842521 / library225 is in GEO but absent from the frozen descriptor; retain existing resource subset without adding a fourth infected control.",
    "human_columns": "Order reconstruction AB1..4 baseline, AB5..8 RSV, AB9..12 RSV+ZL0454; retained as an explicit metadata assumption and corroborated against published marker patterns."
  },
  "normalization": {
    "human": "log2(1+author-deposited normalized abundance/TPM); never DESeq2 on this decimal matrix; all12 profiles form one study-specific gene mean/sample-SD reference.",
    "mouse": "native probe counts -> per-cell log1p(10000*host_counts/total_host_counts) -> mean per animal and canonical lineage; all11 prespecified complete lineages form one shared study reference with equal total weight per animal; population weighted SD, guard1e-8.",
    "rank": "Per-profile signed within-transcriptome average percentile rank; distinct score units; no gene-z/rank effect pooling.",
    "eligibility": "total >=70%388 and >=50% each original direction; branches >=5 and >=50% frozen members; primary mouse >=30 cells/profile and >=3 animals/group; thresholds15/50 are separate checks."
  },
  "frozen_gene_count": 388,
  "directions": {
    "up": 280,
    "down": 108
  },
  "annotations": "Seven original overlapping subsets and original 79/309 IFN-list partition; no new signature or outcome-selected members",
  "primary_lineages": [
    "B_cell",
    "Dendritic_cell",
    "Endothelial_cell",
    "Epithelial_cell",
    "Fibroblast",
    "Macrophage",
    "Monocyte",
    "Mural_cell",
    "NK_cell",
    "Neutrophil",
    "T_cell"
  ],
  "comparisons": [
    {
      "key": "BRD4_Airway",
      "source": "BRD4_hSAEC",
      "celltype": "Airway epithelium",
      "case": "RSV + BRD4i",
      "control": "RSV",
      "context_case": "RSV",
      "context_control": "Uninfected baseline",
      "n_case": 4,
      "n_control": 4
    },
    {
      "key": "RelA_B_cell",
      "source": "RelA_mouse",
      "celltype": "B_cell",
      "case": "RSV RelA CKO",
      "control": "RSV vehicle",
      "context_case": "RSV vehicle",
      "context_control": "Uninfected vehicle",
      "n_case": 4,
      "n_control": 3
    },
    {
      "key": "RelA_Dendritic_cell",
      "source": "RelA_mouse",
      "celltype": "Dendritic_cell",
      "case": "RSV RelA CKO",
      "control": "RSV vehicle",
      "context_case": "RSV vehicle",
      "context_control": "Uninfected vehicle",
      "n_case": 4,
      "n_control": 3
    },
    {
      "key": "RelA_Endothelial_cell",
      "source": "RelA_mouse",
      "celltype": "Endothelial_cell",
      "case": "RSV RelA CKO",
      "control": "RSV vehicle",
      "context_case": "RSV vehicle",
      "context_control": "Uninfected vehicle",
      "n_case": 4,
      "n_control": 3
    },
    {
      "key": "RelA_Epithelial_cell",
      "source": "RelA_mouse",
      "celltype": "Epithelial_cell",
      "case": "RSV RelA CKO",
      "control": "RSV vehicle",
      "context_case": "RSV vehicle",
      "context_control": "Uninfected vehicle",
      "n_case": 4,
      "n_control": 3
    },
    {
      "key": "RelA_Fibroblast",
      "source": "RelA_mouse",
      "celltype": "Fibroblast",
      "case": "RSV RelA CKO",
      "control": "RSV vehicle",
      "context_case": "RSV vehicle",
      "context_control": "Uninfected vehicle",
      "n_case": 4,
      "n_control": 3
    },
    {
      "key": "RelA_Macrophage",
      "source": "RelA_mouse",
      "celltype": "Macrophage",
      "case": "RSV RelA CKO",
      "control": "RSV vehicle",
      "context_case": "RSV vehicle",
      "context_control": "Uninfected vehicle",
      "n_case": 4,
      "n_control": 3
    },
    {
      "key": "RelA_Monocyte",
      "source": "RelA_mouse",
      "celltype": "Monocyte",
      "case": "RSV RelA CKO",
      "control": "RSV vehicle",
      "context_case": "RSV vehicle",
      "context_control": "Uninfected vehicle",
      "n_case": 4,
      "n_control": 3
    },
    {
      "key": "RelA_Mural_cell",
      "source": "RelA_mouse",
      "celltype": "Mural_cell",
      "case": "RSV RelA CKO",
      "control": "RSV vehicle",
      "context_case": "RSV vehicle",
      "context_control": "Uninfected vehicle",
      "n_case": 4,
      "n_control": 3
    },
    {
      "key": "RelA_NK_cell",
      "source": "RelA_mouse",
      "celltype": "NK_cell",
      "case": "RSV RelA CKO",
      "control": "RSV vehicle",
      "context_case": "RSV vehicle",
      "context_control": "Uninfected vehicle",
      "n_case": 4,
      "n_control": 3
    },
    {
      "key": "RelA_Neutrophil",
      "source": "RelA_mouse",
      "celltype": "Neutrophil",
      "case": "RSV RelA CKO",
      "control": "RSV vehicle",
      "context_case": "RSV vehicle",
      "context_control": "Uninfected vehicle",
      "n_case": 4,
      "n_control": 3
    },
    {
      "key": "RelA_T_cell",
      "source": "RelA_mouse",
      "celltype": "T_cell",
      "case": "RSV RelA CKO",
      "control": "RSV vehicle",
      "context_case": "RSV vehicle",
      "context_control": "Uninfected vehicle",
      "n_case": 4,
      "n_control": 3
    }
  ],
  "correction_families": {
    "intervention_total": "BH12 across human plus all11 eligible mouse lineages",
    "intervention_branches": "BH84 across7 fixed branches x12 contrasts",
    "intervention_IFN_components": "BH24 across2 components x12 contrasts",
    "intervention_contributions": "BH24 across2 signed contributions x12 contrasts",
    "infection_context": "Separate corresponding BH12/BH84/BH24 families; human baseline time differs as deposited",
    "direct_component_comparisons": "BH24 across (TNF/NFkB minus IFN-list overlap) and (degranulation annotation minus IFN-list overlap), in each of12 intervention contrasts; compare per-profile component differences, not separate significance labels",
    "clinical_gene_alignment": "BH3 across the two frozen Severe-minus-Mild gene vectors and paired recovery-minus-acute vector; exact human treatment-label permutation of 8 profiles (70 allocations), retaining correlated genes as a vector; no gene-as-independent-replicate P values",
    "gene_tests": "BH4656 for388 members x12 intervention contrasts, retaining unavailable tests in denominator",
    "sensitivities": "Each method repeats its corresponding full prespecified family; no best-method selection or reduced displayed-row family"
  },
  "inference": "Unpaired Welch t and pointwise95%t intervals at independent culture/source-animal level; exact whole-unit studentized permutation as corroboration; both-group near-constant signed values <=1e-12 yield P=1, never numerical significance",
  "sensitivities": [
    "Signed transcriptome rank",
    "Human total-abundance rescaling before log",
    "Minimum15/50 mouse cells",
    "Degranulation without LCN2",
    "TNF/degranulation outside IFN lists: direct comparisons to IFN overlap",
    "Every frozen-gene omission influence",
    "Detection-supported member sensitivity for mouse"
  ],
  "clinical_bridge": "Fixed25-member annotation subset only; actual Result3 frozen severe/mild log expression effects; recovery effects reconstructed from the15 previously verified initially moderate/severe participant pairs. Correlation across gene-effect vectors evaluated by intervention-unit permutation. Not transportable clinical intervention efficacy.",
  "interpretation": "Possible broad suppression, selective attenuation, persistence or opposite shifts are all reportable. Outside IFN lists is annotation membership, not IFN independence; degranulation annotation is not measured degranulation activity. Mouse TMX contrast is the intervention-associated result under this design; nonrecombined lineage changes are not cell-autonomous proof."
}
~~~~~~~~

### analysis/Result6_analysis/parameters/declaration_receipt.json

<!-- source-file {"path":"results/06_host_perturbations/analysis/Result6_analysis/parameters/declaration_receipt.json","bytes":173,"sha256":"7e355504c6a0bda426be15fee412a9698adbc9f13453a25710d0374bf738fcdd"} -->
~~~~~~~~json
{
  "declared_at": "2026-11-13T15:17:29.744674+00:00",
  "plan_sha256": "89e02ce2cf6b497cbb1ba1363ec78f3830f884014a8c56bbdc29f3fbbe9d0bfc",
  "new_scores_computed": false
}
~~~~~~~~

### analysis/Result6_analysis/parameters/frozen_mouse_member_projection.csv

<!-- source-file {"path":"results/06_host_perturbations/analysis/Result6_analysis/parameters/frozen_mouse_member_projection.csv","bytes":21326,"sha256":"fd74649a9e6ccebf36b6f4913614fb7ed8d251e952697bd04fa46a9a3e87c23b"} -->
~~~~~~~~csv
human_ensembl,display_symbol,frozen_direction,direction_multiplier,ensembl
ENSG00000001461,NIPAL3,down,-1,ENSMUSG00000028803
ENSG00000001561,ENPP4,up,1,ENSMUSG00000023961
ENSG00000002549,LAP3,up,1,ENSMUSG00000039682
ENSG00000003402,CFLAR,up,1,ENSMUSG00000026031
ENSG00000005001,PRSS22,up,1,ENSMUSG00000045027
ENSG00000005882,PDK2,down,-1,ENSMUSG00000038967
ENSG00000006071,ABCC8,up,1,ENSMUSG00000040136
ENSG00000006468,ETV1,down,-1,ENSMUSG00000004151
ENSG00000008516,MMP25,up,1,ENSMUSG00000023903
ENSG00000011028,MRC2,down,-1,ENSMUSG00000020695
ENSG00000011422,PLAUR,up,1,ENSMUSG00000046223
ENSG00000013374,NUB1,up,1,ENSMUSG00000028954
ENSG00000015475,BID,up,1,ENSMUSG00000004446
ENSG00000021300,PLEKHB1,down,-1,ENSMUSG00000030701
ENSG00000023445,BIRC3,up,1,ENSMUSG00000032000
ENSG00000024422,EHD2,down,-1,ENSMUSG00000074364
ENSG00000024526,DEPDC1,down,-1,ENSMUSG00000028175
ENSG00000025039,RRAGD,down,-1,ENSMUSG00000028278
ENSG00000026103,FAS,up,1,ENSMUSG00000024778
ENSG00000026751,SLAMF7,up,1,ENSMUSG00000038179
ENSG00000027869,SH2D2A,up,1,ENSMUSG00000028071
ENSG00000028137,TNFRSF1B,up,1,ENSMUSG00000028599
ENSG00000028277,POU2F2,up,1,ENSMUSG00000008496
ENSG00000030582,GRN,up,1,ENSMUSG00000034708
ENSG00000033100,CHPF2,up,1,ENSMUSG00000038181
ENSG00000039139,DNAH5,down,-1,ENSMUSG00000022262
ENSG00000042493,CAPG,up,1,ENSMUSG00000056737
ENSG00000042832,TG,up,1,ENSMUSG00000053469
ENSG00000043462,LCP2,up,1,ENSMUSG00000002699
ENSG00000047457,CP,up,1,ENSMUSG00000003617
ENSG00000049246,PER3,down,-1,ENSMUSG00000028957
ENSG00000049249,TNFRSF9,up,1,ENSMUSG00000028965
ENSG00000050730,TNIP3,up,1,ENSMUSG00000044162
ENSG00000053254,FOXN3,down,-1,ENSMUSG00000033713
ENSG00000055118,KCNH2,down,-1,ENSMUSG00000038319
ENSG00000055332,EIF2AK2,up,1,ENSMUSG00000024079
ENSG00000058085,LAMC2,up,1,ENSMUSG00000026479
ENSG00000059378,PARP12,up,1,ENSMUSG00000038507
ENSG00000060491,OGFR,up,1,ENSMUSG00000049401
ENSG00000064012,CASP8,up,1,ENSMUSG00000026029
ENSG00000064787,BCAS1,down,-1,ENSMUSG00000013523
ENSG00000065675,PRKCQ,up,1,ENSMUSG00000026778
ENSG00000068078,FGFR3,down,-1,ENSMUSG00000054252
ENSG00000068079,IFI35,up,1,ENSMUSG00000010358
ENSG00000070018,LRP6,down,-1,ENSMUSG00000030201
ENSG00000070190,DAPP1,up,1,ENSMUSG00000028159
ENSG00000073711,PPP2R3A,down,-1,ENSMUSG00000043154
ENSG00000075426,FOSL2,up,1,ENSMUSG00000029135
ENSG00000077150,NFKB2,up,1,ENSMUSG00000025225
ENSG00000077238,IL4R,up,1,ENSMUSG00000030748
ENSG00000078596,ITM2A,down,-1,ENSMUSG00000031239
ENSG00000082074,FYB1,up,1,ENSMUSG00000022148
ENSG00000083457,ITGAE,down,-1,ENSMUSG00000005947
ENSG00000084110,HAL,up,1,ENSMUSG00000020017
ENSG00000086544,ITPKC,up,1,ENSMUSG00000003752
ENSG00000087074,PPP1R15A,up,1,ENSMUSG00000040435
ENSG00000089692,LAG3,up,1,ENSMUSG00000030124
ENSG00000090339,ICAM1,up,1,ENSMUSG00000037405
ENSG00000091428,RAPGEF4,down,-1,ENSMUSG00000049044
ENSG00000092010,PSME1,up,1,ENSMUSG00000022216
ENSG00000092036,HAUS4,down,-1,ENSMUSG00000022177
ENSG00000092068,SLC7A8,up,1,ENSMUSG00000022180
ENSG00000092295,TGM1,up,1,ENSMUSG00000022218
ENSG00000092964,DPYSL2,down,-1,ENSMUSG00000022048
ENSG00000095752,IL11,up,1,ENSMUSG00000004371
ENSG00000096968,JAK2,up,1,ENSMUSG00000024789
ENSG00000099834,CDHR5,up,1,ENSMUSG00000025497
ENSG00000099998,GGT5,up,1,ENSMUSG00000006344
ENSG00000100902,PSMA6,up,1,ENSMUSG00000021024
ENSG00000101017,CD40,up,1,ENSMUSG00000017652
ENSG00000101187,SLCO4A1,up,1,ENSMUSG00000038963
ENSG00000101347,SAMHD1,up,1,ENSMUSG00000027639
ENSG00000101417,PXMP4,down,-1,ENSMUSG00000000876
ENSG00000101670,LIPG,up,1,ENSMUSG00000053846
ENSG00000102359,SRPX2,down,-1,ENSMUSG00000031253
ENSG00000102531,FNDC3A,up,1,ENSMUSG00000033487
ENSG00000102879,CORO1A,up,1,ENSMUSG00000030707
ENSG00000102921,N4BP1,up,1,ENSMUSG00000031652
ENSG00000102962,CCL22,up,1,ENSMUSG00000031779
ENSG00000103313,MEFV,up,1,ENSMUSG00000022534
ENSG00000104312,RIPK2,up,1,ENSMUSG00000041135
ENSG00000104332,SFRP1,up,1,ENSMUSG00000031548
ENSG00000104368,PLAT,up,1,ENSMUSG00000031538
ENSG00000104856,RELB,up,1,ENSMUSG00000002983
ENSG00000105516,DBP,down,-1,ENSMUSG00000059824
ENSG00000105559,PLEKHA4,up,1,ENSMUSG00000040428
ENSG00000105699,LSR,up,1,ENSMUSG00000001247
ENSG00000105825,TFPI2,up,1,ENSMUSG00000029664
ENSG00000105835,NAMPT,up,1,ENSMUSG00000020572
ENSG00000105939,ZC3HAV1,up,1,ENSMUSG00000029826
ENSG00000105963,ADAP1,up,1,ENSMUSG00000056413
ENSG00000106366,SERPINE1,up,1,ENSMUSG00000037411
ENSG00000106537,TSPAN13,down,-1,ENSMUSG00000020577
ENSG00000106785,TRIM14,up,1,ENSMUSG00000039853
ENSG00000107201,RIGI,up,1,ENSMUSG00000040296
ENSG00000107338,SHB,up,1,ENSMUSG00000044813
ENSG00000107968,MAP3K8,up,1,ENSMUSG00000024235
ENSG00000108551,RASD1,up,1,ENSMUSG00000049892
ENSG00000108679,LGALS3BP,up,1,ENSMUSG00000033880
ENSG00000108771,DHX58,up,1,ENSMUSG00000017830
ENSG00000108924,HLF,down,-1,ENSMUSG00000003949
ENSG00000108984,MAP2K6,down,-1,ENSMUSG00000020623
ENSG00000109819,PPARGC1A,down,-1,ENSMUSG00000029167
ENSG00000110324,IL10RA,up,1,ENSMUSG00000032089
ENSG00000110446,SLC15A3,up,1,ENSMUSG00000024737
ENSG00000110693,SOX6,down,-1,ENSMUSG00000051910
ENSG00000110719,TCIRG1,up,1,ENSMUSG00000001750
ENSG00000111087,GLI1,down,-1,ENSMUSG00000025407
ENSG00000111331,OAS3,up,1,ENSMUSG00000032661
ENSG00000111335,OAS2,up,1,ENSMUSG00000032690
ENSG00000111641,NOP2,up,1,ENSMUSG00000038279
ENSG00000111799,COL12A1,up,1,ENSMUSG00000032332
ENSG00000112297,CRYBG1,up,1,ENSMUSG00000019866
ENSG00000112773,TENT5A,up,1,ENSMUSG00000032265
ENSG00000113070,HBEGF,up,1,ENSMUSG00000024486
ENSG00000113161,HMGCR,up,1,ENSMUSG00000021670
ENSG00000114127,XRN1,up,1,ENSMUSG00000032410
ENSG00000114200,BCHE,down,-1,ENSMUSG00000027792
ENSG00000114790,ARHGEF26,down,-1,ENSMUSG00000036885
ENSG00000115009,CCL20,up,1,ENSMUSG00000026166
ENSG00000115257,PCSK4,down,-1,ENSMUSG00000020131
ENSG00000115267,IFIH1,up,1,ENSMUSG00000026896
ENSG00000115290,GRB14,down,-1,ENSMUSG00000026888
ENSG00000115415,STAT1,up,1,ENSMUSG00000026104
ENSG00000116514,RNF19B,up,1,ENSMUSG00000028793
ENSG00000117009,KMO,up,1,ENSMUSG00000039783
ENSG00000117407,ARTN,up,1,ENSMUSG00000028539
ENSG00000117525,F3,up,1,ENSMUSG00000028128
ENSG00000117602,RCAN3,down,-1,ENSMUSG00000059713
ENSG00000118503,TNFAIP3,up,1,ENSMUSG00000019850
ENSG00000118596,SLC16A7,down,-1,ENSMUSG00000020102
ENSG00000119711,ALDH6A1,down,-1,ENSMUSG00000021238
ENSG00000119927,GPAM,down,-1,ENSMUSG00000024978
ENSG00000120217,CD274,up,1,ENSMUSG00000016496
ENSG00000120693,SMAD9,down,-1,ENSMUSG00000027796
ENSG00000121060,TRIM25,up,1,ENSMUSG00000000275
ENSG00000121653,MAPK8IP1,down,-1,ENSMUSG00000027223
ENSG00000121691,CAT,down,-1,ENSMUSG00000027187
ENSG00000121797,CCRL2,up,1,ENSMUSG00000043953
ENSG00000121988,ZRANB3,down,-1,ENSMUSG00000036086
ENSG00000122641,INHBA,up,1,ENSMUSG00000041324
ENSG00000122643,NT5C3A,up,1,ENSMUSG00000029780
ENSG00000122861,PLAU,up,1,ENSMUSG00000021822
ENSG00000123096,SSPN,down,-1,ENSMUSG00000030255
ENSG00000123342,MMP19,up,1,ENSMUSG00000025355
ENSG00000123609,NMI,up,1,ENSMUSG00000026946
ENSG00000123610,TNFAIP6,up,1,ENSMUSG00000053475
ENSG00000123685,BATF3,up,1,ENSMUSG00000026630
ENSG00000124098,FAM210B,down,-1,ENSMUSG00000027495
ENSG00000124145,SDC4,up,1,ENSMUSG00000017009
ENSG00000124201,ZNFX1,up,1,ENSMUSG00000039501
ENSG00000124226,RNF114,up,1,ENSMUSG00000006418
ENSG00000124256,ZBP1,up,1,ENSMUSG00000027514
ENSG00000125347,IRF1,up,1,ENSMUSG00000018899
ENSG00000125434,SLC25A35,down,-1,ENSMUSG00000018740
ENSG00000125534,PPDPF,down,-1,ENSMUSG00000016344
ENSG00000125657,TNFSF9,up,1,ENSMUSG00000035678
ENSG00000125730,C3,up,1,ENSMUSG00000024164
ENSG00000125844,RRBP1,up,1,ENSMUSG00000027422
ENSG00000126351,THRA,down,-1,ENSMUSG00000058756
ENSG00000126353,CCR7,up,1,ENSMUSG00000037944
ENSG00000126561,STAT5A,up,1,ENSMUSG00000004043
ENSG00000127666,TICAM1,up,1,ENSMUSG00000047123
ENSG00000128016,ZFP36,up,1,ENSMUSG00000044786
ENSG00000128309,MPST,down,-1,ENSMUSG00000071711
ENSG00000129667,RHBDF2,up,1,ENSMUSG00000020806
ENSG00000130005,GAMT,down,-1,ENSMUSG00000020150
ENSG00000130164,LDLR,up,1,ENSMUSG00000032193
ENSG00000130202,NECTIN2,up,1,ENSMUSG00000062300
ENSG00000130303,BST2,up,1,ENSMUSG00000046718
ENSG00000130589,HELZ2,up,1,ENSMUSG00000027580
ENSG00000130592,LSP1,up,1,ENSMUSG00000018819
ENSG00000130775,THEMIS2,up,1,ENSMUSG00000037731
ENSG00000130813,SHFL,up,1,ENSMUSG00000038884
ENSG00000131016,AKAP12,up,1,ENSMUSG00000038587
ENSG00000131203,IDO1,up,1,ENSMUSG00000031551
ENSG00000131979,GCH1,up,1,ENSMUSG00000037580
ENSG00000132437,DDC,down,-1,ENSMUSG00000020182
ENSG00000132613,MTSS2,down,-1,ENSMUSG00000033763
ENSG00000133106,EPSTI1,up,1,ENSMUSG00000022014
ENSG00000134070,IRAK2,up,1,ENSMUSG00000060477
ENSG00000134107,BHLHE40,up,1,ENSMUSG00000030103
ENSG00000134321,RSAD2,up,1,ENSMUSG00000020641
ENSG00000134326,CMPK2,up,1,ENSMUSG00000020638
ENSG00000134470,IL15RA,up,1,ENSMUSG00000023206
ENSG00000134569,LRP4,down,-1,ENSMUSG00000027253
ENSG00000134627,PIWIL4,up,1,ENSMUSG00000036912
ENSG00000134779,TPGS2,down,-1,ENSMUSG00000024269
ENSG00000135077,HAVCR2,up,1,ENSMUSG00000020399
ENSG00000135114,OASL,up,1,ENSMUSG00000041827
ENSG00000135148,TRAFD1,up,1,ENSMUSG00000042726
ENSG00000135333,EPHA7,down,-1,ENSMUSG00000028289
ENSG00000135604,STX11,up,1,ENSMUSG00000039232
ENSG00000135750,KCNK1,up,1,ENSMUSG00000033998
ENSG00000136052,SLC41A2,up,1,ENSMUSG00000034591
ENSG00000136244,IL6,up,1,ENSMUSG00000025746
ENSG00000136286,MYO1G,up,1,ENSMUSG00000020437
ENSG00000137103,TMEM8B,down,-1,ENSMUSG00000078716
ENSG00000137193,PIM1,up,1,ENSMUSG00000024014
ENSG00000137200,CMTR1,up,1,ENSMUSG00000024019
ENSG00000137462,TLR2,up,1,ENSMUSG00000027995
ENSG00000137575,SDCBP,up,1,ENSMUSG00000028249
ENSG00000137628,DDX60,up,1,ENSMUSG00000037921
ENSG00000137880,GCHFR,down,-1,ENSMUSG00000046814
ENSG00000137965,IFI44,up,1,ENSMUSG00000028037
ENSG00000138134,STAMBPL1,up,1,ENSMUSG00000024776
ENSG00000138135,CH25H,up,1,ENSMUSG00000050370
ENSG00000138166,DUSP5,up,1,ENSMUSG00000034765
ENSG00000138193,PLCE1,down,-1,ENSMUSG00000024998
ENSG00000138496,PARP9,up,1,ENSMUSG00000022906
ENSG00000138623,SEMA7A,up,1,ENSMUSG00000038264
ENSG00000138642,HERC6,up,1,ENSMUSG00000029798
ENSG00000138696,BMPR1B,down,-1,ENSMUSG00000052430
ENSG00000138759,FRAS1,down,-1,ENSMUSG00000034687
ENSG00000138769,CDKL2,down,-1,ENSMUSG00000029403
ENSG00000139083,ETV6,up,1,ENSMUSG00000030199
ENSG00000139178,C1RL,up,1,ENSMUSG00000038527
ENSG00000139192,TAPBPL,up,1,ENSMUSG00000038213
ENSG00000139278,GLIPR1,up,1,ENSMUSG00000056888
ENSG00000139289,PHLDA1,up,1,ENSMUSG00000020205
ENSG00000139572,GPR84,up,1,ENSMUSG00000063234
ENSG00000139835,GRTP1,down,-1,ENSMUSG00000038515
ENSG00000140464,PML,up,1,ENSMUSG00000036986
ENSG00000140853,NLRC5,up,1,ENSMUSG00000074151
ENSG00000140968,IRF8,up,1,ENSMUSG00000041515
ENSG00000141314,RHBDL3,up,1,ENSMUSG00000017692
ENSG00000141506,PIK3R5,up,1,ENSMUSG00000020901
ENSG00000141526,SLC16A3,up,1,ENSMUSG00000025161
ENSG00000141664,ZCCHC2,up,1,ENSMUSG00000038866
ENSG00000142102,PGGHG,up,1,ENSMUSG00000062031
ENSG00000142227,EMP3,up,1,ENSMUSG00000040212
ENSG00000142347,MYO1F,up,1,ENSMUSG00000024300
ENSG00000142627,EPHA2,up,1,ENSMUSG00000006445
ENSG00000142634,EFHD2,up,1,ENSMUSG00000040659
ENSG00000142910,TINAGL1,up,1,ENSMUSG00000028776
ENSG00000142961,MOB3C,up,1,ENSMUSG00000028709
ENSG00000143127,ITGA10,down,-1,ENSMUSG00000090210
ENSG00000143217,NECTIN4,up,1,ENSMUSG00000006411
ENSG00000143341,HMCN1,down,-1,ENSMUSG00000066842
ENSG00000143390,RFX5,up,1,ENSMUSG00000005774
ENSG00000143507,DUSP10,up,1,ENSMUSG00000039384
ENSG00000143570,SLC39A1,up,1,ENSMUSG00000052310
ENSG00000143891,GALM,down,-1,ENSMUSG00000035473
ENSG00000144655,CSRNP1,up,1,ENSMUSG00000032515
ENSG00000144802,NFKBIZ,up,1,ENSMUSG00000035356
ENSG00000144837,PLA1A,up,1,ENSMUSG00000002847
ENSG00000145287,PLAC8,up,1,ENSMUSG00000029322
ENSG00000145391,LOC105377622;SETD7,down,-1,ENSMUSG00000037111
ENSG00000145623,OSMR,up,1,ENSMUSG00000022146
ENSG00000145779,TNFAIP8,up,1,ENSMUSG00000062210
ENSG00000145850,TIMD4,up,1,ENSMUSG00000055546
ENSG00000146038,DCDC2,down,-1,ENSMUSG00000035910
ENSG00000146085,MMUT,down,-1,ENSMUSG00000023921
ENSG00000146112,LOC107987457;PPP1R18,up,1,ENSMUSG00000034595
ENSG00000146232,NFKBIE,up,1,ENSMUSG00000023947
ENSG00000146859,TMEM140,up,1,ENSMUSG00000057137
ENSG00000146872,TLK2,up,1,ENSMUSG00000020694
ENSG00000147168,IL2RG,up,1,ENSMUSG00000031304
ENSG00000147852,VLDLR,down,-1,ENSMUSG00000024924
ENSG00000148339,SLC25A25,up,1,ENSMUSG00000026819
ENSG00000148346,LCN2,up,1,ENSMUSG00000026822
ENSG00000148677,ANKRD1,up,1,ENSMUSG00000024803
ENSG00000148735,PLEKHS1,up,1,ENSMUSG00000035818
ENSG00000149131,SERPING1,up,1,ENSMUSG00000023224
ENSG00000149418,ST14,up,1,ENSMUSG00000031995
ENSG00000150593,PDCD4,down,-1,ENSMUSG00000024975
ENSG00000151014,NOCT,up,1,ENSMUSG00000023087
ENSG00000151458,ANKRD50,down,-1,ENSMUSG00000044864
ENSG00000151623,NR3C2,down,-1,ENSMUSG00000031618
ENSG00000151651,ADAM8,up,1,ENSMUSG00000025473
ENSG00000151689,INPP1,up,1,ENSMUSG00000026102
ENSG00000151881,TMEM267,down,-1,ENSMUSG00000074634
ENSG00000152409,JMY,down,-1,ENSMUSG00000021690
ENSG00000152527,PLEKHH2,down,-1,ENSMUSG00000040852
ENSG00000152556,PFKM,down,-1,ENSMUSG00000033065
ENSG00000152766,ANKRD22,up,1,ENSMUSG00000024774
ENSG00000152782,PANK1,down,-1,ENSMUSG00000033610
ENSG00000153885,KCTD15,down,-1,ENSMUSG00000030499
ENSG00000153936,HS2ST1,down,-1,ENSMUSG00000040151
ENSG00000153975,ZUP1,up,1,ENSMUSG00000039531
ENSG00000154330,PGM5,down,-1,ENSMUSG00000041731
ENSG00000154451,GBP5,up,1,ENSMUSG00000105504
ENSG00000154917,RAB6B,down,-1,ENSMUSG00000032549
ENSG00000155287,SLC25A28,up,1,ENSMUSG00000040414
ENSG00000155363,MOV10,up,1,ENSMUSG00000002227
ENSG00000155629,PIK3AP1,up,1,ENSMUSG00000025017
ENSG00000156011,PSD3,down,-1,ENSMUSG00000030465
ENSG00000157111,TMEM171,up,1,ENSMUSG00000052485
ENSG00000157470,FAM81A,down,-1,ENSMUSG00000032224
ENSG00000157827,FMNL2,up,1,ENSMUSG00000036053
ENSG00000158125,XDH,up,1,ENSMUSG00000024066
ENSG00000158315,RHBDL2,up,1,ENSMUSG00000043333
ENSG00000158470,B4GALT5,up,1,ENSMUSG00000017929
ENSG00000158859,ADAMTS4,up,1,ENSMUSG00000006403
ENSG00000159110,IFNAR2,up,1,ENSMUSG00000022971
ENSG00000159200,RCAN1,up,1,ENSMUSG00000022951
ENSG00000159256,MORC3,up,1,ENSMUSG00000039456
ENSG00000159399,HK2,up,1,ENSMUSG00000000628
ENSG00000159433,STARD9,down,-1,ENSMUSG00000033705
ENSG00000159713,TPPP3,down,-1,ENSMUSG00000014846
ENSG00000160013,PTGIR,up,1,ENSMUSG00000043017
ENSG00000160326,SLC2A6,up,1,ENSMUSG00000036067
ENSG00000160710,ADAR,up,1,ENSMUSG00000027951
ENSG00000160883,HK3,up,1,ENSMUSG00000025877
ENSG00000160888,IER2,up,1,ENSMUSG00000053560
ENSG00000160932,LY6E,up,1,ENSMUSG00000022587
ENSG00000161921,CXCL16,up,1,ENSMUSG00000018920
ENSG00000162040,HS3ST6,down,-1,ENSMUSG00000039628
ENSG00000162437,RAVER2,down,-1,ENSMUSG00000035275
ENSG00000162676,GFI1,up,1,ENSMUSG00000029275
ENSG00000162692,VCAM1,up,1,ENSMUSG00000027962
ENSG00000162772,ATF3,up,1,ENSMUSG00000026628
ENSG00000162777,DENND2D,up,1,ENSMUSG00000027901
ENSG00000162924,REL,up,1,ENSMUSG00000020275
ENSG00000163131,CTSS,up,1,ENSMUSG00000038642
ENSG00000163545,NUAK2,up,1,ENSMUSG00000009772
ENSG00000163568,AIM2,up,1,ENSMUSG00000037860
ENSG00000163840,DTX3L,up,1,ENSMUSG00000049502
ENSG00000163874,ZC3H12A,up,1,ENSMUSG00000042677
ENSG00000164078,MST1R,up,1,ENSMUSG00000032584
ENSG00000164136,IL15,up,1,ENSMUSG00000031712
ENSG00000164161,HHIP,down,-1,ENSMUSG00000064325
ENSG00000164342,TLR3,up,1,ENSMUSG00000031639
ENSG00000164430,CGAS,up,1,ENSMUSG00000032344
ENSG00000164733,CTSB,up,1,ENSMUSG00000021939
ENSG00000164741,DLC1,down,-1,ENSMUSG00000031523
ENSG00000164877,MICALL2,up,1,ENSMUSG00000036718
ENSG00000165164,CFAP47,down,-1,ENSMUSG00000073077
ENSG00000165169,DYNLT3,down,-1,ENSMUSG00000031176
ENSG00000165323,FAT3,down,-1,ENSMUSG00000074505
ENSG00000165806,CASP7,up,1,ENSMUSG00000025076
ENSG00000165821,SALL2,down,-1,ENSMUSG00000049532
ENSG00000166016,ABTB2,up,1,ENSMUSG00000032724
ENSG00000166268,MYRFL,up,1,ENSMUSG00000034057
ENSG00000166689,PLEKHA7,up,1,ENSMUSG00000045659
ENSG00000167207,NOD2,up,1,ENSMUSG00000055994
ENSG00000167291,TBC1D16,down,-1,ENSMUSG00000039976
ENSG00000167363,FN3K,down,-1,ENSMUSG00000025175
ENSG00000167601,AXL,up,1,ENSMUSG00000002602
ENSG00000167604,NFKBID,up,1,ENSMUSG00000036931
ENSG00000167644,C19orf33,up,1,ENSMUSG00000030587
ENSG00000167772,ANGPTL4,up,1,ENSMUSG00000002289
ENSG00000168062,BATF2,up,1,ENSMUSG00000039699
ENSG00000168268,NT5DC2,down,-1,ENSMUSG00000071547
ENSG00000168297,PXK,up,1,ENSMUSG00000033885
ENSG00000168394,TAP1,up,1,ENSMUSG00000037321
ENSG00000168404,MLKL,up,1,ENSMUSG00000012519
ENSG00000168610,STAT3,up,1,ENSMUSG00000004040
ENSG00000168758,SEMA4C,up,1,ENSMUSG00000026121
ENSG00000168811,IL12A,up,1,ENSMUSG00000027776
ENSG00000168874,ATOH8,down,-1,ENSMUSG00000037621
ENSG00000168884,TNIP2,up,1,ENSMUSG00000059866
ENSG00000169083,AR,down,-1,ENSMUSG00000046532
ENSG00000169245,CXCL10,up,1,ENSMUSG00000034855
ENSG00000169750,RAC3,down,-1,ENSMUSG00000018012
ENSG00000169871,TRIM56,up,1,ENSMUSG00000043279
ENSG00000170175,CHRNB1,up,1,ENSMUSG00000041189
ENSG00000170581,STAT2,up,1,ENSMUSG00000040033
ENSG00000170962,PDGFD,down,-1,ENSMUSG00000032006
ENSG00000171016,PYGO1,down,-1,ENSMUSG00000034910
ENSG00000171223,JUNB,up,1,ENSMUSG00000052837
ENSG00000171236,LRG1,up,1,ENSMUSG00000037095
ENSG00000171621,SPSB1,up,1,ENSMUSG00000039911
ENSG00000171631,P2RY6,up,1,ENSMUSG00000048779
ENSG00000171703,TCEA2,down,-1,ENSMUSG00000059540
ENSG00000171855,IFNB1,up,1,ENSMUSG00000048806
ENSG00000172345,STARD5,up,1,ENSMUSG00000046027
ENSG00000172346,CSDC2,down,-1,ENSMUSG00000042109
ENSG00000172602,RND1,up,1,ENSMUSG00000054855
ENSG00000172915,NBEA,down,-1,ENSMUSG00000027799
ENSG00000172936,MYD88,up,1,ENSMUSG00000032508
ENSG00000173193,PARP14,up,1,ENSMUSG00000034422
ENSG00000173334,TRIB1,up,1,ENSMUSG00000032501
ENSG00000173786,CNP,up,1,ENSMUSG00000006782
ENSG00000173821,RNF213,up,1,ENSMUSG00000070327
ENSG00000173846,PLK3,up,1,ENSMUSG00000028680
ENSG00000173926,MARCHF3,up,1,ENSMUSG00000032656
ENSG00000174125,TLR1,up,1,ENSMUSG00000044827
ENSG00000174564,IL20RB,up,1,ENSMUSG00000044244
ENSG00000174721,FGFBP3,down,-1,ENSMUSG00000047632
ENSG00000175592,FOSL1,up,1,ENSMUSG00000024912
ENSG00000175793,SFN,up,1,ENSMUSG00000047281
ENSG00000176170,SPHK1,up,1,ENSMUSG00000061878
ENSG00000176894,PXMP2,down,-1,ENSMUSG00000029499
ENSG00000177409,SAMD9L,up,1,ENSMUSG00000047735
ENSG00000177570,SAMD12,down,-1,ENSMUSG00000058656
ENSG00000178184,PARD6G,down,-1,ENSMUSG00000056214
ENSG00000178199,ZC3H12D,up,1,ENSMUSG00000039981
ENSG00000178381,ZFAND2A,up,1,ENSMUSG00000053581
ENSG00000178685,PARP10,up,1,ENSMUSG00000063268
ENSG00000178719,GRINA,up,1,ENSMUSG00000022564
ENSG00000179630,LACC1,up,1,ENSMUSG00000044350
ENSG00000179862,CITED4,up,1,ENSMUSG00000070803
ENSG00000180353,HCLS1,up,1,ENSMUSG00000022831
ENSG00000180628,PCGF5,up,1,ENSMUSG00000024805
ENSG00000180694,TMEM64,down,-1,ENSMUSG00000043252
ENSG00000181754,AMIGO1,down,-1,ENSMUSG00000050947
ENSG00000181885,CLDN7,up,1,ENSMUSG00000018569
ENSG00000182179,UBA7,up,1,ENSMUSG00000032596
ENSG00000182263,FIGN,down,-1,ENSMUSG00000075324
ENSG00000182670,TTC3,down,-1,ENSMUSG00000040785
ENSG00000183578,TNFAIP8L3,up,1,ENSMUSG00000074345
ENSG00000183735,TBK1,up,1,ENSMUSG00000020115
ENSG00000183785,TUBA8,up,1,ENSMUSG00000030137
ENSG00000183971,NPW,down,-1,ENSMUSG00000071230
ENSG00000184232,OAF,up,1,ENSMUSG00000032014
ENSG00000184371,CSF1,up,1,ENSMUSG00000014599
ENSG00000184557,SOCS3,up,1,ENSMUSG00000053113
ENSG00000184584,STING1,up,1,ENSMUSG00000024349
ENSG00000184988,TMEM106A,up,1,ENSMUSG00000034947
ENSG00000185015,CA13,up,1,ENSMUSG00000027555
ENSG00000185022,MAFF,up,1,ENSMUSG00000042622
ENSG00000185338,SOCS1,up,1,ENSMUSG00000038037
ENSG00000185507,IRF7,up,1,ENSMUSG00000025498
ENSG00000185722,ANKFY1,up,1,ENSMUSG00000020790
ENSG00000185880,TRIM69,up,1,ENSMUSG00000033368
ENSG00000185909,KLHDC8B,down,-1,ENSMUSG00000032609
ENSG00000186815,TPCN1,down,-1,ENSMUSG00000032741
ENSG00000187240,DYNC2H1,down,-1,ENSMUSG00000047193
ENSG00000187391,MAGI2,down,-1,ENSMUSG00000040003
ENSG00000187479,C11orf96,up,1,ENSMUSG00000087006
ENSG00000187608,ISG15,up,1,ENSMUSG00000035692
ENSG00000188910,GJB3,up,1,ENSMUSG00000042367
ENSG00000189433,GJB4,up,1,ENSMUSG00000046623
ENSG00000196141,SPATS2L,up,1,ENSMUSG00000038305
ENSG00000196684,HSH2D,up,1,ENSMUSG00000062007
ENSG00000196776,CD47,up,1,ENSMUSG00000055447
ENSG00000196843,ARID5A,up,1,ENSMUSG00000037447
ENSG00000197019,SERTAD1,up,1,ENSMUSG00000008384
ENSG00000197763,TXNRD3,down,-1,ENSMUSG00000000811
ENSG00000198604,BAZ1A,up,1,ENSMUSG00000035021
ENSG00000198719,DLL1,up,1,ENSMUSG00000014773
ENSG00000198959,TGM2,up,1,ENSMUSG00000037820
ENSG00000203880,PCMTD2,down,-1,ENSMUSG00000027589
ENSG00000204103,MAFB,up,1,ENSMUSG00000074622
ENSG00000204264,PSMB8,up,1,ENSMUSG00000024338
ENSG00000205133,TRIQK,down,-1,ENSMUSG00000055963
ENSG00000205795,CYS1,down,-1,ENSMUSG00000062563
ENSG00000206190,ATP10A,up,1,ENSMUSG00000025324
ENSG00000213088,ACKR1,up,1,ENSMUSG00000037872
ENSG00000213722,DDAH2,down,-1,ENSMUSG00000007039
ENSG00000214198,TTC41P,down,-1,ENSMUSG00000044937
ENSG00000214357,NEURL1B,down,-1,ENSMUSG00000034413
ENSG00000221869,CEBPD,up,1,ENSMUSG00000071637
ENSG00000231925,TAPBP,up,1,ENSMUSG00000024308
ENSG00000232810,TNF,up,1,ENSMUSG00000024401
ENSG00000240065,PSMB9,up,1,ENSMUSG00000096727
ENSG00000241839,PLEKHO2,up,1,ENSMUSG00000050721
ENSG00000254087,LYN,up,1,ENSMUSG00000042228
ENSG00000263528,IKBKE,up,1,ENSMUSG00000042349
ENSG00000271503,CCL5,up,1,ENSMUSG00000035042
ENSG00000274070,CASTOR2,down,-1,ENSMUSG00000015944
~~~~~~~~

### analysis/Result6_analysis/parameters/mouse_identity_diagnostic_amendment.json

<!-- source-file {"path":"results/06_host_perturbations/analysis/Result6_analysis/parameters/mouse_identity_diagnostic_amendment.json","bytes":1203,"sha256":"e95637a7c8f6d9437aa12686a3348a1af640cafa8ce03aa6635aad4f4f54e3cf"} -->
~~~~~~~~json
{
  "declared_at": "2026-11-13T15:23:43.743561+00:00",
  "parent_plan_sha256": "89e02ce2cf6b497cbb1ba1363ec78f3830f884014a8c56bbdc29f3fbbe9d0bfc",
  "status": "EXPLORATORY_DIAGNOSTIC_AFTER_PRIMARY_RESULTS",
  "reason": "Inherited epithelial lineage includes1379cells with explicitly flagged Mixed_Macrophage_cluster_review subtype; late epithelial contrast requires sensitivity to flagged mixture and subtype composition.",
  "new_annotations": false,
  "exclusion": "Exclude exactly the inherited Mixed_Macrophage_cluster_review flag; do not infer new identities.",
  "composition": "AT2/Club/Multiciliated inherited labels have>=30cells in each of11source units based on metadata, before these subset scores; observed fractions versus fixed equal-animal mean uninfected fractions within these3types.",
  "reference": "Reuse original mouse gene mean/SD and original signs; no new reference fitting.",
  "tests": "9exploratory Welch tests:3methods x total/IFN overlap/outside IFN; BH9 including all9; source-level exact tests also retained.",
  "scope": "Inherited animal annotations have not undergone human-specific Gate2B review; this is a within-resource sensitivity, not new subtype validation."
}
~~~~~~~~

### analysis/Result6_analysis/scripts/export_host_plot_values.py

<!-- source-file {"path":"results/06_host_perturbations/analysis/Result6_analysis/scripts/export_host_plot_values.py","bytes":3537,"sha256":"87696df44734ceafbc8e5968df8272c47204f6666c2c88a46b0e3511a71753e8"} -->
~~~~~~~~python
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

~~~~~~~~

### analysis/Result6_analysis/scripts/host_clinical_correspondence.py

<!-- source-file {"path":"results/06_host_perturbations/analysis/Result6_analysis/scripts/host_clinical_correspondence.py","bytes":3202,"sha256":"77defb0250b3e923d0e9b3d57f6c18c50a0881c2b4ef9b2bf8721964ed040ada"} -->
~~~~~~~~python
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
al.to_csv(OUT/'results/clinical_gene_alignment.csv',index=False)
~~~~~~~~

### analysis/Result6_analysis/scripts/host_composition.py

<!-- source-file {"path":"results/06_host_perturbations/analysis/Result6_analysis/scripts/host_composition.py","bytes":7021,"sha256":"ca60d20bd713f3fa5e2d8ea23807e56e077ed38b724eee8c3104498e1a5d724a"} -->
~~~~~~~~python
import os
"""Diagnose inherited epithelial mixture without relabeling the descriptor."""
from pathlib import Path
from datetime import datetime,timezone
import importlib.util,json,hashlib
import h5py,numpy as np,pandas as pd
from scipy import sparse,stats

OUT=Path(__file__).resolve().parents[1];RESOURCE=Path(os.environ['CRRM_RESOURCE_ROOT'])
def dump(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False)+'\n')
assert (OUT/'audit/scoring_receipt.json').exists()
amendment=dict(declared_at=datetime.now(timezone.utc).isoformat(),parent_plan_sha256=hashlib.sha256((OUT/'parameters/analysis_plan_v1.json').read_bytes()).hexdigest(),status='EXPLORATORY_DIAGNOSTIC_AFTER_PRIMARY_RESULTS',reason='Inherited epithelial lineage includes1379cells with explicitly flagged Mixed_Macrophage_cluster_review subtype; late epithelial contrast requires sensitivity to flagged mixture and subtype composition.',new_annotations=False,exclusion='Exclude exactly the inherited Mixed_Macrophage_cluster_review flag; do not infer new identities.',composition='AT2/Club/Multiciliated inherited labels have>=30cells in each of11source units based on metadata, before these subset scores; observed fractions versus fixed equal-animal mean uninfected fractions within these3types.',reference='Reuse original mouse gene mean/SD and original signs; no new reference fitting.',tests='9exploratory Welch tests:3methods x total/IFN overlap/outside IFN; BH9 including all9; source-level exact tests also retained.',scope='Inherited animal annotations have not undergone human-specific Gate2B review; this is a within-resource sensitivity, not new subtype validation.')
dest=OUT/'parameters/mouse_identity_diagnostic_amendment.json'
if not dest.exists():dump(dest,amendment)
c=pd.read_parquet(RESOURCE/'CRRM_revision_work/Result4/data/atlas_cell_metadata.parquet',filters=[('source_label','==','RelA_mouse')]);c=c[c.identity_level2.eq('Epithelial_cell')].copy()
c['subtype']=c.gate2b_fine_subtype.astype(str);c['unit']=c.verified_unit_id.astype(str)
c['group']=c.infection_status.astype(str).map({'corn oil':'Uninfected vehicle','corn oil-RSV':'RSV vehicle','TMX-RSV':'RSV RelA CKO'})
codes,unique=pd.factorize(pd.MultiIndex.from_frame(c[['unit','group','subtype']]),sort=True)
meta=pd.DataFrame(list(unique),columns=['unit','group','subtype']);meta['cells']=np.bincount(codes,minlength=len(meta));c['subprofile']=codes
var=pd.read_parquet(RESOURCE/'DATA/curated_metadata/features/RelA_mouse_var.parquet');projection=pd.read_csv(OUT/'parameters/frozen_mouse_member_projection.csv');index={g:i for i,g in enumerate(var.native_gene_id)}
indices=np.array([index.get(g,-1) for g in projection.ensembl]);pos=np.flatnonzero(indices>=0);cols=indices[pos]
rowlookup=np.full(84967,-1,dtype=int);rowlookup[c.expression_row_index.to_numpy()]=codes
sums=np.zeros((len(meta),len(projection)));counts=np.zeros(len(meta),int)
with h5py.File(RESOURCE/'DATA/expression/RelA_mouse.h5ad','r') as h:
    ptr=h['X/indptr'][:];n,p=map(int,h['X'].attrs['shape']);host=var.host_gene_flag.to_numpy(dtype=bool)
    for a in range(0,n,8000):
        b=min(a+8000,n);lo,hi=int(ptr[a]),int(ptr[b]);ids=rowlookup[a:b];ok=ids>=0
        if not ok.any():continue
        x=sparse.csr_matrix((h['X/data'][lo:hi],h['X/indices'][lo:hi],ptr[a:b+1]-lo),shape=(b-a,p));xx=x[ok];depth=np.asarray(xx[:,host].sum(1)).ravel().astype(float)
        expr=np.log1p(xx[:,cols].toarray()/depth[:,None]*10000)
        agg=sparse.csr_matrix((np.ones(ok.sum()),(ids[ok],np.arange(ok.sum()))),shape=(len(meta),ok.sum()));sums[:,pos]+=agg@expr;counts+=np.bincount(ids[ok],minlength=len(meta))
assert np.array_equal(counts,meta.cells)
means=sums/counts[:,None]
ref=pd.read_csv(OUT/'data/gene_reference_parameters.csv');ref=ref[ref.source.eq('RelA_mouse')].set_index('human_ensembl').loc[projection.human_ensembl]
sign=np.where(projection.frozen_direction.eq('up'),1.,-1.);valid=ref.variable.to_numpy(dtype=bool)
z=np.full_like(means,np.nan);z[:,valid]=(means[:,valid]-ref.reference_mean.to_numpy()[valid])/ref.reference_SD.to_numpy()[valid]*sign[valid]
sets=json.loads((OUT/'parameters/score_gene_sets.json').read_text());targets=['CRRM388','IFN-list overlap','Outside IFN lists']
for t in targets:meta[t]=z[:,valid&projection.human_ensembl.isin(sets[t])].mean(1)
meta.to_csv(OUT/'results/mouse_epithelial_subtype_scores.csv',index=False)
types=['Alveolar_AT2','Club_cell','Multiciliated_cell'];sub=meta[meta.subtype.isin(types)]
assert (sub.cells>=30).all() and len(sub)==33
w=sub.pivot(index='unit',columns='subtype',values='cells');w=w.div(w.sum(1),axis=0)
healthy=meta[meta.group.eq('Uninfected vehicle')].unit.unique();fixed=w.loc[healthy].mean()
rows=[]
for unit,g in meta.groupby('unit',sort=False):
    nonmixed=g[~g.subtype.eq('Mixed_Macrophage_cluster_review')]
    gg=g[g.subtype.isin(types)].set_index('subtype').loc[types]
    vals={'Exclude flagged mixed cluster':np.average(nonmixed[targets].to_numpy(),weights=nonmixed.cells,axis=0),'Three-type observed composition':np.average(gg[targets].to_numpy(),weights=gg.cells,axis=0),'Three-type fixed healthy composition':fixed.loc[types].to_numpy()@gg[targets].to_numpy()}
    for method,value in vals.items():
        rows.append(dict(unit=unit,group=g.group.iloc[0],method=method,**dict(zip(targets,value))))
scores=pd.DataFrame(rows);scores.to_csv(OUT/'results/mouse_epithelial_composition_scores.csv',index=False)
def test(a,b):
    n,m=len(a),len(b);va=np.var(a,ddof=1)/n;vb=np.var(b,ddof=1)/m;df=(va+vb)**2/(va*va/(n-1)+vb*vb/(m-1));se=np.sqrt(va+vb);d=np.mean(a)-np.mean(b);q=stats.t.ppf(.975,df);return dict(estimate=d,lower=d-q*se,upper=d+q*se,P=2*stats.t.sf(abs(d/se),df),n_case=n,n_control=m)
effects=[]
for method,g in scores.groupby('method',sort=False):
    for t in targets:effects.append(dict(method=method,score=t,**test(g.loc[g.group.eq('RSV RelA CKO'),t].to_numpy(),g.loc[g.group.eq('RSV vehicle'),t].to_numpy())))
ef=pd.DataFrame(effects);p=ef.P.to_numpy();ix=np.argsort(p);v=np.minimum.accumulate((p[ix]*9/np.arange(1,10))[::-1])[::-1];q=np.empty(9);q[ix]=np.minimum(v,1);ef['adjusted_P_BH9']=q
ef.to_csv(OUT/'results/mouse_identity_composition_effects.csv',index=False)
# Reaggregate all subtype means and check against the original annotated-lineage score.
original=pd.read_csv(OUT/'results/profile_scores.csv');original=original[original.source.eq('RelA_mouse')&original.method.eq('Primary')&original.celltype.eq('Epithelial_cell')].set_index('unit')
errors=[]
for unit,g in meta.groupby('unit'):
    errors.extend(np.average(g[targets],weights=g.cells,axis=0)-original.loc[unit,targets].to_numpy(dtype=float))
assert np.max(np.abs(errors))<1e-12
dump(OUT/'audit/mouse_identity_diagnostic_receipt.json',dict(status='PASS',excluded_flagged_cells=int(c.subtype.eq('Mixed_Macrophage_cluster_review').sum()),all_epithelial_cells=len(c),fixed_composition=fixed.to_dict(),retained_types=types,animals=11,primary_reaggregation_max_error=float(np.max(np.abs(errors))),diagnostic_tests=9))
print(ef.to_string(index=False))
~~~~~~~~

### analysis/Result6_analysis/scripts/host_score_models.py

<!-- source-file {"path":"results/06_host_perturbations/analysis/Result6_analysis/scripts/host_score_models.py","bytes":13350,"sha256":"8bd67d3f561d4dda891958a38d74140a7ef803e67dda7bb7bf68ab00f1911fb6"} -->
~~~~~~~~python
"""Frozen CRRM388 scoring, whole-unit inference, and prespecified clinical bridge."""
from pathlib import Path
from datetime import datetime, timezone
from itertools import combinations
import hashlib, json, math
import numpy as np
import pandas as pd
from scipy import stats

OUT=Path(__file__).resolve().parents[1]
def dump(path,value): path.write_text(json.dumps(value,indent=2,ensure_ascii=False,default=lambda a:a.item() if isinstance(a,np.generic) else str(a))+'\n')
plan=json.loads((OUT/'parameters/analysis_plan_v1.json').read_text())
assert hashlib.sha256((OUT/'parameters/analysis_plan_v1.json').read_bytes()).hexdigest()==json.loads((OUT/'parameters/declaration_receipt.json').read_text())['plan_sha256']
core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv');sets=json.loads((OUT/'parameters/score_gene_sets.json').read_text())
genes=core.human_ensembl.to_numpy();sign=np.where(core.frozen_direction.eq('up'),1.,-1.)
branches=pd.read_csv(OUT/'parameters/frozen_functional_branches.csv').branch.drop_duplicates().tolist()
for target in ['TNF / NF-kB','Neutrophil degranulation']:
    sets[target+' outside IFN lists']=sorted(set(sets[target])-set(sets['IFN-list overlap']))
for target in ['TNF / NF-kB','Neutrophil degranulation']:
    sets[target+' minus IFN-list overlap']=[]  # Computed as within-profile score differences below.
contrast_targets=[t+' minus IFN-list overlap' for t in ['TNF / NF-kB','Neutrophil degranulation']]
disjoint_targets=[t+' outside IFN lists minus IFN-list overlap' for t in ['TNF / NF-kB','Neutrophil degranulation']]

def bh(p,n=None):
    p=np.array(p,float);valid=np.isfinite(p);n=len(p) if n is None else n
    q=np.where(valid,p,1.);ix=np.argsort(q);v=np.minimum.accumulate((q[ix]*n/np.arange(1,len(q)+1))[::-1])[::-1]
    out=np.empty(len(q));out[ix]=np.minimum(v,1);out[~valid]=np.nan;return out

def infer(a,b,exact=True):
    a=np.asarray(a,float);b=np.asarray(b,float);a=a[np.isfinite(a)];b=b[np.isfinite(b)]
    n,m=len(a),len(b)
    if min(n,m)<3:return dict(estimate=np.nan,lower=np.nan,upper=np.nan,SE=np.nan,df=np.nan,P=np.nan,exact_P=np.nan,n_case=n,n_control=m,status='INSUFFICIENT_UNITS')
    d=float(a.mean()-b.mean())
    if np.ptp(a)<=1e-12 and np.ptp(b)<=1e-12:
        return dict(estimate=d,lower=np.nan,upper=np.nan,SE=0.,df=np.nan,P=1.,exact_P=1.,n_case=n,n_control=m,status='BOTH_GROUPS_CONSTANT')
    va=a.var(ddof=1)/n;vb=b.var(ddof=1)/m;se=np.sqrt(va+vb);df=(va+vb)**2/(va**2/(n-1)+vb**2/(m-1));q=stats.t.ppf(.975,df)
    p=float(2*stats.t.sf(abs(d/se),df));pe=np.nan
    if exact:
        y=np.r_[a,b];assign=np.array(list(combinations(range(n+m),n)))
        a0=y[assign];sa=a0.sum(1);ss=(a0*a0).sum(1);ma=sa/n;mb=(y.sum()-sa)/m
        v1=np.maximum((ss-n*ma*ma)/(n-1),0);v2=np.maximum(((y*y).sum()-ss-m*mb*mb)/(m-1),0)
        null=(ma-mb)/np.sqrt(np.maximum(v1/n+v2/m,1e-30))
        pe=float(np.mean(abs(null)>=abs(d/se)-1e-10))
    return dict(estimate=d,lower=float(d-q*se),upper=float(d+q*se),SE=float(se),df=float(df),P=p,exact_P=pe,n_case=n,n_control=m,status='OK')

coverage=[];references=[];data={}
def score(m,values,measured,source,method):
    z=m.copy()
    for target, members in sets.items():
        if not members:continue
        mask=measured&np.isin(genes,members);n=int(mask.sum());nominal=len(members)
        eligible=n>=max(5,math.ceil(.5*nominal))
        if target=='CRRM388':eligible=n>=math.ceil(.7*len(core)) and (mask&(sign>0)).sum()>=.5*sum(sign>0) and (mask&(sign<0)).sum()>=.5*sum(sign<0)
        z[target]=values[:,mask].mean(1) if eligible else np.nan
        coverage.append(dict(source=source,method=method,score=target,nominal_genes=nominal,scored_genes=n,eligible=bool(eligible)))
    up=measured&(sign>0);down=measured&(sign<0);n=up.sum()+down.sum()
    z['Up contribution']=values[:,up].mean(1)*up.sum()/n
    z['Down contribution']=values[:,down].mean(1)*down.sum()/n
    assert np.allclose(z.CRRM388,z['Up contribution']+z['Down contribution'],equal_nan=True)
    for target in ['TNF / NF-kB','Neutrophil degranulation']:
        z[target+' minus IFN-list overlap']=z[target]-z['IFN-list overlap']
        z[target+' outside IFN lists minus IFN-list overlap']=z[target+' outside IFN lists']-z['IFN-list overlap']
    z['method']=method
    return z

def standardize(x,measured,weights=None):
    if weights is None:weights=np.full(len(x),1/len(x));ddof=True
    else:ddof=False
    x0=np.nan_to_num(x,nan=0.)
    mu=(x0*weights[:,None]).sum(0)
    sd=x.std(0,ddof=1) if ddof else np.sqrt((((x0-mu)**2)*weights[:,None]).sum(0))
    variable=measured&np.isfinite(sd)&(sd>1e-8)
    z=np.full_like(x,np.nan);z[:,variable]=(x[:,variable]-mu[variable])/sd[variable]*sign[variable]
    return z,variable,mu,sd

hm=pd.read_csv(OUT/'data/human_sample_manifest.csv');hm['cells']=np.nan
h=pd.read_csv(OUT/'data/human_author_TPM.csv.gz').set_index('gene_id')
full=h[hm.column].to_numpy().T;native=h.index.to_numpy();lookup={g:i for i,g in enumerate(native)}
measured=np.isin(genes,native);xx=np.full((len(hm),len(core)),np.nan);xx[:,measured]=np.log2(1+full[:,[lookup[g] for g in genes[measured]]])
signed,variable,mu,sd=standardize(xx,measured)
hs=score(hm,signed,variable,'BRD4_hSAEC','Primary')
rr=(stats.rankdata(full,axis=1)-1)/(full.shape[1]-1)-.5
rank=np.full_like(xx,np.nan);rank[:,measured]=rr[:,[lookup[g] for g in genes[measured]]]*sign[measured]
hr=score(hm,rank,measured,'BRD4_hSAEC','Rank')
scaled=full/full.sum(1)[:,None]*1e6;scaledx=np.full_like(xx,np.nan);scaledx[:,measured]=np.log2(1+scaled[:,[lookup[g] for g in genes[measured]]])
zs,vs,_,_=standardize(scaledx,measured)
ha=score(hm,zs,vs,'BRD4_hSAEC','Abundance rescaling')
data['BRD4_hSAEC']=dict(meta=hm,expression=xx,measured=measured,signed=signed,variable=variable,rankgene=rank,scores={'Primary':hs,'Rank':hr,'Abundance rescaling':ha})
for j,g in enumerate(genes):references.append(dict(source='BRD4_hSAEC',human_ensembl=g,reference_mean=mu[j],reference_SD=sd[j],measured=bool(measured[j]),variable=bool(variable[j])))
np.savez_compressed(OUT/'data/human_score_arrays.npz',human_ensembl=genes.astype(str),unit=hm.unit.to_numpy(dtype=str),expression=xx,signed=signed,variable=variable,rank=rank,measured=measured)

mm=pd.read_csv(OUT/'data/mouse_profile_metadata.csv');projection=pd.read_csv(OUT/'parameters/frozen_mouse_member_projection.csv')
with np.load(OUT/'data/mouse_expression_profiles.npz',allow_pickle=False) as z:
    assert np.array_equal(mm.profile_id.to_numpy(),z['profile_ids'])
    mx=z['mean_log_expression'];full=z['transcriptome_mean_log_expression'];measured=z['common_measured'];native=z['native_gene_ids'];detection=z['expressing_cells']/z['cells'][:,None]
eligible=mm.celltype.isin(plan['primary_lineages'])&mm.cells.ge(30)
ref=mm[eligible];weights=1/ref.groupby('unit').unit.transform('size').to_numpy();weights/=weights.sum()
zs,variable,mu,sd=standardize(mx[eligible],measured,weights)
signed=np.full_like(mx,np.nan);signed[:,variable]=(mx[:,variable]-mu[variable])/sd[variable]*sign[variable]
ms=score(mm,signed,variable,'RelA_mouse','Primary')
nr=(stats.rankdata(full,axis=1)-1)/(full.shape[1]-1)-.5;index={g:i for i,g in enumerate(native)}
rank=np.full_like(mx,np.nan);rank[:,measured]=nr[:,[index[g] for g in projection.loc[measured,'ensembl']]]*sign[measured]
mr=score(mm,rank,measured,'RelA_mouse','Rank')
supported=np.zeros(len(core),bool)
for ct in plan['primary_lineages']:
    use=eligible&mm.celltype.eq(ct)
    supported|=(detection[use]>=.1).sum(0)>=3
supported&=variable
md=score(mm,signed,supported,'RelA_mouse','Detection-supported')
data['RelA_mouse']=dict(meta=mm,expression=mx,measured=measured,signed=signed,variable=variable,rankgene=rank,detection=detection,scores={'Primary':ms,'Rank':mr,'Detection-supported':md})
for j,g in enumerate(genes):references.append(dict(source='RelA_mouse',human_ensembl=g,reference_mean=mu[j],reference_SD=sd[j],measured=bool(measured[j]),variable=bool(variable[j]),detection_supported=bool(supported[j])))
np.savez_compressed(OUT/'data/mouse_score_arrays.npz',human_ensembl=genes.astype(str),profile_id=mm.profile_id.to_numpy(),signed=signed,variable=variable,rank=rank,measured=measured)
pd.DataFrame(coverage).to_csv(OUT/'results/measurement_coverage.csv',index=False)
pd.DataFrame(references).to_csv(OUT/'data/gene_reference_parameters.csv',index=False)
pd.concat([s for d in data.values() for s in d['scores'].values()],ignore_index=True).to_csv(OUT/'results/profile_scores.csv',index=False)

targets=['CRRM388']+branches+['IFN-list overlap','Outside IFN lists','Up contribution','Down contribution','Degranulation without LCN2']+contrast_targets+disjoint_targets
def target_family(t):
    if t=='CRRM388':return 'Total',12
    if t in branches:return 'Fixed branches',84
    if t in ['IFN-list overlap','Outside IFN lists']:return 'IFN components',24
    if t in ['Up contribution','Down contribution']:return 'Direction contributions',24
    if t in contrast_targets:return 'Direct component differences',24
    if t in disjoint_targets:return 'Disjoint component differences',24
    return 'LCN2 omission',12

effects=[];unitrows=[];gene_effects=[];gene_units=[];omissions=[]
for spec in plan['comparisons']:
    d=data[spec['source']];m=d['meta']
    for method,gp in d['scores'].items():
        for scope,case,control in [('Intervention',spec['case'],spec['control']),('Infection context',spec['context_case'],spec['context_control'])]:
            use=gp.celltype.eq(spec['celltype'])
            if spec['source']=='RelA_mouse':use&=gp.cells.ge(30)
            a=gp[use&gp.group.eq(case)];b=gp[use&gp.group.eq(control)]
            for target in targets:
                family,nfam=target_family(target)
                key='|'.join([scope,method,spec['key'],target])
                row=dict(test_id=key,key=spec['key'],source=spec['source'],celltype=spec['celltype'],method=method,scope=scope,case=case,control=control,score=target,family='|'.join([scope,method,family]),family_size=nfam,**infer(a[target],b[target]))
                effects.append(row)
                for role,g in [('case',a),('control',b)]:
                    for u,v in zip(g.unit,g[target]):unitrows.append(dict(test_id=key,role=role,unit=u,value=v))
for spec in plan['comparisons']:
    for method in ['Primary','Rank','Abundance rescaling','Detection-supported']:
        if method in data[spec['source']]['scores']:continue
        for scope,case,control in [('Intervention',spec['case'],spec['control']),('Infection context',spec['context_case'],spec['context_control'])]:
            for target in targets:
                family,nfam=target_family(target)
                effects.append(dict(test_id='|'.join([scope,method,spec['key'],target]),key=spec['key'],source=spec['source'],celltype=spec['celltype'],method=method,scope=scope,case=case,control=control,score=target,family='|'.join([scope,method,family]),family_size=nfam,estimate=np.nan,lower=np.nan,upper=np.nan,SE=np.nan,df=np.nan,P=np.nan,exact_P=np.nan,n_case=0,n_control=0,status='METHOD_INAPPLICABLE'))
ef=pd.DataFrame(effects)
for family,ix in ef.groupby('family').groups.items():
    n=int(ef.loc[ix,'family_size'].iloc[0]);assert len(ix)==n
    ef.loc[ix,'adjusted_P']=bh(ef.loc[ix,'P'],n);ef.loc[ix,'exact_adjusted_P']=bh(ef.loc[ix,'exact_P'],n)
ef.to_csv(OUT/'results/score_effects.csv',index=False)
pd.DataFrame(unitrows).to_csv(OUT/'data/inference_units.csv',index=False)
# Thresholds change eligibility only; retain primary reference and target families.
thresholds=[]
for threshold in [15,50]:
    for spec in plan['comparisons']:
        gp=data[spec['source']]['scores']['Primary'];use=gp.celltype.eq(spec['celltype'])
        if spec['source']=='RelA_mouse':use&=gp.cells.ge(threshold)
        a=gp[use&gp.group.eq(spec['case'])];b=gp[use&gp.group.eq(spec['control'])]
        for target in ['CRRM388']+branches+['IFN-list overlap','Outside IFN lists']:
            family,n=target_family(target)
            thresholds.append(dict(key=spec['key'],source=spec['source'],celltype=spec['celltype'],method=f'Minimum{threshold}cells',minimum_cells=threshold,score=target,family=family,family_size=n,**infer(a[target],b[target])))
th=pd.DataFrame(thresholds)
for (threshold,family),ix in th.groupby(['minimum_cells','family']).groups.items():th.loc[ix,'adjusted_P']=bh(th.loc[ix,'P'],int(th.loc[ix,'family_size'].iloc[0]))
th.to_csv(OUT/'results/threshold_sensitivities.csv',index=False)


ranges=[]
for spec in plan['comparisons']:
    d=data[spec['source']];gp=d['scores']['Primary']
    a=gp.celltype.eq(spec['celltype'])&gp.group.eq(spec['case'])
    b=gp.celltype.eq(spec['celltype'])&gp.group.eq(spec['control'])
    if spec['source']=='RelA_mouse':
        a&=gp.cells.ge(30);b&=gp.cells.ge(30)
    for score_name in ['CRRM388','Neutrophil degranulation']:
        mask=d['variable']&np.isin(genes,sets[score_name])
        values=d['signed'][:,mask]
        delta=values[a].mean(axis=0)-values[b].mean(axis=0)
        minus_one=(delta.sum()-delta)/(len(delta)-1)
        ranges.append(dict(key=spec['key'],score=score_name,estimate=delta.mean(),
                           omission_min=minus_one.min(),omission_max=minus_one.max(),members=len(delta)))
pd.DataFrame(ranges).to_csv(OUT/'results/member_omission_ranges.csv',index=False)

dump(OUT/'audit/scoring_receipt.json',dict(status='PASS',n_members=len(core)))
~~~~~~~~

### analysis/Result6_analysis/scripts/mouse_extract.py

<!-- source-file {"path":"results/06_host_perturbations/analysis/Result6_analysis/scripts/mouse_extract.py","bytes":4216,"sha256":"f2e469ee78a5a6ab66d2facd5c94a50edcd4bde36cb2a35ff30ae1bcf4b13cb8"} -->
~~~~~~~~python
import os
"""Reuse descriptor counts/annotations; aggregate once at source animal x lineage."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib, json, time
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

OUT=Path(__file__).resolve().parents[1]
RESOURCE=Path(os.environ['CRRM_RESOURCE_ROOT'])
def dump(path,value): path.write_text(json.dumps(value,indent=2)+'\n')
plan=json.loads((OUT/'parameters/analysis_plan_v1.json').read_text())
assert hashlib.sha256((OUT/'parameters/analysis_plan_v1.json').read_bytes()).hexdigest()==json.loads((OUT/'parameters/declaration_receipt.json').read_text())['plan_sha256']
meta=pd.read_csv(OUT/'data/mouse_profile_metadata.csv')
members=pd.read_parquet(OUT/'data/mouse_row_membership.parquet').sort_values('expression_row_index')
var=pd.read_parquet(RESOURCE/'DATA/curated_metadata/features/RelA_mouse_var.parquet')
mapping=pd.read_csv(OUT/'parameters/frozen_mouse_member_projection.csv')
core_ids=mapping.human_ensembl.to_numpy(dtype=str)
index={g:i for i,g in enumerate(var.native_gene_id)}
feature_indices=np.array([index.get(g,-1) for g in mapping.ensembl],dtype=int)
with np.load(RESOURCE/'DATA/curated_metadata/features/gene_availability/RelA_mouse.npz',allow_pickle=False) as z:
    assert np.array_equal(z['genes'].astype(str),var.feature_key.astype(str).to_numpy())
    av=z['availability'].all(axis=0)
measured=np.array([j>=0 and av[j] for j in feature_indices])
pos=np.flatnonzero(measured);selected=feature_indices[pos]
def hcol(h,name):
    g=h['obs'][name]
    if isinstance(g,h5py.Dataset): return g.asstr()[:] if h5py.check_string_dtype(g.dtype) else g[:]
    cats=g['categories'].asstr()[:];codes=g['codes'][:];return cats[codes]
start=time.monotonic()
with h5py.File(RESOURCE/'DATA/expression/RelA_mouse.h5ad','r') as h:
    n,p=map(int,h['X'].attrs['shape'])
    assert (n,p)==(len(members),len(var))
    assert np.array_equal(hcol(h,'cell_uid'),members.cell_uid.to_numpy())
    indptr=h['X/indptr'][:]
    sums=np.zeros((len(meta),p));raw=np.zeros((len(meta),len(mapping)));det=np.zeros_like(raw)
    counts=np.zeros(len(meta),int);host_counts=np.zeros(len(meta));log_depth=np.zeros(len(meta))
    memberships=members.profile_id.to_numpy();host=var.host_gene_flag.to_numpy(dtype=bool)
    for a in range(0,n,8000):
        b=min(a+8000,n);lo,hi=int(indptr[a]),int(indptr[b])
        x=sparse.csr_matrix((h['X/data'][lo:hi].astype(float),h['X/indices'][lo:hi],indptr[a:b+1]-lo),shape=(b-a,p))
        total=np.asarray(x[:,host].sum(1)).ravel()
        assert (total>0).all() and (x.data>=0).all() and np.isfinite(x.data).all()
        ids=memberships[a:b]
        agg=sparse.csr_matrix((np.ones(b-a),(ids,np.arange(b-a))),shape=(len(meta),b-a))
        xx=x.multiply((10000/total)[:,None]).tocsr();np.log1p(xx.data,out=xx.data)
        sums+=(agg@xx).toarray()
        sel=x[:,selected];raw[:,pos]+=(agg@sel).toarray()
        detected=sel.copy();detected.data[:]=1;det[:,pos]+=(agg@detected).toarray()
        counts+=np.bincount(ids,minlength=len(meta));host_counts+=np.bincount(ids,weights=total,minlength=len(meta));log_depth+=np.bincount(ids,weights=np.log1p(total),minlength=len(meta))
        if a==0 or b==n: print('Mouse profiles:',b,'/',n,'cells;',round(time.monotonic()-start,1),'s',flush=True)
    assert np.array_equal(counts,meta.cells.to_numpy())
    means=sums/counts[:,None];cx=np.full((len(meta),len(mapping)),np.nan);cx[:,pos]=means[:,selected]
    np.savez_compressed(OUT/'data/mouse_expression_profiles.npz',profile_ids=meta.profile_id.to_numpy(),mean_log_expression=cx,transcriptome_mean_log_expression=means,native_gene_ids=var.native_gene_id.to_numpy(dtype=str),human_ensembl=core_ids,common_measured=measured,sum_native_counts=raw,expressing_cells=det,cells=counts,host_counts=host_counts,mean_log_host_depth=log_depth/counts)
receipt=dict(status='PASS',completed_at=datetime.now(timezone.utc).isoformat(),cells=n,profile_rows=len(meta),native_features=p,mapped_common_CRRM=int(measured.sum()),wall_seconds=time.monotonic()-start,raw_counts_modified=False,annotations_recomputed=False)
dump(OUT/'audit/mouse_extraction_receipt.json',receipt)
print(json.dumps(receipt,indent=2))
~~~~~~~~

