# 3.3 Clinical associations

Figures 3, S3 and S4. Table 2 and Tables S3 and S4.

## Figure generation

### figures/figure_03_and_s03.py

<!-- source-file {"path":"results/03_clinical_associations/figures/figure_03_and_s03.py","bytes":13874,"sha256":"31fc6d5dc60003ebbac12ce8667fc758e78c2b80c996bb7cc5787c2262ac2c38"} -->
~~~~~~~~python
from pathlib import Path
import json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm
OUT=Path(__file__).resolve().parents[1]
plt.rcParams.update({'font.family':'Arial','font.size':7,'axes.labelsize':7,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'axes.linewidth':.55,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2,'ytick.major.size':0,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
UP='#BA603A';DOWN='#387C98';INK='#244B60';LIGHT='#A6B2B9';COL={'Healthy':'#8D969E','Mild':'#558F75','Moderate':'#D99B3B','Severe':'#B74742'};DS=['GSE246622','GSE69606','GSE105450'];branches=['IFN-alpha','IFN-gamma','TNF / NF-kB','TLR signaling','Neutrophil degranulation','RTK signaling','Microtubule'];blabel=['IFN-α','IFN-γ','TNF/NF-κB','TLR signaling','Granule\nannotation','RTK signaling','Microtubule'];rng=np.random.default_rng(20261120);audit=[]
read=lambda f:pd.read_csv(OUT/'tables'/f)
scores=read('07_sample_scores.csv');effects=read('09_total_clinical_effects.csv').set_index('dataset').loc[DS];fun=read('10_functional_clinical_effects.csv');comp=read('11_directional_contributions.csv');adj=read('17_covariate_adjusted_effects.csv');rec=read('18_paired_recovery_values.csv');recfx=read('19_paired_recovery_effects.csv');gene=read('27_infection_severity_gene_map.csv');relation=json.loads((OUT/'gene_relationship_summary.json').read_text())
def axmm(f,x,y,w,h):
 W,H=np.asarray(f.get_size_inches())*25.4;return f.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def textmm(f,x,y,s,**kw):
 W,H=np.asarray(f.get_size_inches())*25.4;return f.text(x/W,1-y/H,s,**kw)
def letter(f,x,y,s):textmm(f,x,y,s,fontsize=12,fontweight='bold',va='top')
def clean(ax,zero=None):
 ax.spines[['top','right']].set_visible(False)
 if zero=='x':ax.axvline(0,color='#ADB4B8',lw=.6,zorder=0)
 if zero=='y':ax.axhline(0,color='#ADB4B8',lw=.6,zorder=0)
def err(ax,r,y,color=INK,offset=0,marker='o',mfc=None):
 if not hasattr(ax,'_effect_intervals'):ax._effect_intervals=[]
 ax._effect_intervals.append((float(r.CI95_low),float(r.CI95_high)))
 ax.errorbar(r.effect,y+offset,xerr=[[r.effect-r.CI95_low],[r.CI95_high-r.effect]],fmt=marker,color=color,mfc=color if mfc is None else mfc,ms=3.3,lw=.85,capsize=1.5)
def cb(f,im,x,y,h,label,ticks):
 c=f.colorbar(im,cax=axmm(f,x,y,2,h));c.set_ticks(ticks);c.ax.tick_params(labelsize=7,length=1.5,pad=1);c.outline.set_linewidth(.4);c.set_label(label,labelpad=3)
def finish(f,stem,tag):
 # Extend an existing range only if an actual confidence interval would be clipped.
 for a in f.axes:
  if hasattr(a,'_effect_intervals'):
   oldlo,oldhi=a.get_xlim();lo=min(v[0] for v in a._effect_intervals);hi=max(v[1] for v in a._effect_intervals)
   if lo<oldlo or hi>oldhi:
    span=max(oldhi-oldlo,hi-lo);a.set_xlim(min(oldlo,lo-.04*span),max(oldhi,hi+.04*span))
    from matplotlib.ticker import MaxNLocator
    a.xaxis.set_major_locator(MaxNLocator(nbins=4))
 textmm(f,207,3,tag,fontsize=12,ha='right',va='top');f.canvas.draw();rend=f.canvas.get_renderer();W,H=f.bbox.width,f.bbox.height;outside=[];texts=[t for t in f.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text()]
 for t in texts:
  b=t.get_window_extent(rend)
  if not np.isfinite(b.extents).all() or b.x0<-.2 or b.y0<-.2 or b.x1>W+.2 or b.y1>H+.2:outside.append(dict(text=t.get_text(),bbox_px=[float(v) for v in b.extents]))
 for ext in ['pdf','svg','png']:f.savefig(OUT/'figures'/f'{stem}.{ext}',dpi=600 if ext=='png' else 300)
 audit.append(dict(figure=stem,width_mm=f.get_figwidth()*25.4,height_mm=f.get_figheight()*25.4,text_sizes_pt=sorted(set(t.get_fontsize() for t in texts)),all_text_inside_canvas=not outside,outside_text=outside,identifier=tag,identifier_pt=12,ordinary_pt=7,panel_letter_pt=12,single_compact_layout=True));plt.close(f)

f=plt.figure(figsize=(210/25.4,191/25.4))
letter(f,2.5,12,'A');ax=axmm(f,13,19,82,40);m=scores[scores.dataset.eq('GSE246622')];levels=['Healthy','Mild','Moderate','Severe'];vals=[m.loc[m.group.eq(g),'score_Total'].to_numpy() for g in levels]
b=ax.boxplot(vals,positions=np.arange(4),widths=.5,patch_artist=True,showfliers=False,medianprops=dict(color=INK,lw=.9),boxprops=dict(lw=.7),whiskerprops=dict(lw=.7),capprops=dict(lw=.7))
for i,g in enumerate(levels):
 b['boxes'][i].set_facecolor(COL[g]);b['boxes'][i].set_alpha(.3);ax.scatter(i+rng.uniform(-.19,.19,len(vals[i])),vals[i],s=3.5,c=COL[g],alpha=.65,edgecolors='none',zorder=2)
ax.set(xticks=np.arange(4),xticklabels=[f'{g}\nn = {len(v)}' for g,v in zip(levels,vals)],ylabel='CRRM score',xlabel='Clinical group');clean(ax,'y');textmm(f,15,16,'GSE246622; acute RSV and healthy reference',va='bottom')

letter(f,105,12,'B');ax=axmm(f,153,19,48,40)
for i,ds in enumerate(DS):err(ax,effects.loc[ds],i,color=INK if i<2 else LIGHT,marker='o' if i<2 else 's')
ax.axhline(1.5,color=LIGHT,lw=.6,ls=(0,(2,2)));ax.set(yticks=np.arange(3),yticklabels=['Whole blood: severe − mild\nGSE246622','PBMC: severe − mild\nGSE69606','Whole blood: inpatient − outpatient\nGSE105450'],ylim=(2.55,-.55),xlim=(-.27,.43),xticks=[-.2,0,.2,.4],xlabel='Mean score change (95% CI)');ax.tick_params(axis='y',pad=4);clean(ax,'x')

letter(f,2.5,76,'C');ax=axmm(f,36,82,59,35)
for metric,color,off in [('Up contribution',UP,-.14),('Down contribution',DOWN,.14)]:
 for i,ds in enumerate(DS):r=comp[comp.dataset.eq(ds)&comp.component.eq(metric)].iloc[0];err(ax,r,i,color=color,offset=off)
ax.axhline(1.5,color=LIGHT,lw=.6,ls=(0,(2,2)));ax.set(yticks=np.arange(3),yticklabels=DS,ylim=(2.5,-.5),xlim=(-.18,.46),xticks=[-.1,0,.2,.4],xlabel='Contribution to score change');clean(ax,'x');ax.legend(handles=[Line2D([],[],color=UP,marker='o',ms=3,label='Up'),Line2D([],[],color=DOWN,marker='o',ms=3,label='Down')],loc='lower right',bbox_to_anchor=(1,1.03),ncol=2,frameon=False,handlelength=.8,columnspacing=1)

letter(f,105,76,'D');ax=axmm(f,138,82,56,35);mat=fun.pivot(index='branch',columns='dataset',values='effect').reindex(index=branches,columns=DS);q=fun.pivot(index='branch',columns='dataset',values='BH_adjusted_P').reindex(index=branches,columns=DS);assert mat.notna().all().all();im=ax.imshow(mat,aspect='auto',interpolation='nearest',cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-1,vcenter=0,vmax=1));ax.axvline(1.5,color='white',lw=1.2)
for i in range(7):
 for j in range(3):
  if q.iloc[i,j]<.05:ax.text(j,i,'*',ha='center',va='center',fontsize=7,color='white' if abs(mat.iloc[i,j])>.6 else 'black')
ax.set(yticks=np.arange(7),yticklabels=blabel,xticks=np.arange(3),xticklabels=['Whole blood\n246622','PBMC\n69606','Hospitalization\n105450']);ax.tick_params(axis='x',length=0,pad=3);ax.spines[:].set_visible(False);cb(f,im,197,82,35,'Branch score change',[-1,0,1]);textmm(f,135,129,'* BH-adjusted P < 0.05',va='top')

letter(f,2.5,138,'E');ax=axmm(f,13,145,54,35)
for direction,color in [('up',UP),('down',DOWN)]:
 v=gene[gene.frozen_direction.eq(direction)];ax.scatter(v.Mild_minus_Healthy_adjusted_log_effect,v.Severe_minus_Mild_adjusted_log_effect,s=4.5,c=color,alpha=.7,edgecolors='none')
ax.axvline(0,color=LIGHT,lw=.6,zorder=0);ax.axhline(0,color=LIGHT,lw=.6,zorder=0);ax.set(xlabel='Mild − healthy (log effect)',ylabel='Severe − mild (log effect)');clean(ax);ax.text(.03,.96,f'ρ = {relation["Spearman_rho"]:.2f}',transform=ax.transAxes,va='top')
label_positions={'ICAM1':(.49,.72),'TNFAIP3':(.50,.40),'CXCL10':(.50,.20),'ISG15':(.73,.56)}
for name,pos in label_positions.items():
 r=gene[gene.display_symbol.eq(name)].iloc[0];ax.annotate(name,(r.Mild_minus_Healthy_adjusted_log_effect,r.Severe_minus_Mild_adjusted_log_effect),xytext=pos,textcoords='axes fraction',fontsize=7,arrowprops=dict(arrowstyle='-',lw=.4,color=LIGHT))

letter(f,74,138,'F');ax=axmm(f,98,145,40,35)
for model,color,off in [('unadjusted',LIGHT,-.12),('adjusted',INK,.12)]:
 for i,ds in enumerate(['GSE246622','GSE105450']):r=adj[adj.dataset.eq(ds)&adj.model.eq(model)].iloc[0];err(ax,r,i,color=color,offset=off)
ax.set(yticks=[0,1],yticklabels=['GSE246622','GSE105450'],ylim=(1.5,-.5),xlim=(-.2,.27),xticks=[-.2,0,.2],xlabel='Mean score change');clean(ax,'x');ax.legend(handles=[Line2D([],[],color=LIGHT,marker='o',ms=3,label='Unadj.'),Line2D([],[],color=INK,marker='o',ms=3,label='Adjusted')],loc='lower right',bbox_to_anchor=(1.02,1.02),ncol=2,frameon=False,handlelength=.7,columnspacing=.6)

letter(f,145,138,'G');ax=axmm(f,158,145,45,35)
for _,r in rec.iterrows():ax.plot([0,1],[r.acute_Total,r.recovery_Total],'-o',color=COL[r.group],lw=.7,ms=2.2,alpha=.7)
ax.plot([0,1],[rec.acute_Total.mean(),rec.recovery_Total.mean()],'-D',color=INK,lw=1.4,ms=3.8);ax.set(xticks=[0,1],xticklabels=['Acute','Recovery'],xlim=(-.2,1.2),ylabel='CRRM score',xlabel='Paired visit');clean(ax,'y');textmm(f,160,141,'GSE69606; 15 pairs',va='bottom')
finish(f,'Figure3_CRRM_clinical_associations','Liu et al. Fig3')

f=plt.figure(figsize=(210/25.4,186/25.4))
letter(f,2.5,12,'A');ax=axmm(f,14,19,47,35);sub=scores[scores.dataset.eq('GSE246622')];vals=[sub.loc[sub.group.eq(g),'age_days'].dropna().to_numpy()/30.4375 for g in levels];b=ax.boxplot(vals,positions=np.arange(4),widths=.55,patch_artist=True,showfliers=False,medianprops=dict(color=INK,lw=.7))
for patch,g in zip(b['boxes'],levels):patch.set_facecolor(COL[g]);patch.set_alpha(.45)
labels=[]
for short,g in zip(['HC','Mild','Mod.','Sev.'],levels):
 v=sub[sub.group.eq(g)];labels.append(f'{short}\nF {v.sex.eq("Female").mean()*100:.0f}%')
ax.set(xticks=np.arange(4),xticklabels=labels,ylabel='Age (months)');clean(ax);textmm(f,15,16,'GSE246622',va='bottom');ax=axmm(f,74,19,24,35);sub=scores[scores.dataset.eq('GSE105450')];b=ax.boxplot([sub.loc[sub.group.eq(g),'age_months'].to_numpy() for g in ['Outpatient','Inpatient']],widths=.5,patch_artist=True,showfliers=False,medianprops=dict(color=INK,lw=.7))
for patch in b['boxes']:patch.set_facecolor(LIGHT);patch.set_alpha(.5)
ax.set(xticks=[1,2],xticklabels=[f'Out\nF {sub.loc[sub.group.eq("Outpatient"),"sex"].eq("Female").mean()*100:.0f}%',f'In\nF {sub.loc[sub.group.eq("Inpatient"),"sex"].eq("Female").mean()*100:.0f}%']);clean(ax);textmm(f,74,16,'GSE105450',va='bottom')

letter(f,105,12,'B');ax=axmm(f,139,19,55,35);coverage=read('06_coverage_summary.csv').set_index('dataset');fc=read('08_functional_branch_coverage.csv');colDS=['GSE246622','GSE246622_RMA','GSE69606','GSE105450'];matrix=[]
for metric,denom in [('n_scored',452),('n_up',328),('n_down',124)]:matrix.append([coverage.loc[ds,metric]/denom for ds in colDS])
for branch in branches:matrix.append([fc.loc[fc.dataset.eq(ds)&fc.branch.eq(branch),'fraction_measured'].iloc[0] for ds in colDS])
im=ax.imshow(matrix,aspect='auto',interpolation='nearest',cmap='YlGnBu',vmin=.5,vmax=1);ax.set(yticks=np.arange(10),yticklabels=['Total','Up','Down','IFN-α','IFN-γ','TNF/NF-κB','TLR signaling','Granule','RTK signaling','Microtubule'],xticks=np.arange(4),xticklabels=['246622','RMA','69606','105450']);ax.tick_params(axis='x',length=0,pad=3);ax.spines[:].set_visible(False);cb(f,im,197,19,35,'Measured fraction',[.5,.75,1]);textmm(f,137,62,' / '.join(str(int(coverage.loc[d,"n_scored"])) for d in colDS)+' scored members',va='top')

letter(f,2.5,73,'C');ax=axmm(f,41,79,55,35);common=read('21_common_member_sensitivity.csv').set_index('dataset').loc[DS]
for i,ds in enumerate(DS):err(ax,effects.loc[ds],i,color=INK,offset=-.12);err(ax,common.loc[ds],i,color=UP,offset=.12)
ax.set(yticks=np.arange(3),yticklabels=DS,ylim=(2.5,-.5),xlim=(-.27,.43),xticks=[-.2,0,.2,.4],xlabel='Mean score change (95% CI)');clean(ax,'x');ax.legend(handles=[Line2D([],[],color=INK,marker='o',ms=3,label='Full'),Line2D([],[],color=UP,marker='o',ms=3,label='Common '+str(int(common.n_common.iloc[0])))],loc='lower right',bbox_to_anchor=(1.03,1.02),ncol=2,frameon=False,handlelength=.8,columnspacing=.8)

letter(f,105,73,'D');ax=axmm(f,145,79,57,35);st=read('24_hospitalization_study_strata.csv')
err(ax,effects.loc['GSE105450'],0,color=INK)
for i,(_,r) in enumerate(st.iterrows(),1):err(ax,r,i,color=LIGHT)
ax.set(yticks=[0,1,2],yticklabels=['Overall','Discovery','Validation'],ylim=(2.5,-.5),xlim=(-.31,.2),xticks=[-.3,0,.2],xlabel='Inpatient − outpatient');clean(ax,'x');textmm(f,146,76,'GSE105450; original study strata',va='bottom')

letter(f,2.5,134,'E');ax=axmm(f,34,141,30,32);loo=read('13_patient_deletion_influence.csv').groupby('contrast_key').effect.agg(['min','max'])
for i,ds in enumerate(DS):
 k=effects.loc[ds,'contrast_key'];ax.plot([loo.loc[k,'min'],loo.loc[k,'max']],[i,i],lw=2.2,color=LIGHT,solid_capstyle='round');ax.plot(effects.loc[ds,'effect'],i,'o',ms=3.2,color=INK)
ax.set(yticks=np.arange(3),yticklabels=DS,ylim=(2.5,-.5),xlabel='Deletion effect');clean(ax,'x');ax=axmm(f,73,141,25,32);boot=read('28_patient_bootstrap_gene_map.csv');split=read('29_disjoint_Mild_split_sensitivity.csv');bins=np.linspace(-1,1,31);ax.hist(boot.Spearman_rho,bins=bins,density=True,color=INK,alpha=.45,label='Bootstrap');ax.hist(split.mean_swapped_rho,bins=bins,density=True,color=UP,alpha=.6,label='Split mild');ax.axvline(relation['Spearman_rho'],color=INK,lw=.8,ls='--');ax.set(xlim=(-.35,.7),xticks=[0,.5],yticks=[],xlabel='Gene-effect ρ');clean(ax);ax.legend(loc='upper left',frameon=True,facecolor='white',edgecolor='none',framealpha=.95,handlelength=.7,handletextpad=.4,borderpad=.2,labelspacing=.2)

letter(f,105,134,'F');ax=axmm(f,141,141,60,32)
for i,b in enumerate(branches):
 r=recfx[recfx.metric.eq(b)].iloc[0];err(ax,r,i,color=INK if r.branch_BH7_P<.05 else LIGHT)
ax.set(yticks=np.arange(7),yticklabels=blabel,ylim=(6.5,-.5),xlim=(-1.75,.5),xticks=[-1.5,-1,-.5,0,.5],xlabel='Recovery − acute branch score');clean(ax,'x')
finish(f,'FigureS3_CRRM_clinical_sensitivity','Liu et al. FigS3')
(OUT/'logs/figure_layout_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
for r in audit:print(r)
~~~~~~~~

### figures/figure_s04.py

<!-- source-file {"path":"results/03_clinical_associations/figures/figure_s04.py","bytes":8530,"sha256":"252f365eb4d97d792ebf67db2f1bcd7d00467ede5e833c98cc966903b839e850"} -->
~~~~~~~~python
from pathlib import Path
import json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
OUT=Path(__file__).resolve().parents[1]
plt.rcParams.update({'font.family':'Arial','font.size':7,'axes.labelsize':7,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'axes.linewidth':.55,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2,'ytick.major.size':0,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
BLUE='#387C98';ORANGE='#BA603A';INK='#244B60';GREY='#A6B2B9';colors={'GSE246622':BLUE,'GSE69606':ORANGE,'GSE105450':GREY};DS=['GSE246622','GSE69606'];read=lambda f:pd.read_csv(OUT/'tables'/f)
ab=read('07_LCN2_ablation_effects.csv');models=read('08_conditional_clinical_models.csv');infl=read('10_every_gene_omission_influence.csv');cm=read('17_measured_composition_models.csv');perf=read('20_descriptive_out_of_fold_comparison.csv');rec=read('14_paired_recovery_ablation.csv')
f=plt.figure(figsize=(210/25.4,187/25.4))
def axmm(x,y,w,h):return f.add_axes([x/210,1-(y+h)/187,w/210,h/187])
def textmm(x,y,text,**kw):return f.text(x/210,1-y/187,text,**kw)
def letter(x,y,text):textmm(x,y,text,fontsize=12,fontweight='bold',va='top')
def clean(ax):
    ax.spines[['top','right']].set_visible(False);ax.axvline(0,color=GREY,lw=.6,zorder=0)
def err(ax,r,y,color,marker='o',mfc=None):
    if not hasattr(ax,'_effect_intervals'):ax._effect_intervals=[]
    ax._effect_intervals.append((float(r.CI95_low),float(r.CI95_high)))
    ax.errorbar(r.effect,y,xerr=[[r.effect-r.CI95_low],[r.CI95_high-r.effect]],fmt=marker,ms=3.3,lw=.85,color=color,mfc=color if mfc is None else mfc,capsize=1.5)

letter(2.5,13,'A');ax=axmm(43,23,52,36)
for k,ds in enumerate(DS):
    for j,target in enumerate(['CRRM25','CRRM24','CRRMDisjoint']):err(ax,ab[ab.dataset.eq(ds)&ab.target.eq(target)].iloc[0],j+(-.12 if k==0 else .12),colors[ds])
ax.set(yticks=range(3),yticklabels=['Full subset','LCN2 omitted','LCN2 and IFN\nmembers omitted'],ylim=(2.48,-.48),xlim=(-.05,1.52),xticks=[0,.5,1,1.5],xlabel='Severe − mild (95% CI)');clean(ax)
handles=[Line2D([],[],color=colors[ds],marker='o',ms=3,lw=.8,label=ds) for ds in DS]
ax.legend(handles=handles,loc='lower right',bbox_to_anchor=(1,1.04),ncol=2,frameon=False,handlelength=.6,columnspacing=.7,borderaxespad=0)

letter(105,13,'B');ax=axmm(154,23,49,36)
full=read('editorial_full_branch_models.csv')
for k,ds in enumerate(DS):
    for j,model in enumerate(['Clinical','Clinical+IFNUnion','Clinical+Zhang10','Clinical+Zhang10+IFNUnion']):
        both=[full[full.dataset.eq(ds)&full.model.eq(model)].iloc[0],
              models[models.dataset.eq(ds)&models.target.eq('CRRM24')&models.model.eq(model)].iloc[0]]
        for q,r in enumerate(both):
            err(ax,r,j+(k-.5)*.46+(q-.5)*.19,colors[ds],marker='o' if q==0 else 's',
                mfc=colors[ds] if q==0 else 'white')
ax.legend(handles=[Line2D([],[],marker='o',ls='none',color=INK,label='Full'),
                   Line2D([],[],marker='s',ls='none',color=INK,mfc='white',label='LCN2 omitted')],
          loc='lower right',bbox_to_anchor=(1,1.035),ncol=2,frameon=False,handlelength=.55)
ax.set(yticks=range(4),yticklabels=['Clinical factors','+ IFN reference','+ Published panel','+ Both references'],ylim=(3.5,-.5),xlim=(-1.2,1.85),xticks=[-1,0,1],xlabel='Conditional severity difference');clean(ax)

letter(2.5,75,'C');ax=axmm(43,86,52,30);rng=np.random.default_rng(20261122)
for j,ds in enumerate(DS):
    d=infl[infl.dataset.eq(ds)&infl.model.eq('Clinical')];r=models[models.dataset.eq(ds)&models.target.eq('CRRM24')&models.model.eq('Clinical')].iloc[0]
    ax.plot([d.effect.min(),d.effect.max()],[j,j],color=colors[ds],lw=1,zorder=1);ax.scatter(d.effect,j+rng.uniform(-.12,.12,len(d)),color=colors[ds],s=7,alpha=.65,edgecolors='none');ax.plot(r.effect,j,marker='D',color=INK,ms=4,ls='none',zorder=3)
ax.set(yticks=[0,1],yticklabels=['Whole blood\nGSE246622','PBMC\nGSE69606'],ylim=(1.48,-.48),xlim=(.18,.91),xticks=[.2,.4,.6,.8],xlabel='Severity effect after member omission');clean(ax)
ax.legend(handles=[Line2D([],[],marker='D',color=INK,ls='none',ms=3,label='All remaining'),Line2D([],[],marker='o',color=BLUE,ls='none',ms=3,label='One more omitted')],loc='lower right',bbox_to_anchor=(1,1.05),ncol=2,frameon=False,handlelength=.5,columnspacing=.7,borderaxespad=0)

letter(105,75,'D');ax=axmm(154,86,49,30)
for j,typ in enumerate(['Measured_myeloid','Measured_CLR3']):
    for k,state in enumerate(['before','after']):
        r=cm[cm.model.eq(typ+'__Same_cases_'+state+'_composition')].iloc[0];err(ax,r,j+(-.12 if k==0 else .12),GREY if k==0 else BLUE,marker='s' if k==0 else 'o',mfc='white' if k==0 else BLUE)
ax.set(yticks=[0,1],yticklabels=['Myeloid fractions\n'+str(int(cm.loc[cm.model.eq("Measured_myeloid__Same_cases_after_composition"),"n"].iloc[0]))+' matched cases','All-cluster CLR PCs\n'+str(int(cm.loc[cm.model.eq("Measured_CLR3__Same_cases_after_composition"),"n"].iloc[0]))+' complete cases'],ylim=(1.5,-.5),xlim=(-.4,.82),xticks=[-.4,0,.4,.8],xlabel='Conditional severity difference');clean(ax)
ax.legend(handles=[Line2D([],[],marker='s',color=GREY,mfc='white',ms=3,lw=.8,label='Before'),Line2D([],[],marker='o',color=BLUE,ms=3,lw=.8,label='After')],loc='lower right',bbox_to_anchor=(1,1.05),ncol=2,frameon=False,handlelength=.6,columnspacing=1,borderaxespad=0)

letter(2.5,132,'E');ax=axmm(43,143,52,30)
perf=read('explicit_granule_prediction.csv')
for j,ds in enumerate(DS+['GSE105450']):
    for q,r in enumerate(perf[perf.dataset.eq(ds)].itertuples(index=False)):
        for k,(metric,mark) in enumerate([('logloss','s'),('Brier','o')]):
            gain=100*getattr(r,metric+'_improvement')/getattr(r,'Baseline_'+metric)
            ax.plot(gain,j+(q-.5)*.36+(k-.5)*.15,marker=mark,color=colors[ds],ms=3.8,ls='none',
                    mfc=colors[ds] if r.augmented_score=='Full 24-gene score' else 'white')
ax.axhline(1.5,color=GREY,lw=.5,ls=(0,(2,2)));ax.set(yticks=range(3),yticklabels=['GSE246622','GSE69606','Hospitalization\nGSE105450'],ylim=(2.5,-.5),xlim=(-2.5,7.0),xticks=[-2,0,2,4,6],xlabel='Held-out loss reduction (%)');clean(ax)
ax.legend(handles=[Line2D([],[],marker='s',color=INK,ls='none',ms=3,label='Log loss'),Line2D([],[],marker='o',color=INK,ls='none',ms=3,label='Brier')],loc='lower right',bbox_to_anchor=(1,1.05),ncol=2,frameon=False,handlelength=.5,columnspacing=1,borderaxespad=0)

textmm(43,182,'Filled: full; open: LCN2 omitted',va='top')
letter(105,132,'F');ax=axmm(154,143,49,30)
metrics=['CRRM25','CRRM24','CRRMDisjoint','Zhang10','IFNUnion'];labels=['Full subset','LCN2 omitted','LCN2 and IFN\nmembers omitted','Published panel','IFN reference']
for j,metric in enumerate(metrics):err(ax,rec[rec.metric.eq(metric)].iloc[0],j,INK if metric.startswith('CRRM') else GREY)
ax.set(yticks=range(5),yticklabels=labels,ylim=(4.5,-.5),xlim=(-1.85,.1),xticks=[-1.5,-1,-.5,0],xlabel='Recovery − acute (95% CI)');clean(ax)

textmm(207,3,'Liu et al. FigS4',fontsize=12,ha='right',va='top')
for a in f.axes:
    if hasattr(a,'_effect_intervals'):
        oldlo,oldhi=a.get_xlim();lo=min(v[0] for v in a._effect_intervals);hi=max(v[1] for v in a._effect_intervals)
        if lo<oldlo or hi>oldhi:
            span=max(oldhi-oldlo,hi-lo);a.set_xlim(min(oldlo,lo-.04*span),max(oldhi,hi+.04*span))
            from matplotlib.ticker import MaxNLocator
            locator=MaxNLocator(nbins=4)
            xmin,xmax=a.get_xlim()
            a.set_xticks([v for v in locator.tick_values(xmin,xmax) if xmin<=v<=xmax])
f.canvas.draw();rend=f.canvas.get_renderer();outside=[];texts=[t for t in f.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text()]
for t in texts:
    b=t.get_window_extent(rend)
    if not np.isfinite(b.extents).all() or b.x0<-.2 or b.y0<-.2 or b.x1>f.bbox.width+.2 or b.y1>f.bbox.height+.2:outside.append(dict(text=t.get_text(),bbox_px=b.extents.tolist()))
for ext in ['pdf','svg','png']:f.savefig(OUT/'figures'/f'FigureS4_CRRM_incremental_information.{ext}',dpi=600 if ext=='png' else 300)
f.savefig(OUT/'logs/FigureS4_preview.png',dpi=150)
audit=dict(width_mm=210,height_mm=187,ordinary_pt=7,panel_letters_pt=12,identifier_pt=12,text_sizes_pt=sorted(set(t.get_fontsize() for t in texts)),all_text_inside_canvas=not outside,outside_text=outside,single_compact_layout=True)
(OUT/'logs/figure_layout_audit.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2)+'\n');print(json.dumps(audit,ensure_ascii=False))
~~~~~~~~

## Analysis and supplementary workflows

### analysis/clinical/parameters/clinical_analysis_plan_v1.json

<!-- source-file {"path":"results/03_clinical_associations/analysis/clinical/parameters/clinical_analysis_plan_v1.json","bytes":10368,"sha256":"fa705f9df1f1510bdcd5ce99233bbc7021be51359a5ec325c0dc0fbeba5a88cf"} -->
~~~~~~~~json
{
  "version": "Result3_v1_before_new388clinical_scores",
  "declared_at": "2026-11-12T12:05:41.017736+00:00",
  "scope": "Clinical associations,functional responses,infection-versus-severity relationships,andpaired recovery;no single-cell jobs",
  "language": "American English",
  "members": {
    "total": 388,
    "up": 280,
    "down": 108,
    "selection_and_weights_changed": false
  },
  "inputs": [
    {
      "path": "$PRIOR_ANALYSIS/phase18_Result2_external_response_20261112/parameters/frozen_CRRM388.csv",
      "bytes": 108920,
      "sha256": "a6d45a6a0fe5818f4215474fdf6fac7caa5207ab3182484027d885b10764652f"
    },
    {
      "path": "$PRIOR_ANALYSIS/phase18_Result2_external_response_20261112/parameters/frozen_functional_branches.csv",
      "bytes": 19163,
      "sha256": "82c72f51d9955899fd06c31439948f40b267f0b98aa6084b030d96b9de0b9030"
    },
    {
      "path": "$PROJECT_ROOT/data/metadata/GSE246622_gse.rds",
      "bytes": 90575910,
      "sha256": "8ab41653918af497735242bbaf45abab7c750c785ebf90db8fab401ccffff699"
    },
    {
      "path": "$PROJECT_ROOT/data/raw/GSE246622/GSE246622_annotation_data.xlsx",
      "bytes": 1519142,
      "sha256": "788a99759500c7d6b691c216fd1db0fdca516a876cc51060d077202cd3f7e354"
    },
    {
      "path": "$PROJECT_ROOT/data/raw/GSE246622/GSE246622_Matrix_table_batch_corrected.xlsx",
      "bytes": 165343230,
      "sha256": "bd8f195cb2ecfd492f2d238d4718e2febcd87315437527049d3f1bcac82552a4"
    },
    {
      "path": "$PROJECT_ROOT/data/raw/GSE246622/GSE246622_log2_RMA_normalized.xlsx",
      "bytes": 164894530,
      "sha256": "8e329550fd2e18e89d93714b793ebdb6e8c03e7ff3aa9a4bacabfc4cb023528f"
    },
    {
      "path": "$PROJECT_ROOT/data/processed/phase1_validation/GSE246622_expression_matrix.csv",
      "bytes": 203844180,
      "sha256": "4adba194328efaf9265a95cdbc9ada8b8de17496fea7cc8fc98ef9c9e648d28a"
    },
    {
      "path": "$PROJECT_ROOT/data/processed/phase1_validation/GSE246622_sample_metadata.csv",
      "bytes": 92484,
      "sha256": "bb758cc4ff77ce7ea57db327e69498c37ad3624832d71c589f53a3b5b842c23d"
    },
    {
      "path": "$PROJECT_ROOT/scripts/42_phase1_prepare_validation_microarray_inputs.R",
      "bytes": 7358,
      "sha256": "3761356de51e96da78d20315ac9c2a907f75dab2bf3ea1b8b4d9fdf1f74794a5"
    },
    {
      "path": "$PROJECT_ROOT/data/raw/GSE105450/GSE105450_series_matrix.txt.gz",
      "bytes": 21027325,
      "sha256": "ae0839190bfce31ebf99c08852cf61f721533528783b8f4d1da29dc808405157"
    },
    {
      "path": "$PROJECT_ROOT/data/raw/GSE69606/GSE69606_series_matrix.txt.gz",
      "bytes": 6292080,
      "sha256": "7d423b4f71c2a26a631de0a1ea53ce763e1cfb0b0661bd7989ca65868878c50b"
    },
    {
      "path": "$PROJECT_ROOT/data/metadata/GPL10558_annotation.rds",
      "bytes": 12254295,
      "sha256": "a4fb1fe96ecbedd9324d2a3a9857fae3bbe8f4cf94bd7ddb3370da7ae5709192"
    },
    {
      "path": "$PROJECT_ROOT/data/metadata/GPL570_annotation.rds",
      "bytes": 10248381,
      "sha256": "adaf71851a84558cd5192c027874bfb1c89c29220b4621f8413636743f04cd9b"
    },
    {
      "path": "$PROJECT_ROOT/results/Final_Figure6/Figure6E_longitudinal_resolution/source_tables/Fig6D_verified_sample_pairs.csv",
      "bytes": 1526,
      "sha256": "8ef75812a1b6621bc4e52a8f0823d57203a577b692b95d4587afd53be78ea542"
    }
  ],
  "retrospective": true,
  "legacy_70_results_known": true,
  "legacy_scores_used_as_inputs": false,
  "datasets": {
    "GSE246622": {
      "tissue": "Whole blood",
      "role": "Primary graded-severity cohort",
      "expression": "Author batch-corrected GEOExpressionSet;verify against native batch-corrected workbook",
      "inclusion": "Healthy reference plus acuteRSVvisit with recordedMild/Moderate/Severe labels;exclude convalescence and missing-grade samples",
      "scaling_reference": "All313retainedhealthy/acute profiles",
      "expected_counts": {
        "Healthy": 56,
        "Mild": 87,
        "Moderate": 116,
        "Severe": 54
      },
      "age_unit": "Days",
      "covariates": "Natural cubic age spline df3 plus sex;collection site is unavailable publicly and is not fabricated",
      "sensitivity": "Separately score providedRMA-only matrix using the same frozen signs and primary sample block"
    },
    "GSE69606": {
      "tissue": "PBMC",
      "role": "Independent severity replication and paired recovery",
      "expression": "Deposited normalized array",
      "scaling_reference": "26acute profiles only;project recovery with acute mean/SD",
      "expected_counts": {
        "AcuteMild": 9,
        "AcuteModerate": 9,
        "AcuteSevere": 8,
        "Recovery": 17
      },
      "pairing": "Exact disease-group and patient-number equality in GEOtitles;expected15complete pairs,7Moderate+8Severe;cross-check existing pairing manifest",
      "covariates": "Individual age/sex unavailable in deposited matrix;do not impute group averages"
    },
    "GSE105450": {
      "tissue": "Whole blood",
      "role": "Hospitalization sensitivity;not a strict severity-grade replication",
      "expression": "Deposited background-corrected array;log2(pmax(x,0)+1)if99thpercentile>100",
      "inclusion": "RSVInpatient56 andRSVOutpatient33 only;allHealthyprofiles excluded,including documented technical control replicates",
      "scaling_reference": "89RSVcases only",
      "covariates": "Age in months,sex,and originalDiscovery/Validationstratum;strata are not separate cohorts"
    }
  },
  "mapping": {
    "human": "Resolve each probe uniquely against the full human reference before restricting to388. Use unique authorEnsemblID if present;exclude multiple IDs and unambiguous source-ID/symbol conflicts. With absent authorEnsembl,use official-symbol then unique-alias links. Multiple unique probes pergene collapse by median log expression.",
    "missing": "Exclude incomplete probes across the retained matrix;do not impute missing genes",
    "variance_guard": "ReferenceSD>1e-8",
    "eligibility": "At least70%total388 and50%ofeachdirection;branch>=5genes and>=50%frozenmembers;minimum2units percomparison arm"
  },
  "scores": {
    "total": "Equal-weight mean of fixed-sign within-reference gene z scores",
    "contributions": "Up and sign-reversed down sums divided by total measured members;exactly additive",
    "branches": "The same7fixed overlapping annotation subsets used inFig2;do not infer or force5modules",
    "RMA": "Sensitivity only;do not select between source matrices by outcome"
  },
  "primary_tests": [
    {
      "key": "GSE246622_Severe_Mild",
      "dataset": "GSE246622",
      "positive": "Severe",
      "reference": "Mild",
      "model": "Welch mean-score difference and95%tCI"
    },
    {
      "key": "GSE69606_Severe_Mild",
      "dataset": "GSE69606",
      "positive": "Severe",
      "reference": "Mild",
      "model": "Welch mean-score difference and95%tCI"
    }
  ],
  "inference": {
    "primary": "Two-sided model-based P;Holm across2planned strictSevere-vs-Mildtotal tests;keep family size2ifunavailable",
    "resampling": "Exact independent label allocations if<=100000;otherwise19999fixed-seed labels;separateHolm2sensitivity",
    "functional": "BH across14plannedbranch-by-strictcohort tests;hospitalization7tests separately;paired recovery7branches separately",
    "components": "BH4over2directionsx2strictcohorts;hospitalization2separately",
    "graded": "WithinRSVonly:Kruskal-Wallis andSpearman ordinal trend descriptive/secondary;do not assume monotonicity;pairwise3grade comparisons BH3percohort",
    "adjustment": "Score outcome models on identical complete-case samples:unadjusted and adjustedOLS withHC3SE and residual-df tCI. MainGSE246622Severe/Mild:natural age spline3df+sex;GSE105450Inpatient/Outpatient:age+sex+originalstratum. BH2across adjustedtotal effects,secondary.",
    "recovery": "15verified pairs:recovery-minus-acute total and95%pairedtCI,pairedtPplus exact sign-flip sensitivity;no unpaired substitute;this is the sameGSE69606family"
  },
  "gene_comparison": {
    "dataset": "GSE246622",
    "primary": "Native log-expression effects from one model includingHealthy/Mild/Moderate/Severe,age spline3df,andsex;infection=Mild-Healthy;severity=Severe-Mild",
    "members": "Allmeasuredfrozen genes;no externalDEGfilter",
    "uncertainty": "1000patientbootstraps stratified by clinicalgroup,holding model basis and gene scaling fixed;resample sharedMildpatients jointly for both contrasts. SpearmanrhoCI;no gene-independent correlationP.",
    "coupling_sensitivity": "200prespecified balancedrandomMildsplits:use disjointMildhalves forinfection andseverity contrasts,then swap roles;report distribution rather than cherry-pick a split",
    "labels": [
      "ICAM1",
      "TNFAIP3",
      "CXCL10",
      "ISG15"
    ],
    "interpretation": "Descriptive relationship between infection andseverity effects;do not infer pathogenic/protective gene classes or scalar causation"
  },
  "sensitivities": [
    "Common measured members across3clinical contexts,with originalsigns and scaling",
    "Whole patient/sample deletion influence in primary contrasts,holding scaling fixed",
    "RMA-only primary-cohort sensitivity",
    "GSE105450Discovery/Validationstratum effects,not independent studies",
    "Clinical covariate distributions and available age/sex strata",
    "Recovery fullbranch effects and exact pairing ledger"
  ],
  "display": {
    "width_mm": 210,
    "height": "Compact natural height only",
    "ordinary_font": "Arial7pt",
    "panel_letters": "Arialbold12pt",
    "author_identifier": "Liu et al. Fig3 /FigS3,Arial12pt",
    "workflow_panel": false,
    "heatmap_numeric_cells": false
  },
  "panels": {
    "Fig3": [
      "Aprimarygradedscore",
      "Bcohorteffects",
      "Cup/downcontributions",
      "Dfixedfunctionalresponses",
      "Einfection_vs_severity_geneeffects",
      "Fcovariateadjustment",
      "Gpairedrecovery"
    ],
    "FigS3": [
      "Aclinicalcovariates",
      "Bmeasuredcoverage",
      "Ccommonsubsetsensitivity",
      "Dhospitalizationstrata",
      "Epatientbootstrap/influence",
      "Frecoverybranches"
    ]
  },
  "interpretation": "Clinical association inwholeblood/PBMC;clinicalendpoints and tissues shown separately;no prediction,diagnosis,causalclaim,pooled care/severity effect,or outcome-driven gene redefinition"
}
~~~~~~~~

### analysis/clinical/parameters/declaration_receipt.json

<!-- source-file {"path":"results/03_clinical_associations/analysis/clinical/parameters/declaration_receipt.json","bytes":357,"sha256":"3cdce9370d44c8cc9d49b4c267354b1778e704ae1a864dd10fb6febed7e3537a"} -->
~~~~~~~~json
{
  "plan_sha256": "fa705f9df1f1510bdcd5ce99233bbc7021be51359a5ec325c0dc0fbeba5a88cf",
  "core_sha256": "a6d45a6a0fe5818f4215474fdf6fac7caa5207ab3182484027d885b10764652f",
  "branches_sha256": "82c72f51d9955899fd06c31439948f40b267f0b98aa6084b030d96b9de0b9030",
  "declared_at": "2026-11-12T12:05:41.017736+00:00",
  "before_new_clinical_388_scores": true
}
~~~~~~~~

### analysis/clinical/scripts/clinical_models.py

<!-- source-file {"path":"results/03_clinical_associations/analysis/clinical/scripts/clinical_models.py","bytes":20360,"sha256":"aac34fcc50f0090d4d82b3fcfb2d7eb08f2e99ccd8e5c8578b88f49dd6aad74a"} -->
~~~~~~~~python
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
~~~~~~~~

### analysis/clinical_incremental/parameters/declaration_receipt.json

<!-- source-file {"path":"results/03_clinical_associations/analysis/clinical_incremental/parameters/declaration_receipt.json","bytes":221,"sha256":"8ece4f03b18b507cc080e8c34bbcb33606de1927e76539f004a6d822b63d2a0d"} -->
~~~~~~~~json
{
  "plan_sha256": "7c440af9646fd209f72d4a1d48a327f76cab7314d46914e062168541036e30e8",
  "declared_at": "2026-11-12T13:34:46.787483+00:00",
  "prior_Result3_known": true,
  "this_round_test_results_not_inspected": true
}
~~~~~~~~

### analysis/clinical_incremental/parameters/execution_receipt.json

<!-- source-file {"path":"results/03_clinical_associations/analysis/clinical_incremental/parameters/execution_receipt.json","bytes":321,"sha256":"5ae7e2538fe738517dad9c884eec6fc6890d000096716d2d3e18a702ef971c03"} -->
~~~~~~~~json
{
  "plan_sha256": "7c440af9646fd209f72d4a1d48a327f76cab7314d46914e062168541036e30e8",
  "amendment_sha256": "c0f112a72229ba4f10888ae88a992df4f6178a0e65f3cc81040996eec9817834",
  "resolved_members_sha256": "129a7c7fc4de44590aa14904d42df58ef3f0910a260a709928a9ff95c6a0512e",
  "prior_scientific_results_unchanged": true
}
~~~~~~~~

### analysis/clinical_incremental/parameters/exploration_plan_v1.json

<!-- source-file {"path":"results/03_clinical_associations/analysis/clinical_incremental/parameters/exploration_plan_v1.json","bytes":11422,"sha256":"7c440af9646fd209f72d4a1d48a327f76cab7314d46914e062168541036e30e8"} -->
~~~~~~~~json
{
  "phase": "22_Result3_incremental_information",
  "version": 1,
  "declared_at": "2026-11-12T13:34:46.787483+00:00",
  "status": "EXPLORATORY_AFTER_PRIOR_RESULT3",
  "prior_results_known": true,
  "new_round_scores_and_tests_not_run": true,
  "question": "Does the frozen degranulation-annotated CRRM subset retain clinical association beyond a shared marker, published neutrophil genes, IFN transcription, and available measured cellular composition?",
  "unchanged": "388genes,signs,previous samples,reference scaling,probe mapping,primary Result3 findings;no full single-cell or rawFCS work",
  "cohorts": {
    "GSE246622": "Primary source:author batch-corrected;313profiles;strictSevere54/Mild87;age spline3df and sex from frozen model",
    "GSE69606": "Independent study:26acute plus17recovery;strictSevere8/Mild9;no individual covariate imputation;15verifiedModerate/Severe pairs",
    "GSE105450": "Hospitalization sensitivity only;89cases;age/sex/originalstratum",
    "GSE246622_RMA": "Same-source matrix sensitivity;not a fourth independent study"
  },
  "scoring": {
    "mapping": "Use existing full-reference unambiguous complete-probe mapping before selecting target genes;median eligible log-expression probes;no alternate mapping tuned by outcome",
    "scaling": "Exactly previous source reference blocks:313main,26acutePBMC,89hospital cases;recovery projected on acute mean/SD;SD>1e-8",
    "candidate_sets": [
      "Frozen25degranulation subset",
      "Frozen subset minus LCN2 (24nominal)",
      "Frozen subset minus LCN2 and HallmarkIFN union members (disjoint sensitivity)"
    ],
    "comparators": {
      "Zhang10": [
        "CEACAM8",
        "PADI4",
        "LTF",
        "MPO",
        "LCN2",
        "BPI",
        "PGLYRP1",
        "CAMP",
        "ELANE",
        "ARG1"
      ],
      "ZhangSeverityPair": [
        "ARG1",
        "PADI4"
      ],
      "IFNUnion": "Exact union HALLMARK_INTERFERON_ALPHA_RESPONSE and HALLMARK_INTERFERON_GAMMA_RESPONSE from frozen2026.1GMT"
    },
    "comparator_algorithm": "Equal-weight mean gene-z,explicitly constructed for this comparison;not the original validated classifier;gene lists unchanged",
    "coverage": "Candidate:>=5genes and>=50%nominal;Zhang10>=7/10;IFN>=70%nominal unique gene members;pair requires2/2;no imputation;failed models retained as unavailable"
  },
  "focal_tests": {
    "LCN2_ablation": "Two strict Severe-minus-Mild Welch effects of24candidate;95%CI;Holm2;paired recovery ablation separate single secondary pairedt+32768exactsignflips",
    "incremental": "Focal conditional difference:CRRM24 score~intercept+Severe+Zhang10+IFNUnion+frozen clinical covariates;HC3SE,tCI,residualdf;Holm2 across strict cohorts;this is conditional association,not causal or predictive validation",
    "nested_models": [
      "Clinical only",
      "Clinical+Zhang10",
      "Clinical+IFNUnion",
      "Clinical+Zhang10+IFNUnion"
    ],
    "disjoint_sensitivity": "Repeat focal two-cohort conditional model with LCN2/IFN-disjoint candidate;Holm2,secondary",
    "published_pair_sensitivity": "CRRM24~Severe+ZhangSeverityPair+IFNUnion+clinical;Holm2,secondary",
    "full_CRRM_sensitivity": "Frozen total388~Severe+Zhang10+IFNUnion+clinical;Holm2,secondary",
    "direct_branch_contrast": "CRRM24minusIFNUnion on common mean gene-z scale;Severe-minus-Mild HC3 difference with frozen clinical covariates;Holm2,secondary;not inferred from significance/no-significance comparison",
    "care_and_RMA": "All corresponding effects reported as endpoint/source sensitivities without counting them as strict replication"
  },
  "influence": {
    "gene": "Omit every measured member once from CRRM24;hold reference gene scaling fixed;report all effects,conditional effects,and ranges;not independentreplications orconfidenceintervals;no selected replacement gene set",
    "patient": "Delete every clinical unit once from focal conditional model,holding original gene scaling fixed;report influence ranges,not confidence intervals",
    "gene_effects": "All frozen25members in each strict cohort;HC3 clinical-adjusted single-gene effects,BH across50planned tests;no gene filtering for main candidate"
  },
  "cellular_composition": {
    "measured_source": "Author RESCEU repository commitc16315dbd28fcab727c70a10f238dbfbb2a0ce6e,datTraits_counts.txt:66rows,256CyTOFcluster proportions",
    "alignment": "Exact author Aros sample ID only;no strippingrr or guessing links;retain frozenGEO clinical grades;author hospitalization/ventilation grade is a different variable",
    "expected_coverage": "60exact matches to frozen313;59with complete clusters113/114/221 (21Mild,26Moderate,12Severe);42completeall256 (16Mild,18Moderate,8Severe);counts inspected before new scores",
    "targeted": "Sum author progenitor neutrophil clusters113+114 and author progenitor monocyte cluster221;arcsin(sqrt(proportion));pre-existing paper annotation;does not represent totalneutrophil/monocytecount",
    "broad": "Complete256cluster vectors only;renormalize rows;CLR with fixed1e-6 pseudocount;PCA fitted to42matchedcompletecases without severity labels;top3PCs fixed,never selected by association",
    "models": "On identical complete cases compare clinical+Zhang10+IFNUnion conditional model before/after adding two measuredmyeloid covariates;separate same-case before/after adding3CLR-PCs;Holm2 for the two after-composition focal tests;all small-subsetCIsreported",
    "minimum": "Both outcome groups>=5;full rank;residualdf>=10;otherwise explicitunavailable,not automaticallysimplified",
    "expression_proxies": "MCP-counter officialgenes pinnedcommitb6eac73e91c246fcff0bb1a5c68a816cd588fc48;native mean-log markers forNeutrophils/Monocyticlineage;exclude union ofall388candidate/IFN/Zhang10genes first;>=3markers and>=50%remainingreference;HC3 sensitivity separateHolm2 strict cohorts;proxiesare not measuredcellfractions"
  },
  "out_of_fold": {
    "role": "Exploratory incremental performance,descriptive;no prospective clinical prediction claim",
    "models": "Fixed ridge-logistic Severe outcome:clinical+Zhang10+IFNUnion versus same+CRRM24",
    "penalty": "Fixed lambda=1 on all noninterceptcoefficients;no tuning;scaling means/SD fitted in each trainingfold;covariate spline basis inherited from frozen clinical design",
    "folds": "Leave one independent clinical unit out;each patient has one held-out probability in each model;same samples for baseline/augmented",
    "metrics": "Paired mean logloss andBrier differences;positive baseline-minus-augmented favors addition;AUC descriptive only;no bootstrapCIorP on dependent held-outlosses;no use ofRMA as independentholdout"
  },
  "interpretation": "No threshold or gene-list tuning;all declared model variants and unsupported results retained;associations can be shared with cell abundance;extra information requires focal conditional support and robust comparator/composition sensitivity,with cohort scope stated",
  "inputs": [
    {
      "path": "declared_inputs/a6d45a6a0fe5/frozen_CRRM388.csv",
      "sha256": "a6d45a6a0fe5818f4215474fdf6fac7caa5207ab3182484027d885b10764652f",
      "bytes": 108920
    },
    {
      "path": "declared_inputs/82c72f51d995/frozen_functional_branches.csv",
      "sha256": "82c72f51d9955899fd06c31439948f40b267f0b98aa6084b030d96b9de0b9030",
      "bytes": 19163
    },
    {
      "path": "declared_inputs/ab8b5ea96a32/published_panel_members.csv",
      "sha256": "ab8b5ea96a32a3a587470d455699bf328e1ce58a661f67e7128497b6ee99e865",
      "bytes": 2031
    },
    {
      "path": "declared_inputs/eecaf6dad908/hallmark_2026_1.gmt",
      "sha256": "eecaf6dad908334ae885406ec72bdc0646d8917588ed7c219fac92fc5363f596",
      "bytes": 48686
    },
    {
      "path": "declared_inputs/408f6c5d02c8/MCPcounter_genes.txt",
      "sha256": "408f6c5d02c8f9bd2f1599c598367881853520934f8ce398a4886a8b296922bb",
      "bytes": 5342
    },
    {
      "path": "declared_inputs/9bc6f5bc050a/RESCEU_datTraits.txt",
      "sha256": "9bc6f5bc050ac14663a852bb568c47b3e413e22924e91fe86c28748e37aed006",
      "bytes": 3097
    },
    {
      "path": "declared_inputs/2f60233e7be5/RESCEU_datTraits_counts.txt",
      "sha256": "2f60233e7be5a3a4127bc83bea4f945fa03fe221410f16ecee9976272ed4b23c",
      "bytes": 342783
    },
    {
      "path": "declared_inputs/09ec27234b82/GSE246622_full_reference_mapping.csv.gz",
      "sha256": "09ec27234b82019b2a0cda81886004e92534c656bd4dc8e83a091802204dec9b",
      "bytes": 385960
    },
    {
      "path": "declared_inputs/09ec27234b82/GSE246622_RMA_full_reference_mapping.csv.gz",
      "sha256": "09ec27234b82019b2a0cda81886004e92534c656bd4dc8e83a091802204dec9b",
      "bytes": 385960
    },
    {
      "path": "declared_inputs/f515426486cb/GSE69606_full_reference_mapping.csv.gz",
      "sha256": "f515426486cb908b75ef17434b19ba5181d834200ff9994e053d5949e52311bc",
      "bytes": 655997
    },
    {
      "path": "declared_inputs/83232a03a739/GSE105450_full_reference_mapping.csv.gz",
      "sha256": "83232a03a739079a460e56b753b070263703ba19b641c2658b9f2cc0fc024b69",
      "bytes": 593328
    },
    {
      "path": "declared_inputs/2693939336d7/GSE246622_metadata.csv",
      "sha256": "2693939336d7eeea0833889a76f18450c843c73dd8e482488e01069c51c6a161",
      "bytes": 70313
    },
    {
      "path": "declared_inputs/4ce7261f3164/GSE246622_RMA_metadata.csv",
      "sha256": "4ce7261f31645b065ccf5062afe928a29b73a9b22e336fc9319dc280b6ed0a6f",
      "bytes": 71565
    },
    {
      "path": "declared_inputs/9a8565d80834/GSE69606_metadata.csv",
      "sha256": "9a8565d80834286906bba81c3dc6349a4f833de19092b5af28ffa22978d1e5de",
      "bytes": 6039
    },
    {
      "path": "declared_inputs/1f105beb96a1/GSE105450_metadata.csv",
      "sha256": "1f105beb96a189ebe2733417a2b0af0c56b69321f7d32330d87fbcc3bd9da0e5",
      "bytes": 21567
    },
    {
      "path": "declared_inputs/db6913a51baa/GSE246622_adjusted_design.csv",
      "sha256": "db6913a51baa64da5474c5df86525e7d09bcdaab840e1263c4590aa051d2e00f",
      "bytes": 10471
    },
    {
      "path": "declared_inputs/8575cb0cf074/GSE105450_adjusted_design.csv",
      "sha256": "8575cb0cf074acb58861b175ba6adca8a263744510402ba3d38cd618585c0cfb",
      "bytes": 2644
    },
    {
      "path": "declared_inputs/9790853f9253/07_sample_scores.csv",
      "sha256": "9790853f925308af8e757967603cd9678367c8a1f94c1a30481d7c752522db28",
      "bytes": 312748
    },
    {
      "path": "declared_inputs/12297457f884/03_verified_recovery_pairs.csv",
      "sha256": "12297457f8848c5ac32ef28a9cb49731e48e5f9508868d5e1944b2a742509e2a",
      "bytes": 905
    },
    {
      "path": "declared_inputs/8ab41653918a/GSE246622_gse.rds",
      "sha256": "8ab41653918af497735242bbaf45abab7c750c785ebf90db8fab401ccffff699",
      "bytes": 90575910
    },
    {
      "path": "declared_inputs/4adba194328e/GSE246622_expression_matrix.csv",
      "sha256": "4adba194328efaf9265a95cdbc9ada8b8de17496fea7cc8fc98ef9c9e648d28a",
      "bytes": 203844180
    },
    {
      "path": "declared_inputs/7d423b4f71c2/GSE69606_series_matrix.txt.gz",
      "sha256": "7d423b4f71c2a26a631de0a1ea53ce763e1cfb0b0661bd7989ca65868878c50b",
      "bytes": 6292080
    },
    {
      "path": "declared_inputs/ae0839190bfc/GSE105450_series_matrix.txt.gz",
      "sha256": "ae0839190bfce31ebf99c08852cf61f721533528783b8f4d1da29dc808405157",
      "bytes": 21027325
    }
  ]
}
~~~~~~~~

### analysis/clinical_incremental/parameters/nominal_set_sizes.json

<!-- source-file {"path":"results/03_clinical_associations/analysis/clinical_incremental/parameters/nominal_set_sizes.json","bytes":182,"sha256":"55a4d31e088911ab3d044ed4244e68cd5004b43a29a3e58bfc0d05b9851727b2"} -->
~~~~~~~~json
{
  "CRRM25": 24,
  "CRRM24": 23,
  "CRRM388": 452,
  "Zhang10": 10,
  "ZhangSeverityPair": 2,
  "IFNUnion": 224,
  "CRRMDisjoint": 20,
  "MCPNeutrophils": 14,
  "MCPMonocytic": 7
}
~~~~~~~~

### analysis/clinical_incremental/parameters/primary_assembly_panel_annotation_amendment.json

<!-- source-file {"path":"results/03_clinical_associations/analysis/clinical_incremental/parameters/primary_assembly_panel_annotation_amendment.json","bytes":1560,"sha256":"f28e82226be8c4fcca488bfda4ec11a1a0a42d2ffdd66011a23f2598eb478a35"} -->
~~~~~~~~json
{
  "declared_at": "2026-11-12T13:39:51.946344+00:00",
  "parent_plan_sha256": "7c440af9646fd209f72d4a1d48a327f76cab7314d46914e062168541036e30e8",
  "declared_before_any_new_scores_or_tests": true,
  "reason": "Installed annotation maps PADI4/ELANE to multiple Ensembl IDs despite one Entrez gene each. Official Ensembl GRCh38 lookup uniquely identifies the primary-chromosome genes. Without this correction the severity pair would be falsely unavailable.",
  "rule": "Only the two published-panel genes PADI4 and ELANE are resolved using verified primary-assembly IDs. Rehabilitate only exact single-symbol, complete probes without author-ID conflicts and without author IDs; all other probe rules unchanged. Neither gene is a CRRM388 member, so existing CRRM measurements remain unchanged.",
  "overrides": {
    "PADI4": {
      "human_ensembl": "ENSG00000159339",
      "chromosome": "1",
      "source_url": "https://rest.ensembl.org/lookup/symbol/homo_sapiens/PADI4?content-type=application/json",
      "source_sha256": "9987c2539b5908597741679c16cc5c3b71b9c59adb5cfa8ee3f6b718c029d315"
    },
    "ELANE": {
      "human_ensembl": "ENSG00000197561",
      "chromosome": "19",
      "source_url": "https://rest.ensembl.org/lookup/symbol/homo_sapiens/ELANE?content-type=application/json",
      "source_sha256": "2773887a173e49afb34b1ace9cdce1fa10261f2cad7b7c7bdf4b51e1eae970b4"
    }
  },
  "frozen_members_changed": false,
  "previous_results_inspected": "Only old Result3 and metadata/coverage; no new ablation or incremental test results computed"
}
~~~~~~~~

### analysis/clinical_incremental/parameters/resolved_score_members.csv

<!-- source-file {"path":"results/03_clinical_associations/analysis/clinical_incremental/parameters/resolved_score_members.csv","bytes":23010,"sha256":"129a7c7fc4de44590aa14904d42df58ef3f0910a260a709928a9ff95c6a0512e"} -->
~~~~~~~~csv
set_name,human_ensembl,display_symbol
CRRM25,ENSG00000001561,ENPP4
CRRM25,ENSG00000008516,MMP25
CRRM25,ENSG00000011422,PLAUR
CRRM25,ENSG00000028137,TNFRSF1B
CRRM25,ENSG00000030582,GRN
CRRM25,ENSG00000110719,TCIRG1
CRRM25,ENSG00000122861,PLAU
CRRM25,ENSG00000123610,TNFAIP6
CRRM25,ENSG00000125730,C3
CRRM25,ENSG00000130303,BST2
CRRM25,ENSG00000137462,TLR2
CRRM25,ENSG00000137575,SDCBP
CRRM25,ENSG00000139278,GLIPR1
CRRM25,ENSG00000139572,GPR84
CRRM25,ENSG00000145287,PLAC8
CRRM25,ENSG00000148346,LCN2
CRRM25,ENSG00000151651,ADAM8
CRRM25,ENSG00000160883,HK3
CRRM25,ENSG00000163131,CTSS
CRRM25,ENSG00000164733,CTSB
CRRM25,ENSG00000171236,LRG1
CRRM25,ENSG00000184584,STING1
CRRM25,ENSG00000196776,CD47
CRRM25,ENSG00000241839,PLEKHO2
CRRM24,ENSG00000001561,ENPP4
CRRM24,ENSG00000008516,MMP25
CRRM24,ENSG00000011422,PLAUR
CRRM24,ENSG00000028137,TNFRSF1B
CRRM24,ENSG00000030582,GRN
CRRM24,ENSG00000110719,TCIRG1
CRRM24,ENSG00000122861,PLAU
CRRM24,ENSG00000123610,TNFAIP6
CRRM24,ENSG00000125730,C3
CRRM24,ENSG00000130303,BST2
CRRM24,ENSG00000137462,TLR2
CRRM24,ENSG00000137575,SDCBP
CRRM24,ENSG00000139278,GLIPR1
CRRM24,ENSG00000139572,GPR84
CRRM24,ENSG00000145287,PLAC8
CRRM24,ENSG00000151651,ADAM8
CRRM24,ENSG00000160883,HK3
CRRM24,ENSG00000163131,CTSS
CRRM24,ENSG00000164733,CTSB
CRRM24,ENSG00000171236,LRG1
CRRM24,ENSG00000184584,STING1
CRRM24,ENSG00000196776,CD47
CRRM24,ENSG00000241839,PLEKHO2
CRRM388,ENSG00000001461,NIPAL3
CRRM388,ENSG00000001561,ENPP4
CRRM388,ENSG00000002549,LAP3
CRRM388,ENSG00000003402,CFLAR
CRRM388,ENSG00000005001,PRSS22
CRRM388,ENSG00000005882,PDK2
CRRM388,ENSG00000006071,ABCC8
CRRM388,ENSG00000006468,ETV1
CRRM388,ENSG00000008516,MMP25
CRRM388,ENSG00000011028,MRC2
CRRM388,ENSG00000011422,PLAUR
CRRM388,ENSG00000013374,NUB1
CRRM388,ENSG00000015475,BID
CRRM388,ENSG00000021300,PLEKHB1
CRRM388,ENSG00000023445,BIRC3
CRRM388,ENSG00000024422,EHD2
CRRM388,ENSG00000024526,DEPDC1
CRRM388,ENSG00000025039,RRAGD
CRRM388,ENSG00000026103,FAS
CRRM388,ENSG00000026751,SLAMF7
CRRM388,ENSG00000027869,SH2D2A
CRRM388,ENSG00000028137,TNFRSF1B
CRRM388,ENSG00000028277,POU2F2
CRRM388,ENSG00000030582,GRN
CRRM388,ENSG00000033100,CHPF2
CRRM388,ENSG00000039139,DNAH5
CRRM388,ENSG00000042493,CAPG
CRRM388,ENSG00000042832,TG
CRRM388,ENSG00000043462,LCP2
CRRM388,ENSG00000047457,CP
CRRM388,ENSG00000049246,PER3
CRRM388,ENSG00000049249,TNFRSF9
CRRM388,ENSG00000050730,TNIP3
CRRM388,ENSG00000053254,FOXN3
CRRM388,ENSG00000055118,KCNH2
CRRM388,ENSG00000055332,EIF2AK2
CRRM388,ENSG00000058085,LAMC2
CRRM388,ENSG00000059378,PARP12
CRRM388,ENSG00000060491,OGFR
CRRM388,ENSG00000064012,CASP8
CRRM388,ENSG00000064787,BCAS1
CRRM388,ENSG00000065675,PRKCQ
CRRM388,ENSG00000068078,FGFR3
CRRM388,ENSG00000068079,IFI35
CRRM388,ENSG00000070018,LRP6
CRRM388,ENSG00000070190,DAPP1
CRRM388,ENSG00000073711,PPP2R3A
CRRM388,ENSG00000075426,FOSL2
CRRM388,ENSG00000077150,NFKB2
CRRM388,ENSG00000077238,IL4R
CRRM388,ENSG00000078596,ITM2A
CRRM388,ENSG00000082074,FYB1
CRRM388,ENSG00000083457,ITGAE
CRRM388,ENSG00000084110,HAL
CRRM388,ENSG00000086544,ITPKC
CRRM388,ENSG00000087074,PPP1R15A
CRRM388,ENSG00000089692,LAG3
CRRM388,ENSG00000090339,ICAM1
CRRM388,ENSG00000091428,RAPGEF4
CRRM388,ENSG00000092010,PSME1
CRRM388,ENSG00000092036,HAUS4
CRRM388,ENSG00000092068,SLC7A8
CRRM388,ENSG00000092295,TGM1
CRRM388,ENSG00000092964,DPYSL2
CRRM388,ENSG00000095752,IL11
CRRM388,ENSG00000096968,JAK2
CRRM388,ENSG00000099834,CDHR5
CRRM388,ENSG00000099998,GGT5
CRRM388,ENSG00000100902,PSMA6
CRRM388,ENSG00000101017,CD40
CRRM388,ENSG00000101187,SLCO4A1
CRRM388,ENSG00000101347,SAMHD1
CRRM388,ENSG00000101417,PXMP4
CRRM388,ENSG00000101670,LIPG
CRRM388,ENSG00000102359,SRPX2
CRRM388,ENSG00000102531,FNDC3A
CRRM388,ENSG00000102879,CORO1A
CRRM388,ENSG00000102921,N4BP1
CRRM388,ENSG00000102962,CCL22
CRRM388,ENSG00000103313,MEFV
CRRM388,ENSG00000104312,RIPK2
CRRM388,ENSG00000104332,SFRP1
CRRM388,ENSG00000104368,PLAT
CRRM388,ENSG00000104856,RELB
CRRM388,ENSG00000105516,DBP
CRRM388,ENSG00000105559,PLEKHA4
CRRM388,ENSG00000105699,LSR
CRRM388,ENSG00000105825,TFPI2
CRRM388,ENSG00000105835,NAMPT
CRRM388,ENSG00000105939,ZC3HAV1
CRRM388,ENSG00000105963,ADAP1
CRRM388,ENSG00000106366,SERPINE1
CRRM388,ENSG00000106537,TSPAN13
CRRM388,ENSG00000106785,TRIM14
CRRM388,ENSG00000107201,RIGI
CRRM388,ENSG00000107338,SHB
CRRM388,ENSG00000107968,MAP3K8
CRRM388,ENSG00000108551,RASD1
CRRM388,ENSG00000108679,LGALS3BP
CRRM388,ENSG00000108771,DHX58
CRRM388,ENSG00000108924,HLF
CRRM388,ENSG00000108984,MAP2K6
CRRM388,ENSG00000109819,PPARGC1A
CRRM388,ENSG00000110324,IL10RA
CRRM388,ENSG00000110446,SLC15A3
CRRM388,ENSG00000110693,SOX6
CRRM388,ENSG00000110719,TCIRG1
CRRM388,ENSG00000111087,GLI1
CRRM388,ENSG00000111331,OAS3
CRRM388,ENSG00000111335,OAS2
CRRM388,ENSG00000111641,NOP2
CRRM388,ENSG00000111799,COL12A1
CRRM388,ENSG00000112297,CRYBG1
CRRM388,ENSG00000112773,TENT5A
CRRM388,ENSG00000113070,HBEGF
CRRM388,ENSG00000113161,HMGCR
CRRM388,ENSG00000114127,XRN1
CRRM388,ENSG00000114200,BCHE
CRRM388,ENSG00000114790,ARHGEF26
CRRM388,ENSG00000115009,CCL20
CRRM388,ENSG00000115257,PCSK4
CRRM388,ENSG00000115267,IFIH1
CRRM388,ENSG00000115290,GRB14
CRRM388,ENSG00000115415,STAT1
CRRM388,ENSG00000116514,RNF19B
CRRM388,ENSG00000117009,KMO
CRRM388,ENSG00000117407,ARTN
CRRM388,ENSG00000117525,F3
CRRM388,ENSG00000117602,RCAN3
CRRM388,ENSG00000118503,TNFAIP3
CRRM388,ENSG00000118596,SLC16A7
CRRM388,ENSG00000119711,ALDH6A1
CRRM388,ENSG00000119927,GPAM
CRRM388,ENSG00000120217,CD274
CRRM388,ENSG00000120693,SMAD9
CRRM388,ENSG00000121060,TRIM25
CRRM388,ENSG00000121653,MAPK8IP1
CRRM388,ENSG00000121691,CAT
CRRM388,ENSG00000121797,CCRL2
CRRM388,ENSG00000121988,ZRANB3
CRRM388,ENSG00000122641,INHBA
CRRM388,ENSG00000122643,NT5C3A
CRRM388,ENSG00000122861,PLAU
CRRM388,ENSG00000123096,SSPN
CRRM388,ENSG00000123342,MMP19
CRRM388,ENSG00000123609,NMI
CRRM388,ENSG00000123610,TNFAIP6
CRRM388,ENSG00000123685,BATF3
CRRM388,ENSG00000124098,FAM210B
CRRM388,ENSG00000124145,SDC4
CRRM388,ENSG00000124201,ZNFX1
CRRM388,ENSG00000124226,RNF114
CRRM388,ENSG00000124256,ZBP1
CRRM388,ENSG00000125347,IRF1
CRRM388,ENSG00000125434,SLC25A35
CRRM388,ENSG00000125534,PPDPF
CRRM388,ENSG00000125657,TNFSF9
CRRM388,ENSG00000125730,C3
CRRM388,ENSG00000125844,RRBP1
CRRM388,ENSG00000126351,THRA
CRRM388,ENSG00000126353,CCR7
CRRM388,ENSG00000126561,STAT5A
CRRM388,ENSG00000127666,TICAM1
CRRM388,ENSG00000128016,ZFP36
CRRM388,ENSG00000128309,MPST
CRRM388,ENSG00000129667,RHBDF2
CRRM388,ENSG00000130005,GAMT
CRRM388,ENSG00000130164,LDLR
CRRM388,ENSG00000130202,NECTIN2
CRRM388,ENSG00000130303,BST2
CRRM388,ENSG00000130589,HELZ2
CRRM388,ENSG00000130592,LSP1
CRRM388,ENSG00000130775,THEMIS2
CRRM388,ENSG00000130813,SHFL
CRRM388,ENSG00000131016,AKAP12
CRRM388,ENSG00000131203,IDO1
CRRM388,ENSG00000131979,GCH1
CRRM388,ENSG00000132437,DDC
CRRM388,ENSG00000132613,MTSS2
CRRM388,ENSG00000133106,EPSTI1
CRRM388,ENSG00000134070,IRAK2
CRRM388,ENSG00000134107,BHLHE40
CRRM388,ENSG00000134321,RSAD2
CRRM388,ENSG00000134326,CMPK2
CRRM388,ENSG00000134470,IL15RA
CRRM388,ENSG00000134569,LRP4
CRRM388,ENSG00000134627,PIWIL4
CRRM388,ENSG00000134779,TPGS2
CRRM388,ENSG00000135077,HAVCR2
CRRM388,ENSG00000135114,OASL
CRRM388,ENSG00000135148,TRAFD1
CRRM388,ENSG00000135333,EPHA7
CRRM388,ENSG00000135604,STX11
CRRM388,ENSG00000135750,KCNK1
CRRM388,ENSG00000136052,SLC41A2
CRRM388,ENSG00000136244,IL6
CRRM388,ENSG00000136286,MYO1G
CRRM388,ENSG00000137103,TMEM8B
CRRM388,ENSG00000137193,PIM1
CRRM388,ENSG00000137200,CMTR1
CRRM388,ENSG00000137462,TLR2
CRRM388,ENSG00000137575,SDCBP
CRRM388,ENSG00000137628,DDX60
CRRM388,ENSG00000137880,GCHFR
CRRM388,ENSG00000137965,IFI44
CRRM388,ENSG00000138134,STAMBPL1
CRRM388,ENSG00000138135,CH25H
CRRM388,ENSG00000138166,DUSP5
CRRM388,ENSG00000138193,PLCE1
CRRM388,ENSG00000138496,PARP9
CRRM388,ENSG00000138623,SEMA7A
CRRM388,ENSG00000138642,HERC6
CRRM388,ENSG00000138696,BMPR1B
CRRM388,ENSG00000138759,FRAS1
CRRM388,ENSG00000138769,CDKL2
CRRM388,ENSG00000139083,ETV6
CRRM388,ENSG00000139178,C1RL
CRRM388,ENSG00000139192,TAPBPL
CRRM388,ENSG00000139278,GLIPR1
CRRM388,ENSG00000139289,PHLDA1
CRRM388,ENSG00000139572,GPR84
CRRM388,ENSG00000139835,GRTP1
CRRM388,ENSG00000140464,PML
CRRM388,ENSG00000140853,NLRC5
CRRM388,ENSG00000140968,IRF8
CRRM388,ENSG00000141314,RHBDL3
CRRM388,ENSG00000141506,PIK3R5
CRRM388,ENSG00000141526,SLC16A3
CRRM388,ENSG00000141664,ZCCHC2
CRRM388,ENSG00000142102,PGGHG
CRRM388,ENSG00000142227,EMP3
CRRM388,ENSG00000142347,MYO1F
CRRM388,ENSG00000142627,EPHA2
CRRM388,ENSG00000142634,EFHD2
CRRM388,ENSG00000142910,TINAGL1
CRRM388,ENSG00000142961,MOB3C
CRRM388,ENSG00000143127,ITGA10
CRRM388,ENSG00000143217,NECTIN4
CRRM388,ENSG00000143341,HMCN1
CRRM388,ENSG00000143390,RFX5
CRRM388,ENSG00000143507,DUSP10
CRRM388,ENSG00000143570,SLC39A1
CRRM388,ENSG00000143891,GALM
CRRM388,ENSG00000144655,CSRNP1
CRRM388,ENSG00000144802,NFKBIZ
CRRM388,ENSG00000144837,PLA1A
CRRM388,ENSG00000145287,PLAC8
CRRM388,ENSG00000145391,LOC105377622;SETD7
CRRM388,ENSG00000145623,OSMR
CRRM388,ENSG00000145779,TNFAIP8
CRRM388,ENSG00000145850,TIMD4
CRRM388,ENSG00000146038,DCDC2
CRRM388,ENSG00000146085,MMUT
CRRM388,ENSG00000146112,LOC107987457;PPP1R18
CRRM388,ENSG00000146232,NFKBIE
CRRM388,ENSG00000146859,TMEM140
CRRM388,ENSG00000146872,TLK2
CRRM388,ENSG00000147168,IL2RG
CRRM388,ENSG00000147852,VLDLR
CRRM388,ENSG00000148339,SLC25A25
CRRM388,ENSG00000148346,LCN2
CRRM388,ENSG00000148677,ANKRD1
CRRM388,ENSG00000148735,PLEKHS1
CRRM388,ENSG00000149131,SERPING1
CRRM388,ENSG00000149418,ST14
CRRM388,ENSG00000150593,PDCD4
CRRM388,ENSG00000151014,NOCT
CRRM388,ENSG00000151458,ANKRD50
CRRM388,ENSG00000151623,NR3C2
CRRM388,ENSG00000151651,ADAM8
CRRM388,ENSG00000151689,INPP1
CRRM388,ENSG00000151881,TMEM267
CRRM388,ENSG00000152409,JMY
CRRM388,ENSG00000152527,PLEKHH2
CRRM388,ENSG00000152556,PFKM
CRRM388,ENSG00000152766,ANKRD22
CRRM388,ENSG00000152782,PANK1
CRRM388,ENSG00000153885,KCTD15
CRRM388,ENSG00000153936,HS2ST1
CRRM388,ENSG00000153975,ZUP1
CRRM388,ENSG00000154330,PGM5
CRRM388,ENSG00000154451,GBP5
CRRM388,ENSG00000154917,RAB6B
CRRM388,ENSG00000155287,SLC25A28
CRRM388,ENSG00000155363,MOV10
CRRM388,ENSG00000155629,PIK3AP1
CRRM388,ENSG00000156011,PSD3
CRRM388,ENSG00000157111,TMEM171
CRRM388,ENSG00000157470,FAM81A
CRRM388,ENSG00000157827,FMNL2
CRRM388,ENSG00000158125,XDH
CRRM388,ENSG00000158315,RHBDL2
CRRM388,ENSG00000158470,B4GALT5
CRRM388,ENSG00000158859,ADAMTS4
CRRM388,ENSG00000159110,IFNAR2
CRRM388,ENSG00000159200,RCAN1
CRRM388,ENSG00000159256,MORC3
CRRM388,ENSG00000159399,HK2
CRRM388,ENSG00000159433,STARD9
CRRM388,ENSG00000159713,TPPP3
CRRM388,ENSG00000160013,PTGIR
CRRM388,ENSG00000160326,SLC2A6
CRRM388,ENSG00000160710,ADAR
CRRM388,ENSG00000160883,HK3
CRRM388,ENSG00000160888,IER2
CRRM388,ENSG00000160932,LY6E
CRRM388,ENSG00000161921,CXCL16
CRRM388,ENSG00000162040,HS3ST6
CRRM388,ENSG00000162437,RAVER2
CRRM388,ENSG00000162676,GFI1
CRRM388,ENSG00000162692,VCAM1
CRRM388,ENSG00000162772,ATF3
CRRM388,ENSG00000162777,DENND2D
CRRM388,ENSG00000162924,REL
CRRM388,ENSG00000163131,CTSS
CRRM388,ENSG00000163545,NUAK2
CRRM388,ENSG00000163568,AIM2
CRRM388,ENSG00000163840,DTX3L
CRRM388,ENSG00000163874,ZC3H12A
CRRM388,ENSG00000164078,MST1R
CRRM388,ENSG00000164136,IL15
CRRM388,ENSG00000164161,HHIP
CRRM388,ENSG00000164342,TLR3
CRRM388,ENSG00000164430,CGAS
CRRM388,ENSG00000164733,CTSB
CRRM388,ENSG00000164741,DLC1
CRRM388,ENSG00000164877,MICALL2
CRRM388,ENSG00000165164,CFAP47
CRRM388,ENSG00000165169,DYNLT3
CRRM388,ENSG00000165323,FAT3
CRRM388,ENSG00000165806,CASP7
CRRM388,ENSG00000165821,SALL2
CRRM388,ENSG00000166016,ABTB2
CRRM388,ENSG00000166268,MYRFL
CRRM388,ENSG00000166689,PLEKHA7
CRRM388,ENSG00000167207,NOD2
CRRM388,ENSG00000167291,TBC1D16
CRRM388,ENSG00000167363,FN3K
CRRM388,ENSG00000167601,AXL
CRRM388,ENSG00000167604,NFKBID
CRRM388,ENSG00000167644,C19orf33
CRRM388,ENSG00000167772,ANGPTL4
CRRM388,ENSG00000168062,BATF2
CRRM388,ENSG00000168268,NT5DC2
CRRM388,ENSG00000168297,PXK
CRRM388,ENSG00000168394,TAP1
CRRM388,ENSG00000168404,MLKL
CRRM388,ENSG00000168610,STAT3
CRRM388,ENSG00000168758,SEMA4C
CRRM388,ENSG00000168811,IL12A
CRRM388,ENSG00000168874,ATOH8
CRRM388,ENSG00000168884,TNIP2
CRRM388,ENSG00000169083,AR
CRRM388,ENSG00000169245,CXCL10
CRRM388,ENSG00000169750,RAC3
CRRM388,ENSG00000169871,TRIM56
CRRM388,ENSG00000170175,CHRNB1
CRRM388,ENSG00000170581,STAT2
CRRM388,ENSG00000170962,PDGFD
CRRM388,ENSG00000171016,PYGO1
CRRM388,ENSG00000171223,JUNB
CRRM388,ENSG00000171236,LRG1
CRRM388,ENSG00000171621,SPSB1
CRRM388,ENSG00000171631,P2RY6
CRRM388,ENSG00000171703,TCEA2
CRRM388,ENSG00000171855,IFNB1
CRRM388,ENSG00000172345,STARD5
CRRM388,ENSG00000172346,CSDC2
CRRM388,ENSG00000172602,RND1
CRRM388,ENSG00000172915,NBEA
CRRM388,ENSG00000172936,MYD88
CRRM388,ENSG00000173193,PARP14
CRRM388,ENSG00000173334,TRIB1
CRRM388,ENSG00000173786,CNP
CRRM388,ENSG00000173821,RNF213
CRRM388,ENSG00000173846,PLK3
CRRM388,ENSG00000173926,MARCHF3
CRRM388,ENSG00000174125,TLR1
CRRM388,ENSG00000174564,IL20RB
CRRM388,ENSG00000174721,FGFBP3
CRRM388,ENSG00000175592,FOSL1
CRRM388,ENSG00000175793,SFN
CRRM388,ENSG00000176170,SPHK1
CRRM388,ENSG00000176894,PXMP2
CRRM388,ENSG00000177409,SAMD9L
CRRM388,ENSG00000177570,SAMD12
CRRM388,ENSG00000178184,PARD6G
CRRM388,ENSG00000178199,ZC3H12D
CRRM388,ENSG00000178381,ZFAND2A
CRRM388,ENSG00000178685,PARP10
CRRM388,ENSG00000178719,GRINA
CRRM388,ENSG00000179630,LACC1
CRRM388,ENSG00000179862,CITED4
CRRM388,ENSG00000180353,HCLS1
CRRM388,ENSG00000180628,PCGF5
CRRM388,ENSG00000180694,TMEM64
CRRM388,ENSG00000181754,AMIGO1
CRRM388,ENSG00000181885,CLDN7
CRRM388,ENSG00000182179,UBA7
CRRM388,ENSG00000182263,FIGN
CRRM388,ENSG00000182670,TTC3
CRRM388,ENSG00000183578,TNFAIP8L3
CRRM388,ENSG00000183735,TBK1
CRRM388,ENSG00000183785,TUBA8
CRRM388,ENSG00000183971,NPW
CRRM388,ENSG00000184232,OAF
CRRM388,ENSG00000184371,CSF1
CRRM388,ENSG00000184557,SOCS3
CRRM388,ENSG00000184584,STING1
CRRM388,ENSG00000184988,TMEM106A
CRRM388,ENSG00000185015,CA13
CRRM388,ENSG00000185022,MAFF
CRRM388,ENSG00000185338,SOCS1
CRRM388,ENSG00000185507,IRF7
CRRM388,ENSG00000185722,ANKFY1
CRRM388,ENSG00000185880,TRIM69
CRRM388,ENSG00000185909,KLHDC8B
CRRM388,ENSG00000186815,TPCN1
CRRM388,ENSG00000187240,DYNC2H1
CRRM388,ENSG00000187391,MAGI2
CRRM388,ENSG00000187479,C11orf96
CRRM388,ENSG00000187608,ISG15
CRRM388,ENSG00000188910,GJB3
CRRM388,ENSG00000189433,GJB4
CRRM388,ENSG00000196141,SPATS2L
CRRM388,ENSG00000196684,HSH2D
CRRM388,ENSG00000196776,CD47
CRRM388,ENSG00000196843,ARID5A
CRRM388,ENSG00000197019,SERTAD1
CRRM388,ENSG00000197763,TXNRD3
CRRM388,ENSG00000198604,BAZ1A
CRRM388,ENSG00000198719,DLL1
CRRM388,ENSG00000198959,TGM2
CRRM388,ENSG00000203880,PCMTD2
CRRM388,ENSG00000204103,MAFB
CRRM388,ENSG00000204264,PSMB8
CRRM388,ENSG00000205133,TRIQK
CRRM388,ENSG00000205795,CYS1
CRRM388,ENSG00000206190,ATP10A
CRRM388,ENSG00000213088,ACKR1
CRRM388,ENSG00000213722,DDAH2
CRRM388,ENSG00000214198,TTC41P
CRRM388,ENSG00000214357,NEURL1B
CRRM388,ENSG00000221869,CEBPD
CRRM388,ENSG00000231925,TAPBP
CRRM388,ENSG00000232810,TNF
CRRM388,ENSG00000240065,PSMB9
CRRM388,ENSG00000241839,PLEKHO2
CRRM388,ENSG00000254087,LYN
CRRM388,ENSG00000263528,IKBKE
CRRM388,ENSG00000271503,CCL5
CRRM388,ENSG00000274070,CASTOR2
Zhang10,ENSG00000124469,CEACAM8
Zhang10,ENSG00000159339,PADI4
Zhang10,ENSG00000012223,LTF
Zhang10,ENSG00000005381,MPO
Zhang10,ENSG00000148346,LCN2
Zhang10,ENSG00000101425,BPI
Zhang10,ENSG00000008438,PGLYRP1
Zhang10,ENSG00000164047,CAMP
Zhang10,ENSG00000197561,ELANE
Zhang10,ENSG00000118520,ARG1
ZhangSeverityPair,ENSG00000118520,ARG1
ZhangSeverityPair,ENSG00000159339,PADI4
IFNUnion,ENSG00000160710,ADAR
IFNUnion,ENSG00000168062,BATF2
IFNUnion,ENSG00000130303,BST2
IFNUnion,ENSG00000182326,C1S
IFNUnion,ENSG00000137752,CASP1
IFNUnion,ENSG00000064012,CASP8
IFNUnion,ENSG00000121797,CCRL2
IFNUnion,ENSG00000196776,CD47
IFNUnion,ENSG00000019582,CD74
IFNUnion,ENSG00000134326,CMPK2
IFNUnion,ENSG00000137200,CMTR1
IFNUnion,ENSG00000173786,CNP
IFNUnion,ENSG00000184371,CSF1
IFNUnion,ENSG00000169245,CXCL10
IFNUnion,ENSG00000169248,CXCL11
IFNUnion,ENSG00000137628,DDX60
IFNUnion,ENSG00000108771,DHX58
IFNUnion,ENSG00000055332,EIF2AK2
IFNUnion,ENSG00000120690,ELF1
IFNUnion,ENSG00000133106,EPSTI1
IFNUnion,ENSG00000162645,GBP2
IFNUnion,ENSG00000162654,GBP4
IFNUnion,ENSG00000137198,GMPR
IFNUnion,ENSG00000130589,HELZ2
IFNUnion,ENSG00000138642,HERC6
IFNUnion,ENSG00000216490,IFI30
IFNUnion,ENSG00000068079,IFI35
IFNUnion,ENSG00000137965,IFI44
IFNUnion,ENSG00000137959,IFI44L
IFNUnion,ENSG00000115267,IFIH1
IFNUnion,ENSG00000119922,IFIT2
IFNUnion,ENSG00000119917,IFIT3
IFNUnion,ENSG00000185885,IFITM1
IFNUnion,ENSG00000185201,IFITM2
IFNUnion,ENSG00000142089,IFITM3
IFNUnion,ENSG00000164136,IL15
IFNUnion,ENSG00000077238,IL4R
IFNUnion,ENSG00000104432,IL7
IFNUnion,ENSG00000125347,IRF1
IFNUnion,ENSG00000168310,IRF2
IFNUnion,ENSG00000187608,ISG15
IFNUnion,ENSG00000172183,ISG20
IFNUnion,ENSG00000078081,LAMP3
IFNUnion,ENSG00000002549,LAP3
IFNUnion,ENSG00000108679,LGALS3BP
IFNUnion,ENSG00000139679,LPAR6
IFNUnion,ENSG00000155363,MOV10
IFNUnion,ENSG00000141971,MVB12A
IFNUnion,ENSG00000157601,MX1
IFNUnion,ENSG00000111912,NCOA7
IFNUnion,ENSG00000123609,NMI
IFNUnion,ENSG00000013374,NUB1
IFNUnion,ENSG00000089127,OAS1
IFNUnion,ENSG00000135114,OASL
IFNUnion,ENSG00000060491,OGFR
IFNUnion,ENSG00000059378,PARP12
IFNUnion,ENSG00000173193,PARP14
IFNUnion,ENSG00000138496,PARP9
IFNUnion,ENSG00000188313,PLSCR1
IFNUnion,ENSG00000138035,PNPT1
IFNUnion,ENSG00000101000,PROCR
IFNUnion,ENSG00000100567,PSMA3
IFNUnion,ENSG00000104312,RIPK2
IFNUnion,ENSG00000134321,RSAD2
IFNUnion,ENSG00000136514,RTP4
IFNUnion,ENSG00000205413,SAMD9
IFNUnion,ENSG00000177409,SAMD9L
IFNUnion,ENSG00000188404,SELL
IFNUnion,ENSG00000155287,SLC25A28
IFNUnion,ENSG00000135899,SP110
IFNUnion,ENSG00000170581,STAT2
IFNUnion,ENSG00000196116,TDRD7
IFNUnion,ENSG00000112773,TENT5A
IFNUnion,ENSG00000146859,TMEM140
IFNUnion,ENSG00000135148,TRAFD1
IFNUnion,ENSG00000106785,TRIM14
IFNUnion,ENSG00000132109,TRIM21
IFNUnion,ENSG00000121060,TRIM25
IFNUnion,ENSG00000132256,TRIM5
IFNUnion,ENSG00000265972,TXNIP
IFNUnion,ENSG00000182179,UBA7
IFNUnion,ENSG00000156587,UBE2L6
IFNUnion,ENSG00000184979,USP18
IFNUnion,ENSG00000140105,WARS1
IFNUnion,ENSG00000221963,APOL6
IFNUnion,ENSG00000150347,ARID5B
IFNUnion,ENSG00000122644,ARL4A
IFNUnion,ENSG00000158321,AUTS2
IFNUnion,ENSG00000153064,BANK1
IFNUnion,ENSG00000172331,BPGM
IFNUnion,ENSG00000133639,BTG1
IFNUnion,ENSG00000164305,CASP3
IFNUnion,ENSG00000196954,CASP4
IFNUnion,ENSG00000165806,CASP7
IFNUnion,ENSG00000108691,CCL2
IFNUnion,ENSG00000108688,CCL7
IFNUnion,ENSG00000120217,CD274
IFNUnion,ENSG00000004468,CD38
IFNUnion,ENSG00000101017,CD40
IFNUnion,ENSG00000110848,CD69
IFNUnion,ENSG00000114013,CD86
IFNUnion,ENSG00000124762,CDKN1A
IFNUnion,ENSG00000179583,CIITA
IFNUnion,ENSG00000174600,CMKLR1
IFNUnion,ENSG00000100368,CSF2RB
IFNUnion,ENSG00000138755,CXCL9
IFNUnion,ENSG00000163412,EIF4E3
IFNUnion,ENSG00000026103,FAS
IFNUnion,ENSG00000150337,FCGR1A
IFNUnion,ENSG00000127951,FGL2
IFNUnion,ENSG00000171051,FPR1
IFNUnion,ENSG00000183347,GBP6
IFNUnion,ENSG00000131979,GCH1
IFNUnion,ENSG00000125245,GPR18
IFNUnion,ENSG00000145649,GZMA
IFNUnion,ENSG00000100644,HIF1A
IFNUnion,ENSG00000090339,ICAM1
IFNUnion,ENSG00000131203,IDO1
IFNUnion,ENSG00000185745,IFIT1
IFNUnion,ENSG00000110324,IL10RA
IFNUnion,ENSG00000134470,IL15RA
IFNUnion,ENSG00000137496,IL18BP
IFNUnion,ENSG00000100385,IL2RB
IFNUnion,ENSG00000136244,IL6
IFNUnion,ENSG00000137265,IRF4
IFNUnion,ENSG00000128604,IRF5
IFNUnion,ENSG00000140968,IRF8
IFNUnion,ENSG00000066583,ISOC1
IFNUnion,ENSG00000139626,ITGB7
IFNUnion,ENSG00000096968,JAK2
IFNUnion,ENSG00000213809,KLRK1
IFNUnion,ENSG00000150457,LATS2
IFNUnion,ENSG00000043462,LCP2
IFNUnion,ENSG00000140280,LYSMD2
IFNUnion,ENSG00000145416,MARCHF1
IFNUnion,ENSG00000125148,MT2A
IFNUnion,ENSG00000065911,MTHFD2
IFNUnion,ENSG00000013364,MVP
IFNUnion,ENSG00000183486,MX2
IFNUnion,ENSG00000172936,MYD88
IFNUnion,ENSG00000105835,NAMPT
IFNUnion,ENSG00000124151,NCOA3
IFNUnion,ENSG00000109320,NFKB1
IFNUnion,ENSG00000100906,NFKBIA
IFNUnion,ENSG00000140853,NLRC5
IFNUnion,ENSG00000106100,NOD1
IFNUnion,ENSG00000102900,NUP93
IFNUnion,ENSG00000111335,OAS2
IFNUnion,ENSG00000111331,OAS3
IFNUnion,ENSG00000174944,P2RY14
IFNUnion,ENSG00000184588,PDE4B
IFNUnion,ENSG00000197329,PELI1
IFNUnion,ENSG00000067057,PFKP
IFNUnion,ENSG00000137193,PIM1
IFNUnion,ENSG00000116711,PLA2G4A
IFNUnion,ENSG00000140464,PML
IFNUnion,ENSG00000198805,PNP
IFNUnion,ENSG00000106588,PSMA2
IFNUnion,ENSG00000205220,PSMB10
IFNUnion,ENSG00000126067,PSMB2
IFNUnion,ENSG00000073756,PTGS2
IFNUnion,ENSG00000196396,PTPN1
IFNUnion,ENSG00000175354,PTPN2
IFNUnion,ENSG00000111679,PTPN6
IFNUnion,ENSG00000158987,RAPGEF6
IFNUnion,ENSG00000125826,RBCK1
IFNUnion,ENSG00000107201,RIGI
IFNUnion,ENSG00000137275,RIPK1
IFNUnion,ENSG00000173821,RNF213
IFNUnion,ENSG00000101347,SAMHD1
IFNUnion,ENSG00000141574,SECTM1
IFNUnion,ENSG00000174175,SELP
IFNUnion,ENSG00000149131,SERPING1
IFNUnion,ENSG00000026751,SLAMF7
IFNUnion,ENSG00000185338,SOCS1
IFNUnion,ENSG00000184557,SOCS3
IFNUnion,ENSG00000112096,SOD2
IFNUnion,ENSG00000138600,SPPL2A
IFNUnion,ENSG00000075142,SRI
IFNUnion,ENSG00000123096,SSPN
IFNUnion,ENSG00000115525,ST3GAL5
IFNUnion,ENSG00000113532,ST8SIA4
IFNUnion,ENSG00000115415,STAT1
IFNUnion,ENSG00000168610,STAT3
IFNUnion,ENSG00000138378,STAT4
IFNUnion,ENSG00000185215,TNFAIP2
IFNUnion,ENSG00000118503,TNFAIP3
IFNUnion,ENSG00000123610,TNFAIP6
IFNUnion,ENSG00000121858,TNFSF10
IFNUnion,ENSG00000136816,TOR1B
IFNUnion,ENSG00000183696,UPP1
IFNUnion,ENSG00000168899,VAMP5
IFNUnion,ENSG00000118640,VAMP8
IFNUnion,ENSG00000162692,VCAM1
IFNUnion,ENSG00000132530,XAF1
IFNUnion,ENSG00000143184,XCL1
IFNUnion,ENSG00000124256,ZBP1
IFNUnion,ENSG00000124201,ZNFX1
CRRMDisjoint,ENSG00000001561,ENPP4
CRRMDisjoint,ENSG00000008516,MMP25
CRRMDisjoint,ENSG00000011422,PLAUR
CRRMDisjoint,ENSG00000028137,TNFRSF1B
CRRMDisjoint,ENSG00000030582,GRN
CRRMDisjoint,ENSG00000110719,TCIRG1
CRRMDisjoint,ENSG00000122861,PLAU
CRRMDisjoint,ENSG00000125730,C3
CRRMDisjoint,ENSG00000137462,TLR2
CRRMDisjoint,ENSG00000137575,SDCBP
CRRMDisjoint,ENSG00000139278,GLIPR1
CRRMDisjoint,ENSG00000139572,GPR84
CRRMDisjoint,ENSG00000145287,PLAC8
CRRMDisjoint,ENSG00000151651,ADAM8
CRRMDisjoint,ENSG00000160883,HK3
CRRMDisjoint,ENSG00000163131,CTSS
CRRMDisjoint,ENSG00000164733,CTSB
CRRMDisjoint,ENSG00000171236,LRG1
CRRMDisjoint,ENSG00000184584,STING1
CRRMDisjoint,ENSG00000241839,PLEKHO2
MCPNeutrophils,ENSG00000093134,VNN3P
MCPNeutrophils,ENSG00000106780,MEGF9
MCPNeutrophils,ENSG00000127954,STEAP4
MCPNeutrophils,ENSG00000140332,TLE3
MCPNeutrophils,ENSG00000147454,SLC25A37
MCPNeutrophils,ENSG00000157551,KCNJ15
MCPNeutrophils,ENSG00000162747,FCGR3B
MCPNeutrophils,ENSG00000163464,CXCR1
MCPNeutrophils,ENSG00000167434,CA4
MCPNeutrophils,ENSG00000170956,CEACAM3
MCPNeutrophils,ENSG00000173535,TNFRSF10C
MCPNeutrophils,ENSG00000180871,CXCR2
MCPNeutrophils,ENSG00000186529,CYP4F3
MCPNeutrophils,ENSG00000196663,TECPR2
MCPMonocytic,ENSG00000105967,TFEC
MCPMonocytic,ENSG00000107551,RASSF4
MCPMonocytic,ENSG00000115919,KYNU
MCPMonocytic,ENSG00000146070,PLA2G7
MCPMonocytic,ENSG00000182578,CSF1R
MCPMonocytic,ENSG00000184060,ADAP2
MCPMonocytic,ENSG00000187474,FPR3
~~~~~~~~

### analysis/clinical_incremental/scripts/clinical_incremental.py

<!-- source-file {"path":"results/03_clinical_associations/analysis/clinical_incremental/scripts/clinical_incremental.py","bytes":21239,"sha256":"9b8f69aa0365656820d64b095f37957e0cae2f3f507d2d1d6ec2eb14d016e242"} -->
~~~~~~~~python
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
~~~~~~~~

### supplements/compare_granule_leave_one_profile_out.py

<!-- source-file {"path":"results/03_clinical_associations/supplements/compare_granule_leave_one_profile_out.py","bytes":10332,"sha256":"2062c9c05bedda9cb4c50ee27548793b2a8d1ed33576b4ad3fce43fb96ed08fb"} -->
~~~~~~~~python
"""Compare the full granule RNA score with the archived leave-one-profile analyses."""

import argparse
import ast
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import expit


def read_ridge_fitter(script_path):
    tree = ast.parse(script_path.read_text(), filename=str(script_path))
    fitter = [node for node in tree.body
              if isinstance(node, ast.FunctionDef) and node.name == "ridge_logistic"]
    if len(fitter) != 1:
        raise ValueError("Could not locate the archived ridge-logistic fitter")
    namespace = {"np": np, "math": math, "expit": expit}
    exec(compile(ast.Module(body=fitter, type_ignores=[]), str(script_path), "exec"), namespace)
    return namespace["ridge_logistic"]


def metrics(outcomes, probabilities):
    probabilities = np.asarray(probabilities)
    safe = np.clip(probabilities, 1e-12, 1 - 1e-12)
    positive = outcomes == 1
    n_positive = int(positive.sum())
    ranks = stats.rankdata(probabilities)
    return {
        "logloss": float(-np.mean(outcomes * np.log(safe) + (1 - outcomes) * np.log1p(-safe))),
        "Brier": float(np.mean((probabilities - outcomes) ** 2)),
        "AUC": float((ranks[positive].sum() - n_positive * (n_positive + 1) / 2)
                     / (n_positive * (len(outcomes) - n_positive))),
    }


def compare_models(inc, validated_sets_file, output):
    source = inc / "scripts" / "clinical_incremental.py"
    ridge = read_ridge_fitter(source)
    member_file = inc / "parameters" / "resolved_score_members.csv"
    members = pd.read_csv(member_file)
    groups = {name: data.set_index("human_ensembl")["display_symbol"]
              for name, data in members.groupby("set_name", sort=False)}
    validated = json.loads(validated_sets_file.read_text())
    full_ids = groups["CRRM25"]
    omit_ids = groups["CRRM24"]
    assert len(full_ids) == 24 and full_ids.index.is_unique
    assert len(omit_ids) == 23 and omit_ids.index.is_unique
    assert set(full_ids.index) == set(validated["Neutrophil degranulation"])
    assert set(omit_ids.index) == set(validated["Degranulation without LCN2"])
    removed = full_ids.loc[full_ids.index.difference(omit_ids.index)]
    assert removed.tolist() == ["LCN2"]
    feature_sets = {"full": full_ids, "LCN2_omitted": omit_ids,
                    "neutrophil_reference": groups["Zhang10"], "IFN_reference": groups["IFNUnion"]}

    old_prob = inc / "tables" / "19_leave_one_unit_out_predictions.csv"
    old_metrics = inc / "tables" / "20_descriptive_out_of_fold_comparison.csv"
    old_predictions = pd.read_csv(old_prob).set_index(["dataset", "sample_id", "model"])
    old_summary = pd.read_csv(old_metrics).set_index("dataset")
    summary = []
    verified = []
    evidence_sources = [source, member_file, validated_sets_file, old_prob, old_metrics]
    scenarios = {
        "GSE246622": (36, 79),
        "GSE69606": (8, 9),
        "GSE105450": (56, 33),
        "GSE246622_RMA": (36, 79),
    }
    for dataset, (positive, reference) in scenarios.items():
        processed = inc / "data" / "processed"
        expression_file = processed / f"{dataset}_target_log_expression.csv.gz"
        metadata_file = processed / f"{dataset}_metadata.csv"
        evidence_sources.extend([expression_file, metadata_file])
        expression = pd.read_csv(expression_file, index_col=0, float_precision="round_trip")
        metadata = pd.read_csv(metadata_file).set_index("sample_id")
        assert metadata.index.is_unique and expression.index.is_unique
        assert expression.columns.tolist() == metadata.index.tolist()
        reference_cols = np.flatnonzero(metadata.reference_for_scaling.astype(str).str.lower().eq("true"))
        ref_sd = expression.iloc[:, reference_cols].std(axis=1, ddof=1)
        expression = expression.loc[np.isfinite(ref_sd) & (ref_sd > 1e-8)]
        raw = expression.to_numpy()

        if dataset == "GSE69606":
            severity = metadata.loc[metadata.visit.eq("Acute") & metadata.group.isin(["Mild", "Severe"])]
            case_ids = severity.index.tolist()
            outcomes = severity.group.eq("Severe").astype(float).to_numpy()
            clinical = np.ones((len(case_ids), 1))
        else:
            source_dataset = "GSE246622" if dataset.endswith("_RMA") else dataset
            design_file = inc.parent / "clinical" / "models" / f"{source_dataset}_adjusted_design.csv"
            evidence_sources.append(design_file)
            design = pd.read_csv(design_file).set_index("sample_id")
            case_ids = design.index.tolist()
            outcomes = design["high"].to_numpy(float)
            clinical = design.drop(columns=["high"]).to_numpy()
        assert len(case_ids) == len(set(case_ids)) == len(outcomes) == positive + reference
        assert int(outcomes.sum()) == positive
        assert metadata.loc[case_ids, "unit_id"].is_unique
        assert np.isfinite(clinical).all() and np.all(clinical[:, 0] == 1)
        case_cols = expression.columns.get_indexer(case_ids)
        assert np.all(case_cols >= 0) and set(case_cols).issubset(reference_cols)
        take = {}
        for name, genes in feature_sets.items():
            take[name] = expression.index.get_indexer(genes.index.intersection(expression.index, sort=False))
        assert len(take["full"]) == (24 if dataset in ("GSE246622", "GSE246622_RMA") else 22)
        assert len(take["LCN2_omitted"]) == len(take["full"]) - 1
        assert len(take["neutrophil_reference"]) >= 7
        assert len(take["IFN_reference"]) / len(feature_sets["IFN_reference"]) >= 0.70

        probabilities = {name: [] for name in ("baseline", "full", "LCN2_omitted")}
        for i, case in enumerate(case_cols):
            train = np.arange(len(outcomes)) != i
            reference_without_case = reference_cols[reference_cols != case]
            counts = raw[:, reference_without_case]
            mean = counts.mean(axis=1)
            sd = counts.std(axis=1, ddof=1)
            assert np.all(sd[np.unique(np.concatenate(list(take.values())))] > 1e-8)
            z = (raw[:, case_cols] - mean[:, None]) / sd[:, None]
            scores = {name: z[indices].mean(axis=0) for name, indices in take.items()}
            baseline = np.column_stack([clinical, scores["neutrophil_reference"], scores["IFN_reference"]])
            models = {
                "baseline": baseline,
                "full": np.column_stack([baseline, scores["full"]]),
                "LCN2_omitted": np.column_stack([baseline, scores["LCN2_omitted"]]),
            }
            for name, A in models.items():
                A = A.copy()
                center = A[train, 1:].mean(axis=0)
                scale = A[train, 1:].std(axis=0, ddof=1)
                scale[scale < 1e-12] = 1
                A[:, 1:] = (A[:, 1:] - center) / scale
                coefficients, _, gradient = ridge(A[train], outcomes[train], penalty=1.0)
                assert gradient < 1e-6
                probabilities[name].append(float(expit(A[i] @ coefficients)))

        for method, label in [("baseline", "Baseline"), ("LCN2_omitted", "Augmented")]:
            index = [(dataset, case, label) for case in case_ids]
            replayed = old_predictions.loc[index, "held_out_probability"].to_numpy()
            assert np.array_equal(old_predictions.loc[index, "high"].to_numpy(), outcomes)
            assert np.allclose(probabilities[method], replayed, atol=2e-8, rtol=2e-8), (dataset, method)

        baseline_metrics = metrics(outcomes, probabilities["baseline"])
        for name in ("full", "LCN2_omitted"):
            augmented_metrics = metrics(outcomes, probabilities[name])
            if name == "LCN2_omitted":
                for metric in baseline_metrics:
                    assert np.isclose(baseline_metrics[metric], old_summary.loc[dataset, "Baseline_"+metric])
                    assert np.isclose(augmented_metrics[metric], old_summary.loc[dataset, "Augmented_"+metric])
            summary.append(dict(
                dataset=dataset, role=old_summary.loc[dataset, "role"],
                augmented_score="Full 24-gene score" if name == "full" else "LCN2-omitted score",
                n_positive=positive, n_reference=reference, n_measured_subset=len(take[name]),
                **{f"Baseline_{key}": value for key, value in baseline_metrics.items()},
                **{f"Augmented_{key}": value for key, value in augmented_metrics.items()},
                logloss_improvement=baseline_metrics["logloss"] - augmented_metrics["logloss"],
                Brier_improvement=baseline_metrics["Brier"] - augmented_metrics["Brier"],
                AUC_difference=augmented_metrics["AUC"] - baseline_metrics["AUC"],
            ))
        verified.append({"dataset": dataset, "held_out_profiles": len(case_ids),
                         "baseline_and_LCN2_omitted_reproduced": True})
    output.mkdir(parents=True, exist_ok=True)
    result = pd.DataFrame(summary)
    result.to_csv(output/"granule_leave_one_profile_out.csv", index=False)
    audit = {
        "reference_predictors": ["clinical covariates when available", "Zhang et al. ten-gene mean-z score",
                                 "Hallmark IFN alpha/gamma union mean-z score"],
        "penalty": 1,
        "fold_scaling": "Gene-reference parameters exclude the held-out profile. Model scaling uses training profiles.",
        "role": "Descriptive within-cohort comparison",
        "archived_replay": verified,
        "source_sha256": {str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                          for p in sorted(set(evidence_sources))},
    }
    (output/"granule_leave_one_profile_out_audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False)+"\n")
    print(result[["dataset", "augmented_score", "n_measured_subset", "logloss_improvement",
                  "Brier_improvement", "AUC_difference"]].to_string(index=False))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("incremental_reanalysis", type=Path)
    cli.add_argument("validated_sets", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    compare_models(args.incremental_reanalysis, args.validated_sets, args.output)
~~~~~~~~

