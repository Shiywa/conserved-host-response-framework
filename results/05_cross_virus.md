# 3.5 Cross-virus comparisons

Figures 5 and S6. Table S6.

## Figure generation

### figures/figure_05_and_s06.py

<!-- source-file {"path":"results/05_cross_virus/figures/figure_05_and_s06.py","bytes":17545,"sha256":"37a493fa57ea7e09e077544a1da2aabdd87418e3504361f57d532af6a7cbdc50"} -->
~~~~~~~~python
"""Six-panel main figure and four-module supplement from unchanged Result5 outputs."""
from pathlib import Path
import ast,json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle,Patch
from matplotlib.text import Text
from matplotlib.colors import ListedColormap

OUT=Path(__file__).resolve().parents[1];F=OUT/'figures';TAG='CRRM452';R4=(OUT.parent/'Result4') if (OUT.parent/'Result4').exists() else OUT.parent/'Result4_analysis'
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+'\n')
code=(R4/'scripts/plot.py').read_text();tree=ast.parse(code)
for name in ['new','ax','letter','clean','zero','heatmap','save']:
    node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name==name);exec(ast.get_source_segment(code,node))
original_save=save
def save(fig,stem):
    extra={a.get_gid():dict(xlim=list(a.get_xlim()),ylim=list(a.get_ylim()),scatter_offsets=[np.asarray(c.get_offsets()).tolist() for c in a.collections if type(c).__name__=='PathCollection'],scatter_facecolors=[np.asarray(c.get_facecolors()).tolist() for c in a.collections if type(c).__name__=='PathCollection'],annotations=[dict(text=t.get_text(),xy=list(t.xy),text_position=list(t.xyann)) for t in a.texts if hasattr(t,'xyann')]) for a in fig.axes}
    original_save(fig,stem);p=F/(stem+'_layout.json');d=json.loads(p.read_text());d['actual_artist_extra']=extra;dump(p,d)
plt.rcParams.update({'font.family':'Arial','font.size':7,'axes.labelsize':7,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'legend.title_fontsize':7,'axes.titlesize':7,'axes.linewidth':.5,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2,'ytick.major.size':2,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
TEAL='#287D8E';ORANGE='#D7813D';BLUE='#486F9A';PURPLE='#81649A';GRAY='#777777';RED='#BB4F4A'
E=pd.read_csv(OUT/'results/virus_comparison_effects.csv');S=pd.read_csv(OUT/'results/profile_scores.csv');M=pd.read_csv(OUT/'results/sensitivity_effects.csv');R=pd.read_csv(OUT/'results/locked_gene_replication.csv');R=R[R.replicated].sort_values('adjusted_P_discovery');D=pd.read_csv(OUT/'results/DC_time_matched_donor_values.csv');U=pd.read_csv(OUT/'results/participant_donor_values.csv');RN=pd.read_csv(OUT/'results/rank_induction_and_replication_effects.csv')
branches=['IFN-alpha','IFN-gamma','TNF / NF-kB','TLR signaling','Neutrophil degranulation','RTK signaling','Microtubule'];bn=['IFN-α','IFN-γ','TNF / NF-κB','TLR','Granule annotation','RTK (down-directed)','Microtubule (down-directed)'];ct=['B_cell','T_cell','NK_cell','Monocyte'];cs=['B','T','NK','Mono.'];donorcolors=[TEAL,ORANGE,PURPLE]
payload={'version':TAG,'statistics_recomputed':False,'main':{},'supplement':{},'core_members':452,'main_panel_count':6,'supplement_modules':4}
def get(key,target='CRRM388'):return E[E.key.eq(key)&E.score.eq(target)].iloc[0]
def rec(panel,rows,supp=False):payload['supplement' if supp else 'main'][panel]=rows
def ef(a,r,y,color=TEAL,marker='o',gid=None,qcol='adjusted_P',ms=3):
    if not np.isfinite(r.estimate):return
    q=r.get(qcol,np.nan);item=a.errorbar(r.estimate,y,xerr=[[r.estimate-r.lower],[r.upper-r.estimate]],fmt=marker,color=color,mfc=color if q<.05 else 'white',mec=color,mew=.75,ms=ms,elinewidth=.7,capsize=1.3)
    item.lines[0].set_gid(gid or str(r.get('key',''))+'|'+str(r.get('score','')))

fig=new(197,'Fig5');letter(fig,'A',4,10)
for source,x,w,groups,label in [('GSE38900_GPL6884',16,49,['Healthy','RSV','Influenza','Rhinovirus'],'Dallas (GSE38900)'),('GSE42026',85,29,['Healthy','RSV','Influenza'],'UK (GSE42026)')]:
    a=ax(fig,x,18,w,36,'5A_'+source);rows=[];random=np.random.default_rng(100)
    for i,group in enumerate(groups):
        g=S[S.source_label.eq(source)&S.analysis_group.eq(group)];v=g.CRRM388.to_numpy();c={'Healthy':GRAY,'RSV':TEAL,'Influenza':ORANGE,'Rhinovirus':PURPLE}[group]
        a.scatter(i+random.uniform(-.18,.18,len(v)),v,s=3.5,facecolors=c,edgecolors='none',alpha=.65,zorder=2)
        a.boxplot(v,positions=[i],widths=.56,showfliers=False,patch_artist=True,boxprops=dict(facecolor='none',edgecolor=c,lw=.65),whiskerprops=dict(color=c,lw=.6),capprops=dict(color=c,lw=.6),medianprops=dict(color=c,lw=1.))
        rows.append(dict(source=source,group=group,n=len(v),values=v.tolist(),median=float(np.median(v))))
    a.set(xticks=range(len(groups)),xticklabels=[{'Healthy':'HC','RSV':'RSV','Influenza':'Flu','Rhinovirus':'RV'}[g]+'\n'+str(len(S[S.source_label.eq(source)&S.analysis_group.eq(g)])) for g in groups],xlabel=label,ylim=(-.62,1.54),yticks=[-.5,0,.5,1,1.5]);a.axhline(0,color='#aaaaaa',lw=.5,zorder=0);clean(a)
    if source.startswith('GSE38900'):a.set_ylabel('CRRM score\n(within-study reference)')
    rec('5A_'+source,rows)

letter(fig,'B',119,10);a=ax(fig,160,18,42,36,'5B');rr=[]
for i,(key,color,marker) in enumerate([('Dallas_RSV_Influenza',BLUE,'o'),('UK_RSV_Influenza',TEAL,'s'),('Dallas_RSV_Rhinovirus',BLUE,'o')]):
    r=get(key);ef(a,r,i,color,marker);rr.append(r.to_dict())
zero(a);clean(a);a.set(yticks=range(3),yticklabels=['Dallas: RSV−flu','UK: RSV−flu','Dallas: RSV−RV'],ylim=(2.5,-.5),xlabel='Within-study CRRM difference',xlim=(-.65,.15),xticks=[-.6,-.3,0]);a.legend([Line2D([],[],ls='',marker=m,color=c,ms=3) for c,m in [(BLUE,'o'),(TEAL,'s')]],['Dallas','UK'],frameon=False,ncol=2,handlelength=.7,handletextpad=.3,columnspacing=.8,loc='lower right',bbox_to_anchor=(1.03,1.05),borderpad=0);rec('5B',rr)

letter(fig,'C',4,72);a=ax(fig,53,80,39,30,'5C');keys=['Dallas_RSV_Influenza','UK_RSV_Influenza','Dallas_RSV_Rhinovirus'];rr=[[get(k,t) for k in keys] for t in branches];mesh=heatmap(a,[[r.estimate for r in row] for row in rr],'RdBu_r',-1.1,1.1)
for i,row in enumerate(rr):
    for j,r in enumerate(row):
        if r.adjusted_P<.05:a.text(j,i,'*',ha='center',va='center',color='white' if abs(r.estimate)>.65 else 'black',fontsize=7)
a.add_patch(Rectangle((-.5,1.5),2,1,fill=False,lw=.7,edgecolor='#333333'))
a.set(yticks=range(7),yticklabels=bn,xticks=range(3),xticklabels=['Dallas\nvs flu','UK\nvs flu','Dallas\nvs RV']);a.get_yticklabels()[2].set_fontweight('bold');a.tick_params(length=0);cax=ax(fig,96,80,2.4,30,'5C_colorbar');cb=fig.colorbar(mesh,cax=cax,ticks=[-1,0,1]);cb.set_label('RSV−comparator',labelpad=2);rec('5C',dict(rows=branches,columns=keys,values=[r.to_dict() for row in rr for r in row]))

letter(fig,'D',119,72);a=ax(fig,155,80,47,30,'5D');rr=[]
for i,cell in enumerate(ct):
    for off,target,color,marker,size in [(-.20,'CRRM388','black','D',3),(0,'IFN-list overlap',PURPLE,'o',3),(.20,'Outside IFN lists',TEAL,'s',3.7)]:
        r=get('PBMC_'+cell+'_RSV_COVID',target);ef(a,r,i+off,color,marker,ms=size);rr.append(r.to_dict())
zero(a);clean(a);a.set(yticks=range(4),yticklabels=['B (19/17)','T (19/17)','NK (19/17)','Mono. (19/15)'],ylim=(3.6,-.6),xlabel='PBMC RSV−COVID',xticks=[-.6,-.3,0]);a.legend([Line2D([],[],ls='',marker=m,color=c,ms=3) for c,m in [(TEAL,'s'),('black','D'),(PURPLE,'o')]],['Outside IFN lists','Total','IFN-list overlap'],frameon=False,ncol=3,handlelength=.7,handletextpad=.25,columnspacing=.5,loc='lower right',bbox_to_anchor=(1.03,1.06),borderpad=0);rec('5D',rr)

letter(fig,'E',4,128);a=ax(fig,18,144,84,36,'5E');gg=pd.read_csv(OUT/'results/gene_induction_and_difference.csv');xx=gg[gg.key.eq('Dallas_Influenza_Healthy')].set_index('human_ensembl');yy=gg[gg.key.eq('Dallas_RSV_Healthy')].set_index('human_ensembl');diff=pd.read_csv(OUT/'results/discovery_gene_differences.csv');diff=diff[diff.key.eq('Dallas_RSV_Influenza')].set_index('human_ensembl');ids=xx.index[xx.measured&yy.measured];v=diff.loc[ids];cols=np.where(v.adjusted_P.lt(.05),BLUE,'#b7b7b7');a.scatter(xx.loc[ids,'aligned_gene_effect'],yy.loc[ids,'aligned_gene_effect'],s=7,c=cols,edgecolors='none',alpha=.85)
rid=R.human_ensembl;a.scatter(xx.loc[rid,'aligned_gene_effect'],yy.loc[rid,'aligned_gene_effect'],s=18,facecolors='none',edgecolors=RED,lw=.85)
extent=np.r_[xx.loc[ids,'aligned_gene_effect'],yy.loc[ids,'aligned_gene_effect']];lims=(min(-1.3,float(np.nanmin(extent))-.2),max(2.,float(np.nanmax(extent))+.2));a.plot(lims,lims,color=GRAY,lw=.5,ls='--');a.axhline(0,color=GRAY,lw=.4);a.axvline(0,color=GRAY,lw=.4);clean(a);a.set(xlim=lims,ylim=lims,xlabel='Influenza−HC signed gene change',ylabel='RSV−HC signed gene change');a.locator_params(axis='both',nbins=4)
positions={'RRBP1':(1.72,-1.03),'CFLAR':(-.36,-1.36),'ZCCHC2':(1.35,1.65),'LYN':(.19,1.26),'TLR2':(1.50,.42),'RNF213':(.80,-1.42)};annotations=[]
for r in R.itertuples():
    xy=(float(xx.loc[r.human_ensembl,'aligned_gene_effect']),float(yy.loc[r.human_ensembl,'aligned_gene_effect']));textpos=positions[r.display_symbol];a.annotate(r.display_symbol,xy=xy,xytext=textpos,fontsize=7,va='center',ha='left',color='#222222',bbox=dict(boxstyle='square,pad=.13',facecolor='white',edgecolor='none',alpha=.94),arrowprops=dict(arrowstyle='-',lw=.55,color='#555555',shrinkA=1.5,shrinkB=3.0));annotations.append(dict(gene=r.display_symbol,point=xy,label=textpos))
a.legend([Line2D([],[],ls='',marker='o',color=c,ms=3,mfc='none' if c==RED else c) for c in ['#b7b7b7',BLUE,RED]],['Other members','Dallas discoveries (124)','UK-replicated (6)'],frameon=False,loc='lower left',bbox_to_anchor=(0,1.03),ncol=2,handlelength=.7,handletextpad=.25,columnspacing=.6,labelspacing=.15,borderpad=.1);rec('5E',dict(genes=ids.tolist(),x=xx.loc[ids,'aligned_gene_effect'].tolist(),y=yy.loc[ids,'aligned_gene_effect'].tolist(),direct_adjusted_P=v.adjusted_P.tolist(),annotations=annotations,gene_family=904,replication_family=452))

letter(fig,'F',119,128);a=ax(fig,150,144,52,36,'5F');rr=[]
for i,r in enumerate(R.itertuples()):
    for off,source,color,marker in [(-.13,'discovery',BLUE,'o'),(.13,'replication',TEAL,'s')]:
        if source=='discovery':z=diff.loc[r.human_ensembl];q=pd.Series(dict(estimate=r.aligned_gene_effect_discovery,lower=z.lower,upper=z.upper,adjusted_P=r.adjusted_P_discovery))
        else:q=pd.Series(dict(estimate=r.aligned_gene_effect_replication,lower=r.lower,upper=r.upper,adjusted_P=r.adjusted_P_replication))
        ef(a,q,i+off,color,marker,gid=r.display_symbol+'|'+source);rr.append(dict(gene=r.display_symbol,source=source,**q.to_dict()))
zero(a);clean(a);a.set(yticks=range(len(R)),yticklabels=R.display_symbol.tolist(),ylim=(len(R)-.5,-.6),xlabel='RSV−flu signed gene difference\n(within-study reference)',xlim=(min(-2.8,min(q['lower'] for q in rr)-.06),.15),xticks=[-2,-1,0]);a.legend([Line2D([],[],ls='',marker=m,color=c,ms=3) for c,m in [(BLUE,'o'),(TEAL,'s')]],['Dallas','UK'],frameon=False,ncol=2,loc='lower right',bbox_to_anchor=(1.02,1.06),handlelength=.7,handletextpad=.3,borderpad=0);rec('5F',rr);save(fig,'Figure5_'+TAG)

# Supplement: full-width sensitivity, paired PBMC modules, then one DC module.
fig=new(204,'FigS6');letter(fig,'A',4,10);a=ax(fig,57,18,145,42,'S6A')
keys=['Dallas_RSV_Influenza','Dallas_RSV_Rhinovirus']+['PBMC_'+cell+'_RSV_COVID' for cell in ct]+['DC_RSV_Flu','UK_RSV_Influenza'];methods=['Primary','Signed transcriptome rank','Age/sex HC3','Common measured members','Minimum15cells','Minimum50cells','Detection-supported members'];vals=np.full((8,7),np.nan);rr=[]
for i,key in enumerate(keys):
    for j,method in enumerate(methods):
        if key=='UK_RSV_Influenza':h=E[E.key.eq(key)&E.score.eq('CRRM388')] if method=='Primary' else RN[RN.key.eq(key)&RN.score.eq('CRRM388')] if method=='Signed transcriptome rank' else pd.DataFrame()
        else:h=E[E.key.eq(key)&E.score.eq('CRRM388')] if method=='Primary' else M[M.key.eq(key)&M.score.eq('CRRM388')&M.method.eq(method)]
        if len(h) and np.isfinite(h.iloc[0].estimate):
            r=h.iloc[0];q=r.get('adjusted_P',r.get('adjusted_P_BH7',np.nan));vals[i,j]=np.sign(r.estimate)*(1 if q<.05 else .35);rr.append(dict(key=key,method=method,estimate=r.estimate,adjusted_P=q,scope='UK replication BH3' if key.startswith('UK_') else 'Primary direct family BH7'))
mesh=heatmap(a,vals,ListedColormap([BLUE,'#c7d6e5','white','#e7cfb7',ORANGE]),-1,1)
for i in range(8):
    for j in range(7):
        if not np.isfinite(vals[i,j]):a.text(j,i,'—',ha='center',va='center',fontsize=7,color='#777777')
        elif abs(vals[i,j])==1:a.text(j,i,'*',ha='center',va='center',fontsize=7,color='white')
a.axhline(6.5,color='#333333',lw=.85);a.set(yticks=range(8),yticklabels=['Dallas: RSV−flu','Dallas: RSV−RV','PBMC: B','PBMC: T','PBMC: NK','PBMC: Mono.','DC: RSV−flu','UK: RSV−flu (replication)'],xticks=range(7),xticklabels=['Primary','Rank','Age/sex','313 common\nmembers','≥15 cells','≥50 cells','Detection-\nsupported']);a.tick_params(length=0)
a.legend([Patch(color=BLUE),Patch(color=ORANGE),Line2D([],[],ls='',marker='*',color='#444444',ms=4),Line2D([],[],ls='-',color=GRAY,lw=.7)],['Lower in RSV','Higher in RSV','Adjusted P<0.05','Unavailable'],ncol=4,frameon=False,loc='lower right',bbox_to_anchor=(1.01,1.05),handlelength=.8,handletextpad=.3,columnspacing=.9,borderpad=0);rec('S6A',dict(rows=rr,matrix=vals.tolist(),keys=keys,methods=methods),True)

letter(fig,'B',4,74);rr=[]
for j,(method,x) in enumerate([('Primary',23),('Signed transcriptome rank',71)]):
    a=ax(fig,x,82,33,32,'S6B_'+str(j))
    for i,cell in enumerate(ct):
        for off,target,color,marker in [(-.13,'Outside IFN lists',TEAL,'o'),(.13,'Neutrophil degranulation',ORANGE,'s')]:
            key='PBMC_'+cell+'_RSV_COVID';r=get(key,target) if method=='Primary' else M[M.key.eq(key)&M.score.eq(target)&M.method.eq(method)].iloc[0];qcol='adjusted_P' if method=='Primary' else 'adjusted_P_BH7';ef(a,r,i+off,color,marker,qcol=qcol);rr.append({**r.to_dict(),'display_method':method})
    zero(a);clean(a);a.set(yticks=range(4),yticklabels=cs if j==0 else [],ylim=(3.6,-.6),xlabel=('Gene-z' if j==0 else 'Rank')+'\nRSV−COVID');a.locator_params(axis='x',nbins=3)
a.legend([Line2D([],[],ls='',marker=m,color=c,ms=3) for c,m in [(TEAL,'o'),(ORANGE,'s')]],['Outside IFN lists','Granule annotation'],frameon=False,ncol=2,loc='upper right',bbox_to_anchor=(1.02,-.50),borderpad=0,handlelength=.7,handletextpad=.3,columnspacing=.6);rec('S6B',rr,True)

letter(fig,'C',119,74);comp=pd.read_csv(OUT/'results/PBMC_composition_effects.csv');rankcomp=pd.read_csv(OUT/'results/PBMC_rank_composition_effects.csv');rr=[]
for j,(table,x) in enumerate([(comp,154),(rankcomp,184)]):
    a=ax(fig,x,82,19,32,'S6C_'+str(j))
    for i,target in enumerate(['CRRM388','IFN-list overlap','Outside IFN lists']):
        for off,method,color,marker in [(-.15,'Observed composition',GRAY,'o'),(.15,'Fixed healthy composition',TEAL,'s')]:
            r=table[table.score.eq(target)&table.method.eq(method)].iloc[0];r['CI_exclusion_flag']=0 if r.lower*r.upper>0 else 1;ef(a,r,i+off,color,marker,qcol='CI_exclusion_flag');rr.append({**r.to_dict(),'scoring':'Gene-z' if j==0 else 'Rank'})
    zero(a);clean(a);a.set(yticks=range(3),yticklabels=['Total','IFN overlap','Outside IFN'] if j==0 else [],ylim=(2.6,-.6),xlabel=('Gene-z' if j==0 else 'Rank')+'\nRSV−COVID');a.locator_params(axis='x',nbins=2)
a.legend([Line2D([],[],ls='',marker=m,color=c,ms=3) for c,m in [(GRAY,'o'),(TEAL,'s')]],['Observed composition','Fixed healthy composition'],frameon=False,ncol=1,loc='upper right',bbox_to_anchor=(1.04,-.50),borderpad=0,handlelength=.7,handletextpad=.3,labelspacing=.1);rec('S6C',rr,True)

letter(fig,'D',4,143);rr=[]
for j,target in enumerate(['CRRM388','IFN-list overlap','Outside IFN lists']):
    a=ax(fig,16+35*j,155,25,32,'S6D_time_'+str(j));g=D[D.cell.eq('Dendritic_cell')&D.case.eq('RSV')&D.control.eq('Flu')&D.score.eq(target)]
    for k,(donor,h) in enumerate(g.groupby('donor')):
        h=h.set_index('time').loc[['4h','8h','18h']];line=a.plot(range(3),h.difference,color=donorcolors[k],lw=.75,marker='o',ms=2.3)[0];line.set_gid(target+'|'+donor);rr+=h.reset_index().to_dict('records')
    a.axhline(0,color=GRAY,lw=.5);clean(a);a.set(xticks=range(3),xticklabels=['4','8','18'],xlabel={'CRRM388':'Total CRRM\nTime (h)','IFN-list overlap':'IFN-list overlap\nTime (h)','Outside IFN lists':'Outside IFN lists\nTime (h)'}[target]);a.locator_params(axis='y',nbins=3)
    if j==0:
        a.set_ylabel('RSV−flu difference');a.legend([Line2D([],[],color=c,marker='o',ms=2.3,lw=.75) for c in donorcolors],['Donor 1','Donor 2','Donor 3'],frameon=False,ncol=3,loc='lower left',bbox_to_anchor=(-.04,1.08),borderpad=0,handlelength=.8,handletextpad=.25,columnspacing=.7)
rec('S6D_time',rr,True)
a=ax(fig,150,155,52,32,'S6D_mean');rr=[]
for i,key in enumerate(['DC_RSV_Flu','DC_RSV_HK']):
    ca=U[U.key.eq(key)&U.score.eq('CRRM388')&U.role.eq('case')].set_index('analysis_unit').value;co=U[U.key.eq(key)&U.score.eq('CRRM388')&U.role.eq('control')].set_index('analysis_unit').value;delta=ca-co
    for j,(u,v) in enumerate(delta.items()):a.plot(v,i+[-.15,0,.15][j],'o',color=donorcolors[j],ms=3)
    r=get(key);ef(a,r,i+.30,'black','D');rr.append(dict(key=key,donors=delta.to_dict(),model=r.to_dict()))
zero(a);clean(a);a.set(yticks=[0,1],yticklabels=['RSV−flu','RSV−HK'],ylim=(1.8,-.5),xlabel='Time-averaged total CRRM\nRSV−comparator',xlim=(-.6,.4),xticks=[-.5,0,.3]);a.legend([Line2D([],[],color='black',marker='D',ls='-',lw=.7,ms=3)],['Mean (95% CI)'],frameon=False,loc='lower right',bbox_to_anchor=(1.02,1.08),handlelength=1.2,borderpad=0);rec('S6D_mean',rr,True);save(fig,'FigureS6_'+TAG)
dump(OUT/'audit'/f'figure_payload_{TAG}.json',payload)
~~~~~~~~

## Analysis and supplementary workflows

### analysis/Result5_analysis/parameters/analysis_plan_v1.json

<!-- source-file {"path":"results/05_cross_virus/analysis/Result5_analysis/parameters/analysis_plan_v1.json","bytes":12665,"sha256":"e6f33b76797e074b53c625398a760183c3e129a39cf2a3d479bc84821eb0f678"} -->
~~~~~~~~json
{
  "status": "DECLARED_BEFORE_NEW_CROSS_VIRUS_CRRM388_SCORING",
  "declared_at": "2026-11-13T06:58:10.470290+00:00",
  "question": "Shared respiratory-virus response versus virus-associated differences in the frozen CRRM; no diagnostic model or gene-set rebuilding",
  "retrospective": true,
  "known_results": "Results1–4 and historical70-gene analysis already known; no new388 multivirus scores/effects inspected before this declaration",
  "core_members": 388,
  "up": 280,
  "down": 108,
  "branches": 7,
  "signatures": "Unchanged frozen members/signs/overlapping annotations and Hallmark membership components",
  "specifications": [
    {
      "key": "Dallas_RSV_Healthy",
      "source": "GSE38900_GPL6884",
      "cell": "Whole blood",
      "case": "RSV",
      "control": "Healthy",
      "paired": false,
      "total_family": "Clinical shared induction"
    },
    {
      "key": "Dallas_Influenza_Healthy",
      "source": "GSE38900_GPL6884",
      "cell": "Whole blood",
      "case": "Influenza",
      "control": "Healthy",
      "paired": false,
      "total_family": "Clinical shared induction"
    },
    {
      "key": "Dallas_Rhinovirus_Healthy",
      "source": "GSE38900_GPL6884",
      "cell": "Whole blood",
      "case": "Rhinovirus",
      "control": "Healthy",
      "paired": false,
      "total_family": "Clinical shared induction"
    },
    {
      "key": "Dallas_RSV_Influenza",
      "source": "GSE38900_GPL6884",
      "cell": "Whole blood",
      "case": "RSV",
      "control": "Influenza",
      "paired": false,
      "total_family": "Direct virus total"
    },
    {
      "key": "Dallas_RSV_Rhinovirus",
      "source": "GSE38900_GPL6884",
      "cell": "Whole blood",
      "case": "RSV",
      "control": "Rhinovirus",
      "paired": false,
      "total_family": "Direct virus total"
    },
    {
      "key": "PBMC_B_cell_RSV_COVID",
      "source": "Infant_PBMC",
      "cell": "B_cell",
      "case": "RSV",
      "control": "COVID",
      "paired": false,
      "total_family": "Direct virus total"
    },
    {
      "key": "PBMC_B_cell_RSV_Healthy",
      "source": "Infant_PBMC",
      "cell": "B_cell",
      "case": "RSV",
      "control": "Healthy",
      "paired": false,
      "total_family": "PBMC shared induction"
    },
    {
      "key": "PBMC_B_cell_COVID_Healthy",
      "source": "Infant_PBMC",
      "cell": "B_cell",
      "case": "COVID",
      "control": "Healthy",
      "paired": false,
      "total_family": "PBMC shared induction"
    },
    {
      "key": "PBMC_T_cell_RSV_COVID",
      "source": "Infant_PBMC",
      "cell": "T_cell",
      "case": "RSV",
      "control": "COVID",
      "paired": false,
      "total_family": "Direct virus total"
    },
    {
      "key": "PBMC_T_cell_RSV_Healthy",
      "source": "Infant_PBMC",
      "cell": "T_cell",
      "case": "RSV",
      "control": "Healthy",
      "paired": false,
      "total_family": "PBMC shared induction"
    },
    {
      "key": "PBMC_T_cell_COVID_Healthy",
      "source": "Infant_PBMC",
      "cell": "T_cell",
      "case": "COVID",
      "control": "Healthy",
      "paired": false,
      "total_family": "PBMC shared induction"
    },
    {
      "key": "PBMC_NK_cell_RSV_COVID",
      "source": "Infant_PBMC",
      "cell": "NK_cell",
      "case": "RSV",
      "control": "COVID",
      "paired": false,
      "total_family": "Direct virus total"
    },
    {
      "key": "PBMC_NK_cell_RSV_Healthy",
      "source": "Infant_PBMC",
      "cell": "NK_cell",
      "case": "RSV",
      "control": "Healthy",
      "paired": false,
      "total_family": "PBMC shared induction"
    },
    {
      "key": "PBMC_NK_cell_COVID_Healthy",
      "source": "Infant_PBMC",
      "cell": "NK_cell",
      "case": "COVID",
      "control": "Healthy",
      "paired": false,
      "total_family": "PBMC shared induction"
    },
    {
      "key": "PBMC_Monocyte_RSV_COVID",
      "source": "Infant_PBMC",
      "cell": "Monocyte",
      "case": "RSV",
      "control": "COVID",
      "paired": false,
      "total_family": "Direct virus total"
    },
    {
      "key": "PBMC_Monocyte_RSV_Healthy",
      "source": "Infant_PBMC",
      "cell": "Monocyte",
      "case": "RSV",
      "control": "Healthy",
      "paired": false,
      "total_family": "PBMC shared induction"
    },
    {
      "key": "PBMC_Monocyte_COVID_Healthy",
      "source": "Infant_PBMC",
      "cell": "Monocyte",
      "case": "COVID",
      "control": "Healthy",
      "paired": false,
      "total_family": "PBMC shared induction"
    },
    {
      "key": "DC_RSV_Flu",
      "source": "CD1c_DC",
      "cell": "Dendritic_cell",
      "case": "RSV",
      "control": "Flu",
      "paired": true,
      "total_family": "Direct virus total"
    },
    {
      "key": "DC_RSV_Untreated",
      "source": "CD1c_DC",
      "cell": "Dendritic_cell",
      "case": "RSV",
      "control": "Untreated",
      "paired": true,
      "total_family": "DC shared induction"
    },
    {
      "key": "DC_Flu_Untreated",
      "source": "CD1c_DC",
      "cell": "Dendritic_cell",
      "case": "Flu",
      "control": "Untreated",
      "paired": true,
      "total_family": "DC shared induction"
    },
    {
      "key": "DC_RSV_HK",
      "source": "CD1c_DC",
      "cell": "Dendritic_cell",
      "case": "RSV",
      "control": "RSV_HK",
      "paired": true,
      "total_family": "Heat-killed control"
    },
    {
      "key": "UK_RSV_Healthy",
      "source": "GSE42026",
      "cell": "Whole blood",
      "case": "RSV",
      "control": "Healthy",
      "paired": false,
      "total_family": "Independent replication"
    },
    {
      "key": "UK_Influenza_Healthy",
      "source": "GSE42026",
      "cell": "Whole blood",
      "case": "Influenza",
      "control": "Healthy",
      "paired": false,
      "total_family": "Independent replication"
    },
    {
      "key": "UK_RSV_Influenza",
      "source": "GSE42026",
      "cell": "Whole blood",
      "case": "RSV",
      "control": "Influenza",
      "paired": false,
      "total_family": "Independent replication"
    }
  ],
  "primary_clinical": "GSE38900 Dallas GPL6884 only:91 acuteRSV,16influenza,30rhinovirus,27healthy; Finland/Columbus not mixed into direct contrasts;21follow-ups excluded",
  "independent_replication": "GSE42026 UK whole blood, independent recruitment institution and years; use exact deposited group labels; no forced pooling with Dallas; GSE34205 not needed as independent validation because age/batch and potential study-network overlap require separate resolution",
  "PBMC": "Exact68-sample native GSM/sample identity reconciled to public GEO titles; acute untreated COVID=12moderate+5severe;19RSV;17healthy. Exclude10convalescent,4steroid-treated,1Other. Keep descriptor RNA scope; author-intent subset sensitivity explicitly retained.",
  "DC": "Primary canonical Dendritic_cell,3donors; within-donor and same4/8/18h subtraction, equal average times per donor; common complete3-time pairs primary. Donors are n, not9donor-time strata. Monocyte supplementary if eligible; candidate basophil not used.",
  "scoring": {
    "arrays": "Deposited normalized expression; log2(max(x,0)+1)if99th percentile>100, median over unambiguous probes per gene; no outcome-based probe selection",
    "single_cell": "Reuse Result4 mean log1p(10000*native_count/total_host_counts) and exact profile membership; do not recompute cell annotation or alter raw resources",
    "reference": "One shared within-study gene mean/SD across primary groups, equal total weight per biological unit; canonical eligible profiles>=30cells. PBMC scaling now includes acute untreatedCOVID together with HC/RSV, a deliberate cross-virus reference distinct from Result4. No separately fitted virus scales.",
    "eligibility": "SD>1e-8;total>=70%388,>=50%each arm;subsets>=5and>=50%nominal. Missing features never zero. Same feature set/reference for all contrasts within a source.",
    "contributions": "Signed means;up/down member-count fractions add exactly to total. PositiveRTK/microtubule means movement in original down-defined direction, not pathway activation."
  },
  "inference": {
    "primary": "Welch participant contrasts with95%tCI; paired donor t test on time-balanced donor deltas with95%tCI; two-sided",
    "multiplicity": "Total direct-virus family BH7 across2Dallas+4PBMC+1DC contrasts. Branch differences separateBH49,IFN-list componentsBH14,up/downcontributionsBH14. Clinical shared-inductionBH3,PBMCsharedBH8,DCsharedBH2; independent replication totalBH3 and all7branchesx3contrasts BH21. Unavailable planned hypotheses retainedP=1 in family.",
    "resampling": "19999studentized participant-label permutations(seed20261113)for primary direct total; exact sign flips for3donor DC; small-n exact minimumP=.25 is reported alongside model inference",
    "gene_level": "All388 frozen hypotheses retained in BH776 family for2Dallasdirectvirus contrasts; unmeasuredP=1; no significance-in-one-group specificity rule. Lock entire discovery directional gene findings for UKRSVvsflu test before computing UKgene effects; validationBH388 retains full frozen family. PBMC/DC genes descriptive context only unless separate declared family.",
    "sensitivities": "Age/sexHC3 within clinical group-pairs where individual data exist;common-age support; signed transcriptome-rank score without gene variance scaling; common-measured core;cell thresholds15/50; author-intent PBMC subset; four-lineage composition standardization;leave-one-participant/donor-out and gene-deletion leverage; detection-supported/PIGR check. Complete families retained."
  },
  "composition": "Observed versus fixed equal-healthy-participant four-lineage PBMC composition,restrictedB/T/NK/Monocyte;stratified participant bootstrap2000percentileCI,not cell bootstrap and not whole-blood mediation",
  "interpretation": "No equivalence from nonsignificance, no IFN-independent term, no direct degranulation activity claim, no cross-study virus effect ranking, no claiming universal virus or RSV specificity from limited comparators",
  "input_metadata_summary": [
    {
      "dataset": "GSE38900_GPL10558",
      "site": "Columbus",
      "condition": "Healthy",
      "primary": false,
      "samples": 8
    },
    {
      "dataset": "GSE38900_GPL10558",
      "site": "Columbus",
      "condition": "RSV",
      "primary": false,
      "samples": 28
    },
    {
      "dataset": "GSE38900_GPL6884",
      "site": "Dallas",
      "condition": "Healthy",
      "primary": true,
      "samples": 27
    },
    {
      "dataset": "GSE38900_GPL6884",
      "site": "Dallas",
      "condition": "Influenza",
      "primary": true,
      "samples": 16
    },
    {
      "dataset": "GSE38900_GPL6884",
      "site": "Dallas",
      "condition": "RSV",
      "primary": true,
      "samples": 91
    },
    {
      "dataset": "GSE38900_GPL6884",
      "site": "Dallas",
      "condition": "Recovery",
      "primary": false,
      "samples": 21
    },
    {
      "dataset": "GSE38900_GPL6884",
      "site": "Dallas",
      "condition": "Rhinovirus",
      "primary": true,
      "samples": 30
    },
    {
      "dataset": "GSE38900_GPL6884",
      "site": "Finland",
      "condition": "Healthy",
      "primary": false,
      "samples": 4
    },
    {
      "dataset": "GSE38900_GPL6884",
      "site": "Finland",
      "condition": "RSV",
      "primary": false,
      "samples": 16
    },
    {
      "dataset": "GSE42026",
      "site": "UK",
      "condition": "Bacterial",
      "primary": false,
      "samples": 18
    },
    {
      "dataset": "GSE42026",
      "site": "UK",
      "condition": "Healthy",
      "primary": true,
      "samples": 33
    },
    {
      "dataset": "GSE42026",
      "site": "UK",
      "condition": "Influenza",
      "primary": true,
      "samples": 19
    },
    {
      "dataset": "GSE42026",
      "site": "UK",
      "condition": "RSV",
      "primary": true,
      "samples": 22
    }
  ],
  "inputs": [
    {
      "path": "$PROJECT_ROOT/data/raw/GSE38900/GSE38900-GPL6884_series_matrix.txt.gz",
      "sha256": "0ad9806c8f885f42f2fd7d6f0229d73ccb4b5d54b929379b8607cdd9d33fec50"
    },
    {
      "path": "$PROJECT_ROOT/data/raw/GSE38900/GSE38900-GPL10558_series_matrix.txt.gz",
      "sha256": "290e6a7b9d49b2085432df61ab01d0ef5a07f3d21196a1dfdde9fd7e69a91c98"
    },
    {
      "path": "$CELL_RESOURCE/CRRM_revision_work/Result5/data/GSE42026_series_matrix.txt.gz",
      "sha256": "9a6674a066fbb517ae0d5ec18c67093a8b798120fe9fc78c444eb6cf254fa268"
    }
  ],
  "frozen_sha256": "a6d45a6a0fe5818f4215474fdf6fac7caa5207ab3182484027d885b10764652f"
}
~~~~~~~~

### analysis/Result5_analysis/parameters/common_measured_ensembl.txt

<!-- source-file {"path":"results/05_cross_virus/analysis/Result5_analysis/parameters/common_measured_ensembl.txt","bytes":5840,"sha256":"753d9b1179cdb84a43347f2ae5269b1619fe014e9d977decfee3dd0dd362fa6c"} -->
~~~~~~~~text
ENSG00000001461
ENSG00000001561
ENSG00000002549
ENSG00000003402
ENSG00000005882
ENSG00000008516
ENSG00000011028
ENSG00000011422
ENSG00000013374
ENSG00000015475
ENSG00000021300
ENSG00000023445
ENSG00000024422
ENSG00000024526
ENSG00000025039
ENSG00000026103
ENSG00000026751
ENSG00000027869
ENSG00000028137
ENSG00000028277
ENSG00000030582
ENSG00000033100
ENSG00000039139
ENSG00000042493
ENSG00000042832
ENSG00000043462
ENSG00000047457
ENSG00000049246
ENSG00000049249
ENSG00000050730
ENSG00000053254
ENSG00000055118
ENSG00000055332
ENSG00000059378
ENSG00000060491
ENSG00000064012
ENSG00000065675
ENSG00000068078
ENSG00000068079
ENSG00000070190
ENSG00000073711
ENSG00000075426
ENSG00000077150
ENSG00000077238
ENSG00000078596
ENSG00000082074
ENSG00000083457
ENSG00000084110
ENSG00000086544
ENSG00000087074
ENSG00000089692
ENSG00000090339
ENSG00000091428
ENSG00000092036
ENSG00000092068
ENSG00000092964
ENSG00000096968
ENSG00000099998
ENSG00000100902
ENSG00000101017
ENSG00000101187
ENSG00000101347
ENSG00000101417
ENSG00000101670
ENSG00000102531
ENSG00000102879
ENSG00000102921
ENSG00000102962
ENSG00000103313
ENSG00000104312
ENSG00000104332
ENSG00000104368
ENSG00000104856
ENSG00000105516
ENSG00000105559
ENSG00000105699
ENSG00000105825
ENSG00000105835
ENSG00000105939
ENSG00000105963
ENSG00000106366
ENSG00000106537
ENSG00000106785
ENSG00000107201
ENSG00000107338
ENSG00000107968
ENSG00000108551
ENSG00000108679
ENSG00000108771
ENSG00000108984
ENSG00000109819
ENSG00000110324
ENSG00000110446
ENSG00000110693
ENSG00000110719
ENSG00000111087
ENSG00000111331
ENSG00000111335
ENSG00000111641
ENSG00000111799
ENSG00000112773
ENSG00000113070
ENSG00000113161
ENSG00000114127
ENSG00000115009
ENSG00000115257
ENSG00000115267
ENSG00000115290
ENSG00000115415
ENSG00000116514
ENSG00000117009
ENSG00000117602
ENSG00000118503
ENSG00000118596
ENSG00000119711
ENSG00000119927
ENSG00000120217
ENSG00000120693
ENSG00000121060
ENSG00000121653
ENSG00000121691
ENSG00000121988
ENSG00000122643
ENSG00000122861
ENSG00000123096
ENSG00000123609
ENSG00000123610
ENSG00000123685
ENSG00000124098
ENSG00000124145
ENSG00000124201
ENSG00000124226
ENSG00000124256
ENSG00000125347
ENSG00000125434
ENSG00000125534
ENSG00000125657
ENSG00000125730
ENSG00000125844
ENSG00000126351
ENSG00000126353
ENSG00000126561
ENSG00000127666
ENSG00000128016
ENSG00000128309
ENSG00000129667
ENSG00000130005
ENSG00000130164
ENSG00000130202
ENSG00000130303
ENSG00000130589
ENSG00000130775
ENSG00000130813
ENSG00000131016
ENSG00000131203
ENSG00000131979
ENSG00000132613
ENSG00000133106
ENSG00000134070
ENSG00000134107
ENSG00000134321
ENSG00000134326
ENSG00000134470
ENSG00000134627
ENSG00000134779
ENSG00000135077
ENSG00000135114
ENSG00000135148
ENSG00000135604
ENSG00000135750
ENSG00000136052
ENSG00000136244
ENSG00000136286
ENSG00000137103
ENSG00000137193
ENSG00000137200
ENSG00000137462
ENSG00000137575
ENSG00000137628
ENSG00000137880
ENSG00000137965
ENSG00000138134
ENSG00000138166
ENSG00000138193
ENSG00000138496
ENSG00000138696
ENSG00000138759
ENSG00000139083
ENSG00000139192
ENSG00000139278
ENSG00000139289
ENSG00000139572
ENSG00000139835
ENSG00000140464
ENSG00000140853
ENSG00000140968
ENSG00000141314
ENSG00000141506
ENSG00000141526
ENSG00000141664
ENSG00000142102
ENSG00000142227
ENSG00000142347
ENSG00000142634
ENSG00000142961
ENSG00000143127
ENSG00000143217
ENSG00000143390
ENSG00000143507
ENSG00000143570
ENSG00000143891
ENSG00000144655
ENSG00000144802
ENSG00000145287
ENSG00000145391
ENSG00000145779
ENSG00000145850
ENSG00000146085
ENSG00000146232
ENSG00000146859
ENSG00000146872
ENSG00000147168
ENSG00000147852
ENSG00000148339
ENSG00000148346
ENSG00000149131
ENSG00000149418
ENSG00000150593
ENSG00000151014
ENSG00000151458
ENSG00000151623
ENSG00000151651
ENSG00000151689
ENSG00000151881
ENSG00000152409
ENSG00000152527
ENSG00000152556
ENSG00000152766
ENSG00000152782
ENSG00000153885
ENSG00000153936
ENSG00000153975
ENSG00000154330
ENSG00000154451
ENSG00000154917
ENSG00000155287
ENSG00000155363
ENSG00000155629
ENSG00000156011
ENSG00000157470
ENSG00000158470
ENSG00000158859
ENSG00000159200
ENSG00000159256
ENSG00000159399
ENSG00000159713
ENSG00000160013
ENSG00000160710
ENSG00000160883
ENSG00000160888
ENSG00000161921
ENSG00000162437
ENSG00000162676
ENSG00000162772
ENSG00000162777
ENSG00000162924
ENSG00000163131
ENSG00000163545
ENSG00000163568
ENSG00000163840
ENSG00000163874
ENSG00000164078
ENSG00000164136
ENSG00000164161
ENSG00000164342
ENSG00000164430
ENSG00000164877
ENSG00000165164
ENSG00000165169
ENSG00000165806
ENSG00000165821
ENSG00000166016
ENSG00000166689
ENSG00000167207
ENSG00000167291
ENSG00000167363
ENSG00000167601
ENSG00000167604
ENSG00000167644
ENSG00000168062
ENSG00000168268
ENSG00000168297
ENSG00000168404
ENSG00000168610
ENSG00000168758
ENSG00000168811
ENSG00000168874
ENSG00000168884
ENSG00000169245
ENSG00000169750
ENSG00000169871
ENSG00000170581
ENSG00000170962
ENSG00000171016
ENSG00000171223
ENSG00000171236
ENSG00000171621
ENSG00000171631
ENSG00000171703
ENSG00000171855
ENSG00000172345
ENSG00000172602
ENSG00000172915
ENSG00000172936
ENSG00000173193
ENSG00000173334
ENSG00000173786
ENSG00000173821
ENSG00000173846
ENSG00000173926
ENSG00000174125
ENSG00000174564
ENSG00000174721
ENSG00000175592
ENSG00000176170
ENSG00000176894
ENSG00000177409
ENSG00000178381
ENSG00000178685
ENSG00000178719
ENSG00000179630
ENSG00000179862
ENSG00000180353
ENSG00000180628
ENSG00000180694
ENSG00000181754
ENSG00000182179
ENSG00000182263
ENSG00000182670
ENSG00000183578
ENSG00000183735
ENSG00000183785
ENSG00000184232
ENSG00000184557
ENSG00000185015
ENSG00000185022
ENSG00000185338
ENSG00000185722
ENSG00000185909
ENSG00000186815
ENSG00000187240
ENSG00000187608
ENSG00000196141
ENSG00000196684
ENSG00000196776
ENSG00000196843
ENSG00000197019
ENSG00000198604
ENSG00000198959
ENSG00000204103
ENSG00000206190
ENSG00000221869
ENSG00000241839
ENSG00000254087
ENSG00000263528
~~~~~~~~

### analysis/Result5_analysis/parameters/declaration_receipt.json

<!-- source-file {"path":"results/05_cross_virus/analysis/Result5_analysis/parameters/declaration_receipt.json","bytes":207,"sha256":"9341d5cb67841e2869301e1877db3e6c50d4bf8c7e4659a218d928b488b44572"} -->
~~~~~~~~json
{
  "status": "FROZEN",
  "declared_at": "2026-11-13T06:58:10.470290+00:00",
  "plan_sha256": "e6f33b76797e074b53c625398a760183c3e129a39cf2a3d479bc84821eb0f678",
  "new_cross_virus_scores_computed": false
}
~~~~~~~~

### analysis/Result5_analysis/parameters/gene_replication_lock.json

<!-- source-file {"path":"results/05_cross_virus/analysis/Result5_analysis/parameters/gene_replication_lock.json","bytes":347,"sha256":"be2ff168830d9b6c7d35fbd487d892382f80f0a0f71b186b77203c1a1882ab73"} -->
~~~~~~~~json
{
  "locked_at": "2026-12-08T09:27:07.123914+00:00",
  "discovery_family": 904,
  "replication_family": 452,
  "discovery_findings": 124,
  "sha256": "a22aff84e96067f87befe8a2a4d30c5d10c271c262ab49064b90323bacf110ff",
  "UK_gene_contrasts_computed": false,
  "scope": "Freeze full discovery findings, not selected examples; no new CRRM members"
}
~~~~~~~~

### analysis/Result5_analysis/parameters/locked_RSV_influenza_gene_findings.csv

<!-- source-file {"path":"results/05_cross_virus/analysis/Result5_analysis/parameters/locked_RSV_influenza_gene_findings.csv","bytes":7867,"sha256":"a22aff84e96067f87befe8a2a4d30c5d10c271c262ab49064b90323bacf110ff"} -->
~~~~~~~~csv
human_ensembl,display_symbol,aligned_gene_effect,adjusted_P
ENSG00000001461,NIPAL3,1.3980716500734536,0.0012249235548690985
ENSG00000003402,CFLAR,-1.4918458989566947,0.0027735819155741727
ENSG00000021300,PLEKHB1,0.7557499194744557,0.0317108399160029
ENSG00000023445,BIRC3,-1.3211671629594295,8.925879745549652e-07
ENSG00000024526,DEPDC1,-0.5460833280922763,0.006461322796387405
ENSG00000028277,POU2F2,-1.4712939790165174,2.01229317959611e-05
ENSG00000030582,GRN,-0.8810414067472851,0.039300120552657594
ENSG00000033100,CHPF2,-1.4011872629849997,4.566911660219262e-09
ENSG00000043462,LCP2,-1.4456454097755995,0.00031908447159145157
ENSG00000053254,FOXN3,-0.16625199777344316,0.0462752019171456
ENSG00000055332,EIF2AK2,-1.6334475229503158,0.0005335468559560291
ENSG00000059378,PARP12,-1.4191205850059003,0.00786465710389188
ENSG00000060491,OGFR,-1.0711237851238082,0.002238211316445171
ENSG00000064012,CASP8,-1.505036521035985,2.8775481093161753e-05
ENSG00000068078,FGFR3,1.0044459538600696,0.014655802604710727
ENSG00000068079,IFI35,-1.0169915104474085,0.039429972648143616
ENSG00000070190,DAPP1,-0.9953363613694594,0.021780694912736313
ENSG00000073711,PPP2R3A,0.4413895365469954,0.026880555048611726
ENSG00000100902,PSMA6,0.5421859519386407,0.005052422809878611
ENSG00000101417,PXMP4,1.1521277773521401,0.0076091786445439645
ENSG00000102879,CORO1A,-0.41722572302620403,0.04607004550613289
ENSG00000102921,N4BP1,-1.362418695788325,1.2756007713240433e-05
ENSG00000105939,ZC3HAV1,-1.1610866825262285,0.006319915893935381
ENSG00000106785,TRIM14,-2.0350293157686234,1.2645599813351283e-06
ENSG00000108679,LGALS3BP,-1.4913750634280067,0.0018035914510018667
ENSG00000108771,DHX58,-1.457690305362717,0.013942039713704137
ENSG00000110719,TCIRG1,-1.3993627799479058,0.014589290239682093
ENSG00000111331,OAS3,-1.4122882902015101,0.0317108399160029
ENSG00000111335,OAS2,-1.3931243334035965,0.005052422809878611
ENSG00000111641,NOP2,-1.0991338473528887,0.0001296860051139716
ENSG00000112773,TENT5A,-1.564052709669861,0.007054472999322956
ENSG00000113070,HBEGF,-0.7879546851577119,0.0385428048707344
ENSG00000115009,CCL20,-1.4358617216524285,0.027443678694901115
ENSG00000115257,PCSK4,1.3503115208406917,0.042477095487779684
ENSG00000115267,IFIH1,-0.9581397934881559,0.04477749344426335
ENSG00000115415,STAT1,-1.0035341525350585,0.006596757809371029
ENSG00000118503,TNFAIP3,-1.1508945780980828,0.0213696458266108
ENSG00000118596,SLC16A7,1.1969217534390868,0.0017133007762732465
ENSG00000120693,SMAD9,1.065493954393536,0.0032621455928892474
ENSG00000121060,TRIM25,-1.536515111530358,0.006314142049753723
ENSG00000121691,CAT,-0.8307282965676998,2.01229317959611e-05
ENSG00000122643,NT5C3A,-1.0324824437373485,0.03711854169486443
ENSG00000124098,FAM210B,-0.8401855096505257,0.00022586621821020543
ENSG00000124201,ZNFX1,-1.5052089971682,0.004962044606353548
ENSG00000124256,ZBP1,-1.2733594420681549,0.03541055737910748
ENSG00000125434,SLC25A35,1.6224717997870561,0.0011551744773618926
ENSG00000125844,RRBP1,-1.2881249797423624,0.0017993836126622728
ENSG00000126351,THRA,0.9111758861419179,0.0060979741044773755
ENSG00000127666,TICAM1,-0.954658363091139,0.0017133007762732465
ENSG00000128016,ZFP36,-1.0221345213998982,0.04771601383436307
ENSG00000129667,RHBDF2,-1.1707705204877323,0.007054472999322956
ENSG00000130589,HELZ2,-1.5671951423988517,0.004117376139296406
ENSG00000130813,SHFL,-1.22040978530496,0.02631999503901344
ENSG00000133106,EPSTI1,-0.7664735271644719,0.03667207328211387
ENSG00000134070,IRAK2,-1.0735670852430703,0.02915492907718706
ENSG00000134326,CMPK2,-1.3207680726785875,0.027770780779767967
ENSG00000134779,TPGS2,-0.7528980476341895,0.001844720043323191
ENSG00000135148,TRAFD1,-0.9687312505843277,0.04418082149375128
ENSG00000136286,MYO1G,-0.7552723045625234,0.0385428048707344
ENSG00000137193,PIM1,0.5262985783141876,0.03409856046388973
ENSG00000137200,CMTR1,-1.814197505381192,0.0004054799376415955
ENSG00000137462,TLR2,-1.275977711193406,0.04796328081563967
ENSG00000137628,DDX60,-1.0995980221831947,0.027443678694901115
ENSG00000137880,GCHFR,-0.9441237088470453,1.9964563772460024e-06
ENSG00000137965,IFI44,-0.9908087946962587,0.006461322796387405
ENSG00000138166,DUSP5,-0.7183796887102155,0.042537613359380666
ENSG00000138496,PARP9,-0.9295501993516995,0.04809937537069762
ENSG00000139192,TAPBPL,-0.7271496742009316,0.010810452579799412
ENSG00000139278,GLIPR1,0.6673884859143882,0.04607004550613289
ENSG00000140853,NLRC5,-1.8506924426657774,4.787265257361261e-05
ENSG00000141506,PIK3R5,-1.55406101757326,9.147663943124091e-05
ENSG00000141664,ZCCHC2,-1.3432777363155184,0.042537613359380666
ENSG00000142102,PGGHG,-0.8343845305131029,0.0385428048707344
ENSG00000143127,ITGA10,1.4543007812932247,0.009828960264305624
ENSG00000143390,RFX5,-1.3368539316531751,0.00015882527357971213
ENSG00000144655,CSRNP1,-1.2251086784370737,0.04771601383436307
ENSG00000144802,NFKBIZ,-1.3000782006873302,0.006314142049753723
ENSG00000145850,TIMD4,0.6509186311478803,0.002163134611129028
ENSG00000146085,MMUT,0.6243144876523808,0.009621694607593942
ENSG00000146872,TLK2,-1.2487267548713739,0.016513712608056588
ENSG00000147852,VLDLR,-0.43523915055520845,0.004184319619607609
ENSG00000148339,SLC25A25,-1.0368732121049862,0.014589290239682093
ENSG00000148346,LCN2,0.4417926535801594,0.04122432656861455
ENSG00000150593,PDCD4,0.6453781760989814,0.009964867132180939
ENSG00000151458,ANKRD50,-0.7283102418134152,0.0014639525380569815
ENSG00000151881,TMEM267,1.237373838473236,7.392206778878556e-07
ENSG00000152409,JMY,1.6430859072622699,0.0003686281365147374
ENSG00000152782,PANK1,0.31881480974894266,0.001844720043323191
ENSG00000153936,HS2ST1,-0.5123093295410039,0.03541055737910748
ENSG00000154330,PGM5,-0.5156155704681407,0.021780694912736313
ENSG00000155287,SLC25A28,-1.0774232746921908,0.025811823166619542
ENSG00000155363,MOV10,-1.4113661143996539,0.012073385047559917
ENSG00000157470,FAM81A,-0.3541228092539335,0.03228241660439581
ENSG00000158315,RHBDL2,-1.41905236526978,1.2756007713240433e-05
ENSG00000160710,ADAR,-1.3188517672090139,0.004875793948885629
ENSG00000162777,DENND2D,-0.9220131464332291,0.008819388813201068
ENSG00000162924,REL,-0.6185861022506716,0.012526569078404933
ENSG00000163545,NUAK2,-0.9731153393919683,0.025115536814078115
ENSG00000163874,ZC3H12A,-1.1764734752280024,0.02915492907718706
ENSG00000164430,CGAS,-0.9026196662015682,0.02221013437466652
ENSG00000167604,NFKBID,-1.2357788884975374,0.0058640902693781
ENSG00000168404,MLKL,-1.260390656993813,0.015929408520231968
ENSG00000168610,STAT3,-1.1458900379053827,0.007795578898026584
ENSG00000169750,RAC3,-0.330446090758542,0.002560620919190346
ENSG00000169871,TRIM56,-2.1904453176969234,2.52811875784766e-05
ENSG00000170581,STAT2,-1.2018286641654317,0.006069945370588318
ENSG00000173193,PARP14,-1.5214122019224687,0.0036982281160053117
ENSG00000173821,RNF213,-1.8657736576284454,0.0012806149106187362
ENSG00000174721,FGFBP3,-0.48288547454526765,0.0005060728522105064
ENSG00000177409,SAMD9L,-1.4895079844821963,0.007054472999322956
ENSG00000178685,PARP10,-1.7490600870417867,0.0041806533474624714
ENSG00000182179,UBA7,-1.6780520195829198,2.8775481093161753e-05
ENSG00000182670,TTC3,0.9816943442257705,0.0005201113698321303
ENSG00000184988,TMEM106A,-0.9952564780096631,0.00354506581194846
ENSG00000185722,ANKFY1,-1.5819684888782306,0.0012249235548690985
ENSG00000186815,TPCN1,1.4344370350719304,0.005052422809878611
ENSG00000187608,ISG15,-0.9709884813796088,0.0482004373269851
ENSG00000196141,SPATS2L,-1.1853104450443042,0.0470741070532199
ENSG00000196684,HSH2D,-1.7483880643604552,0.004465666283119245
ENSG00000198604,BAZ1A,-1.0959964257702741,0.014731206247153397
ENSG00000198959,TGM2,0.7548564848194084,3.814549383421084e-05
ENSG00000213088,ACKR1,0.58375927026755,0.01702344749848077
ENSG00000254087,LYN,-0.892431503382805,0.0462752019171456
ENSG00000263528,IKBKE,-1.1802491789051024,0.00296544153311213
~~~~~~~~

### analysis/Result5_analysis/scripts/02_score_and_compare.py

<!-- source-file {"path":"results/05_cross_virus/analysis/Result5_analysis/scripts/02_score_and_compare.py","bytes":23055,"sha256":"9513cae9a8c4986c111e99892f883c59d66ea2d91b1bbc09240e616b7ba7a6c4"} -->
~~~~~~~~python
from pathlib import Path
from datetime import datetime,timezone
from itertools import product
import json,hashlib,math
import numpy as np,pandas as pd
from scipy import stats

OUT=Path(__file__).resolve().parents[1];R4=(OUT.parent/'Result4') if (OUT.parent/'Result4').exists() else (OUT.parent/'Result4_analysis');RESOURCE=OUT.parents[1]
plan=json.loads((OUT/'parameters/analysis_plan_v1.json').read_text());receipt=json.loads((OUT/'parameters/declaration_receipt.json').read_text())
assert hashlib.sha256((OUT/'parameters/analysis_plan_v1.json').read_bytes()).hexdigest()==receipt['plan_sha256']
core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv');sets=json.loads((OUT/'parameters/score_gene_sets.json').read_text());branches=pd.read_csv(OUT/'parameters/frozen_functional_branches.csv').branch.drop_duplicates().tolist()
sign=np.where(core.frozen_direction.eq('up'),1.,-1.);genes=core.human_ensembl.to_numpy();rng=np.random.default_rng(20261113)
targets=['CRRM388','Up contribution','Down contribution','IFN-list overlap','Outside IFN lists']+branches
def dump(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+'\n')
def bh(p,n=None):
    p=np.array(p,float);valid=np.isfinite(p);n=n or len(p);pp=np.where(valid,p,1.);order=np.argsort(pp);v=np.minimum.accumulate((pp[order]*n/np.arange(1,len(p)+1))[::-1])[::-1];out=np.empty(len(p));out[order]=np.minimum(v,1);out[~valid]=np.nan;return out
def infer(a,b=None,paired=False):
    a=np.asarray(a,float);b=np.asarray(b,float) if b is not None else None
    if paired:
        d=a-b if b is not None else a;d=d[np.isfinite(d)];n=len(d)
        if n<3:return dict(estimate=np.nan,lower=np.nan,upper=np.nan,P=np.nan,df=n-1)
        eff=d.mean();se=stats.sem(d);df=n-1
    else:
        a=a[np.isfinite(a)];b=b[np.isfinite(b)];n,m=len(a),len(b)
        if min(n,m)<3:return dict(estimate=np.nan,lower=np.nan,upper=np.nan,P=np.nan,df=np.nan)
        va=a.var(ddof=1)/n;vb=b.var(ddof=1)/m;se=np.sqrt(va+vb);df=(va+vb)**2/(va*va/(n-1)+vb*vb/(m-1)) if va+vb>1e-30 else n+m-2;eff=a.mean()-b.mean()
    p=2*stats.t.sf(abs(eff)/se,df) if se>1e-15 else float(abs(eff)<1e-12);q=stats.t.ppf(.975,df)
    return dict(estimate=float(eff),lower=float(eff-q*se),upper=float(eff+q*se),P=float(p),df=float(df))
def hc3(y,group,age,sex):
    X=np.column_stack([np.ones(len(y)),group,np.log1p(age),np.asarray(sex)=='M']).astype(float);y=np.asarray(y,float)
    if not np.isfinite(X).all() or np.linalg.matrix_rank(X)<4:return dict(estimate=np.nan,lower=np.nan,upper=np.nan,P=np.nan,df=np.nan)
    inv=np.linalg.inv(X.T@X);coef=inv@X.T@y;res=y-X@coef;h=np.sum((X@inv)*X,axis=1);w=res**2/(1-h)**2;cov=inv@(X.T@(w[:,None]*X))@inv;se=np.sqrt(cov[1,1]);df=len(y)-4;q=stats.t.ppf(.975,df)
    return dict(estimate=float(coef[1]),lower=float(coef[1]-q*se),upper=float(coef[1]+q*se),P=float(2*stats.t.sf(abs(coef[1]/se),df)),df=df)
def permutations(a,b=None,paired=False):
    if paired:
        d=np.asarray(a)-np.asarray(b);n=len(d);s=np.array(list(product([-1,1],repeat=n)));null=s@d/n;return float(np.mean(np.abs(null)>=abs(d.mean())-1e-12))
    a=np.asarray(a);b=np.asarray(b);y=np.r_[a,b];n=len(a);N=len(y);idx=np.argsort(np.random.default_rng(20261113).random((19999,N)),axis=1)[:,:n];sa=y[idx].sum(1);sq=(y[idx]**2).sum(1);ma=sa/n;mb=(y.sum()-sa)/(N-n);va=(sq-n*ma**2)/(n-1);vb=((y*y).sum()-sq-(N-n)*mb**2)/(N-n-1);null=(ma-mb)/np.sqrt(np.maximum(va/n+vb/(N-n),1e-20));obs=(a.mean()-b.mean())/np.sqrt(a.var(ddof=1)/n+b.var(ddof=1)/len(b));return float((1+np.sum(abs(null)>=abs(obs)-1e-10))/20000)

data={};coverage=[];references=[]
def scores_from_signed(m,signed,variable,method='Primary signed gene z'):
    gp=m.copy();up=variable&(sign>0);down=variable&(sign<0);total=variable.sum()
    for target,gs in sets.items():
        mask=variable&np.isin(genes,gs);eligible=int(mask.sum())>=max(5,math.ceil(.5*len(gs)))
        if target=='CRRM388':
            eligible=total>=math.ceil(.7*len(core)) and up.sum()>=.5*sum(sign>0) and down.sum()>=.5*sum(sign<0)
            if method=='Common detection-supported genes':eligible=up.sum()>=5 and down.sum()>=5
        gp[target]=np.mean(signed[:,mask],axis=1) if eligible else np.nan
        coverage.append(dict(source=m.source_label.iloc[0],method=method,score=target,nominal=len(gs),scored=int(mask.sum()),eligible=eligible))
    gp['Up contribution']=np.mean(signed[:,up],axis=1)*up.sum()/total;gp['Down contribution']=np.mean(signed[:,down],axis=1)*down.sum()/total
    ok=gp.CRRM388.notna();assert np.allclose(gp.loc[ok,'CRRM388'],gp.loc[ok,'Up contribution']+gp.loc[ok,'Down contribution'],atol=1e-12)
    return gp

for source in ['GSE38900_GPL6884','GSE42026']:
    x=pd.read_csv(OUT/'data'/f'{source}_log_expression.csv.gz',index_col=0);m=pd.read_csv(OUT/'data'/f'{source}_sample_metadata.csv');assert x.columns.tolist()==m.geo_accession.tolist()
    full=x.to_numpy().T;ids=x.index.to_numpy();lookup={g:i for i,g in enumerate(ids)};measured=np.isin(genes,ids);xx=np.full((len(m),len(core)),np.nan);xx[:,measured]=full[:,[lookup[g] for g in genes[measured]]]
    mu=np.nanmean(xx,axis=0);sd=np.nanstd(xx,axis=0,ddof=1);variable=measured&np.isfinite(sd)&(sd>1e-8);signed=np.full_like(xx,np.nan);signed[:,variable]=(xx[:,variable]-mu[variable])/sd[variable]*sign[variable]
    m['source_label']=source;m['analysis_group']=m.condition;m['analysis_unit']=source+'::'+m.participant;m['analysis_celltype']='Whole blood';m['time']='acute';m['cells']=np.nan;m['view']='canonical';m['unit_resolved']=True;m['profile_id']=np.arange(len(m))
    gp=scores_from_signed(m,signed,variable);rank=(stats.rankdata(full,axis=1)-1)/(full.shape[1]-1)-.5;rr=np.full_like(xx,np.nan);rr[:,measured]=rank[:,[lookup[g] for g in genes[measured]]]*sign[measured];rankgp=scores_from_signed(m,rr,measured,'Signed transcriptome rank')
    data[source]=dict(meta=m,scores=gp,signed=signed,variable=variable,rank=rankgp,measured=measured,expression=xx,rankgene=rr)
    for j,g in enumerate(genes):references.append(dict(source=source,human_ensembl=g,mean=mu[j],SD=sd[j],measured=measured[j],variable=variable[j]))

profilemeta=pd.read_csv(OUT/'data/profile_metadata.csv')
for source in ['Infant_PBMC','CD1c_DC']:
    with np.load(R4/'data'/f'native_profiles_{source}.npz',allow_pickle=False) as z:
        m=profilemeta.set_index('profile_id').loc[z['profile_ids']].reset_index();xx=z['mean_log_expression'];measured=z['common_measured'];detection=z['expressing_cells']/z['cells'][:,None]
    eligible=m.view.eq('canonical')&m.unit_resolved&m.cells.ge(30)
    if source=='Infant_PBMC':eligible&=m.analysis_group.isin(['Healthy','RSV','COVID'])
    else:eligible&=m.analysis_group.isin(['Untreated','RSV','Flu'])&m.time.isin(['4h','8h','18h'])
    ref=m.loc[eligible];w=1/ref.groupby('analysis_unit').analysis_unit.transform('size').to_numpy();w/=w.sum();x0=np.nan_to_num(xx[eligible],nan=0.);mu=np.sum(x0*w[:,None],axis=0);sd=np.sqrt(np.sum((x0-mu)**2*w[:,None],axis=0));variable=measured&np.isfinite(sd)&(sd>1e-8)
    signed=np.full_like(xx,np.nan);signed[:,variable]=(xx[:,variable]-mu[variable])/sd[variable]*sign[variable];gp=scores_from_signed(m,signed,variable)
    oldrank=pd.read_csv(R4/'results/rank_score_profiles.csv');oldrank=oldrank[oldrank.source_label.eq(source)].set_index('profile_id').loc[m.profile_id];rankgp=m.copy()
    for target in sets:rankgp[target]=oldrank[target].to_numpy()
    nu=int((measured&(sign>0)).sum());nd=int((measured&(sign<0)).sum());rankgp['Up contribution']=rankgp.Up*nu/(nu+nd);rankgp['Down contribution']=rankgp.Down*nd/(nu+nd)
    supported=np.zeros(len(core),bool)
    ctypes=['B_cell','T_cell','NK_cell','Monocyte'] if source=='Infant_PBMC' else ['Dendritic_cell']
    for cell in ctypes:
        use=eligible&m.analysis_celltype.eq(cell);unitdet=[detection[np.array(list(ix))].mean(0) for _,ix in m.loc[use].groupby('analysis_unit').groups.items()]
        if len(unitdet):supported|=(np.array(unitdet)>=.1).sum(0)>=3
    supported&=variable;supportgp=scores_from_signed(m,signed,supported,'Common detection-supported genes')
    data[source]=dict(meta=m,scores=gp,signed=signed,variable=variable,rank=rankgp,measured=measured,expression=xx,supported=supportgp,detection=detection)
    for j,g in enumerate(genes):references.append(dict(source=source,human_ensembl=g,mean=mu[j],SD=sd[j],measured=measured[j],variable=variable[j],detection_supported=supported[j]))

pd.DataFrame(references).to_csv(OUT/'data/gene_reference_parameters.csv',index=False);pd.DataFrame(coverage).to_csv(OUT/'results/measurement_coverage.csv',index=False)
pd.concat([d['scores'] for d in data.values()],ignore_index=True).to_csv(OUT/'results/profile_scores.csv',index=False)

def units(spec,gp=None,min_cells=30,omit=None):
    d=data[spec['source']];g=(d['scores'] if gp is None else gp).copy();keep=g.analysis_celltype.eq(spec['cell'])&g.view.eq('canonical')&g.unit_resolved
    if spec['source'] in ['Infant_PBMC','CD1c_DC']:keep&=g.cells.ge(min_cells)
    if spec['source']=='CD1c_DC':keep&=g.time.isin(['4h','8h','18h'])
    if omit is not None:keep&=g.analysis_unit.ne(omit)
    g=g[keep];numeric=targets if all(t in g for t in targets) else [t for t in targets if t in g]
    a=g[g.analysis_group.eq(spec['case'])];b=g[g.analysis_group.eq(spec['control'])]
    if spec['paired']:
        aa=a.groupby(['analysis_unit','time'])[numeric].mean();bb=b.groupby(['analysis_unit','time'])[numeric].mean();common=aa.index.intersection(bb.index);aa=aa.loc[common];bb=bb.loc[common]
        # Restrict primary DC to donors retaining all three matched times; thresholds remain separate sensitivities.
        good=aa.groupby(level=0).size();good=set(good[good==3].index);aa=aa[aa.index.get_level_values(0).isin(good)];bb=bb[bb.index.get_level_values(0).isin(good)]
        return aa.groupby(level=0).mean(),bb.groupby(level=0).mean(),len(common)
    return a.set_index('analysis_unit')[numeric],b.set_index('analysis_unit')[numeric],0

rows=[];ur=[]
for s in plan['specifications']:
    a,b,nt=units(s)
    for t in targets:
        r=dict(key=s['key'],source=s['source'],cell=s['cell'],comparison=s['case']+' minus '+s['control'],score=t,family=s['total_family'],paired=s['paired'],n_case=len(a),n_control=len(b),matched_strata=nt,**infer(a[t],b[t],s['paired']))
        if t=='CRRM388' and s['total_family']=='Direct virus total':r['resampling_P']=permutations(a[t],b[t],s['paired']) if min(len(a),len(b))>=3 else np.nan
        rows.append(r)
        for group,z in [('case',a),('control',b)]:
            for unit,v in z[t].items():ur.append(dict(key=s['key'],score=t,role=group,analysis_unit=unit,value=v))
effects=pd.DataFrame(rows)
for family in effects.family.unique():
    direct=family=='Direct virus total';ix=effects.family.eq(family)&effects.score.eq('CRRM388');effects.loc[ix,'adjusted_P']=bh(effects.loc[ix,'P']);effects.loc[ix,'correction_family']=family+' total BH'+str(ix.sum())
    if direct:effects.loc[ix,'resampling_adjusted_P']=bh(effects.loc[ix,'resampling_P'])
    for label,tt in [('branches',branches),('IFN components',['IFN-list overlap','Outside IFN lists']),('direction contributions',['Up contribution','Down contribution'])]:
        ix=effects.family.eq(family)&effects.score.isin(tt);effects.loc[ix,'adjusted_P']=bh(effects.loc[ix,'P']);effects.loc[ix,'correction_family']=family+' '+label+' BH'+str(ix.sum())
effects.to_csv(OUT/'results/virus_comparison_effects.csv',index=False);pd.DataFrame(ur).to_csv(OUT/'results/participant_donor_values.csv',index=False)
print(effects[effects.score.eq('CRRM388')][['key','n_case','n_control','estimate','lower','upper','adjusted_P','resampling_P']].to_string(index=False),flush=True)

# All frozen gene hypotheses: direct tests, never significant-in-only-one-group classification.
gene_rows=[]
def gene_welch(source,case,control,key):
    d=data[source];m=d['meta'];x=d['signed'];a=x[m.analysis_group.eq(case)];b=x[m.analysis_group.eq(control)];p=np.full(len(core),np.nan);est=np.full(len(core),np.nan);lo=est.copy();hi=est.copy()
    base=d['variable'].copy();est[base]=a[:,base].mean(0)-b[:,base].mean(0);mask=base.copy();mask&=(np.ptp(a,axis=0)>1e-12)|(np.ptp(b,axis=0)>1e-12);t=stats.ttest_ind(a[:,mask],b[:,mask],axis=0,equal_var=False);p[mask]=t.pvalue;est[mask]=a[:,mask].mean(0)-b[:,mask].mean(0)
    va=a[:,mask].var(0,ddof=1)/len(a);vb=b[:,mask].var(0,ddof=1)/len(b);se=np.sqrt(va+vb);df=(va+vb)**2/(va*va/(len(a)-1)+vb*vb/(len(b)-1));q=stats.t.ppf(.975,df);lo[mask]=est[mask]-q*se;hi[mask]=est[mask]+q*se
    return [dict(key=key,source=source,case=case,control=control,human_ensembl=g,display_symbol=core.iloc[j].display_symbol,direction=core.iloc[j].frozen_direction,measured=bool(base[j]),contrast_estimable=bool(mask[j]),aligned_gene_effect=est[j],lower=lo[j],upper=hi[j],P=p[j]) for j,g in enumerate(genes)]
for v in ['Influenza','Rhinovirus']:gene_rows+=gene_welch('GSE38900_GPL6884','RSV',v,'Dallas_RSV_'+v)
gd=pd.DataFrame(gene_rows);gd['adjusted_P']=bh(gd.P,2*len(core));gd.to_csv(OUT/'results/discovery_gene_differences.csv',index=False)
locked=gd[gd.key.eq('Dallas_RSV_Influenza')&gd.adjusted_P.lt(.05)][['human_ensembl','display_symbol','aligned_gene_effect','adjusted_P']]
locked.to_csv(OUT/'parameters/locked_RSV_influenza_gene_findings.csv',index=False)
if not (OUT/'parameters/gene_replication_lock.json').exists():dump(OUT/'parameters/gene_replication_lock.json',dict(locked_at=datetime.now(timezone.utc).isoformat(),discovery_family=2*len(core),replication_family=len(core),discovery_findings=len(locked),sha256=hashlib.sha256((OUT/'parameters/locked_RSV_influenza_gene_findings.csv').read_bytes()).hexdigest(),UK_gene_contrasts_computed=False,scope='Freeze full discovery findings, not selected examples; no new CRRM members'))
if (OUT/'parameters/constant_gene_numerical_correction.json').exists():
    dump(OUT/'parameters/gene_replication_lock.json',dict(status='DETERMINISTIC_NUMERICAL_REISSUE_AFTER_UK_RESULTS_KNOWN',locked_at=datetime.now(timezone.utc).isoformat(),original_pre_UK_lock='audit/original_pre_UK_gene_lock.json',original_discovery_count=118,discovery_family=2*len(core),replication_family=len(core),discovery_findings=len(locked),sha256=hashlib.sha256((OUT/'parameters/locked_RSV_influenza_gene_findings.csv').read_bytes()).hexdigest(),UK_gene_results_already_known=True,outcome_based_selection=False,correction='Uniform constant-group guard; recompute same BHfamilies; frozen388unchanged'))
gu=pd.DataFrame(gene_welch('GSE42026','RSV','Influenza','UK_RSV_Influenza'));gu['adjusted_P']=bh(gu.P,len(core));rep=locked.merge(gu,on=['human_ensembl','display_symbol'],suffixes=('_discovery','_replication'),validate='one_to_one');rep['same_direction']=np.sign(rep.aligned_gene_effect_discovery)==np.sign(rep.aligned_gene_effect_replication);rep['replicated']=rep.same_direction&rep.adjusted_P_replication.lt(.05);rep.to_csv(OUT/'results/locked_gene_replication.csv',index=False);gu.to_csv(OUT/'results/replication_all_gene_differences.csv',index=False)
for v in ['RSV','Influenza','Rhinovirus']:gene_rows+=gene_welch('GSE38900_GPL6884',v,'Healthy','Dallas_'+v+'_Healthy')
allg=pd.DataFrame(gene_rows);allg.to_csv(OUT/'results/gene_induction_and_difference.csv',index=False)

# Uniform sensitivity families: all7 direct-virus contrasts, retain failed hypotheses.
sens=[];direct=[s for s in plan['specifications'] if s['total_family']=='Direct virus total'];common=np.logical_and.reduce([d['variable'] for d in data.values()]);np.savetxt(OUT/'parameters/common_measured_ensembl.txt',genes[common],fmt='%s')
for s in direct:
    d=data[s['source']];m=d['meta'];methods=[('Signed transcriptome rank',d['rank'],30)]
    common_gp=scores_from_signed(m,d['signed'],common,'Common measured members');methods.append(('Common measured members',common_gp,30))
    if s['source'] in ['Infant_PBMC','CD1c_DC']:methods += [('Minimum15cells',d['scores'],15),('Minimum50cells',d['scores'],50),('Detection-supported members',d['supported'],30)]
    for method,gp,threshold in methods:
        a,b,nt=units(s,gp,threshold)
        for t in ['CRRM388','IFN-list overlap','Outside IFN lists','Neutrophil degranulation']:
            sens.append(dict(key=s['key'],method=method,score=t,n_case=len(a),n_control=len(b),**infer(a[t],b[t],s['paired'])))
    if not s['paired']:
        mm=m[m.analysis_celltype.eq(s['cell'])&m.view.eq('canonical')&m.analysis_group.isin([s['case'],s['control']])].copy()
        if s['source']=='Infant_PBMC':mm=mm[mm.cells.ge(30)]
        for t in ['CRRM388','IFN-list overlap','Outside IFN lists','Neutrophil degranulation']:
            y=d['scores'].loc[mm.index,t];ok=mm.age_months.notna()&mm.sex.isin(['M','F'])
            r=hc3(y[ok],mm.loc[ok,'analysis_group'].eq(s['case']).to_numpy(),mm.loc[ok,'age_months'].to_numpy(),mm.loc[ok,'sex'].to_numpy())
            sens.append(dict(key=s['key'],method='Age/sex HC3',score=t,n_case=int((mm.analysis_group.eq(s['case'])&ok).sum()),n_control=int((mm.analysis_group.eq(s['control'])&ok).sum()),**r))
        aa=mm[mm.analysis_group.eq(s['case'])].age_months;bb=mm[mm.analysis_group.eq(s['control'])].age_months
        if aa.notna().all() and bb.notna().all():
            low=max(aa.min(),bb.min());high=min(aa.max(),bb.max());mask=mm.age_months.between(low,high);gp=d['scores'].copy();gp=gp[~gp.analysis_celltype.eq(s['cell'])|gp.index.isin(mm.index[mask])]
            a,b,_=units(s,gp)
            sens.append(dict(key=s['key'],method='Common age support',score='CRRM388',n_case=len(a),n_control=len(b),age_min=low,age_max=high,**infer(a.CRRM388,b.CRRM388)))
    # Unit influence: remove exactly one participant/donor; recompute same estimand/reference without refitting scaling.
    a,b,_=units(s)
    for unit in sorted(set(a.index)|set(b.index)):
        aa,bb,_=units(s,omit=unit);r=infer(aa.CRRM388,bb.CRRM388,s['paired']);sens.append(dict(key=s['key'],method='Leave one biological unit out',score='CRRM388',removed_unit=unit,n_case=len(aa),n_control=len(bb),**r))
sf=pd.DataFrame(sens)
for (method,target),ix in sf[~sf.method.eq('Leave one biological unit out')].groupby(['method','score']).groups.items():sf.loc[ix,'adjusted_P_BH7']=bh(sf.loc[ix,'P'],7)
sf.to_csv(OUT/'results/sensitivity_effects.csv',index=False)

# Fixed four-lineage PBMC composition, all53 eligible participants.
d=data['Infant_PBMC'];g=d['scores'];four=g[g.view.eq('canonical')&g.analysis_celltype.isin(['B_cell','T_cell','NK_cell','Monocyte'])&g.analysis_group.isin(['Healthy','RSV','COVID'])&g.cells.ge(30)].copy()
complete=four.groupby('analysis_unit').analysis_celltype.nunique();complete=set(complete[complete.eq(4)].index);four=four[four.analysis_unit.isin(complete)].copy();assert four.groupby('analysis_unit').analysis_celltype.nunique().eq(4).all();four['fraction']=four.cells/four.groupby('analysis_unit').cells.transform('sum');ref=four[four.analysis_group.eq('Healthy')].groupby('analysis_celltype').fraction.mean();assert abs(ref.sum()-1)<1e-12
composition=[];comp_effect=[]
for target in ['CRRM388','IFN-list overlap','Outside IFN lists']:
    means=four.pivot(index='analysis_unit',columns='analysis_celltype',values=target);fractions=four.pivot(index='analysis_unit',columns='analysis_celltype',values='fraction').reindex(columns=means.columns);groups=four.drop_duplicates('analysis_unit').set_index('analysis_unit').loc[means.index,'analysis_group'];w=ref.reindex(means.columns).to_numpy()
    for method,value in [('Observed composition',(means*fractions).sum(axis=1)),('Fixed healthy composition',means@w)]:
        for unit in means.index:composition.append(dict(analysis_unit=unit,group=groups.loc[unit],score=target,method=method,value=value.loc[unit]))
        a=np.flatnonzero(groups.eq('RSV'));b=np.flatnonzero(groups.eq('COVID'));h=np.flatnonzero(groups.eq('Healthy'));boot=[];random=np.random.default_rng(20261113)
        for _ in range(2000):
            ia=random.choice(a,len(a),replace=True);ib=random.choice(b,len(b),replace=True);ih=random.choice(h,len(h),replace=True);ww=fractions.iloc[ih].mean().to_numpy()
            aa=(means.iloc[ia].to_numpy()*(fractions.iloc[ia].to_numpy() if method=='Observed composition' else ww)).sum(1).mean();bb=(means.iloc[ib].to_numpy()*(fractions.iloc[ib].to_numpy() if method=='Observed composition' else ww)).sum(1).mean();boot.append(aa-bb)
        comp_effect.append(dict(score=target,method=method,estimate=float(value[groups.eq('RSV')].mean()-value[groups.eq('COVID')].mean()),lower=float(np.quantile(boot,.025)),upper=float(np.quantile(boot,.975)),n_RSV=len(a),n_COVID=len(b),n_healthy_reference=len(h),CI='Stratified participant bootstrap2000; healthy reference re-estimated in every fixed-composition bootstrap'))
pd.DataFrame(composition).to_csv(OUT/'results/PBMC_composition_values.csv',index=False);pd.DataFrame(comp_effect).to_csv(OUT/'results/PBMC_composition_effects.csv',index=False);ref.to_csv(OUT/'results/PBMC_fixed_healthy_reference.csv')

# Detection and per-gene signed contribution to direct effects; no frozen member deletions in primary score.
contrib=[]
for s in direct:
    d=data[s['source']];m=d['meta'];gg=pd.concat([m.copy(),pd.DataFrame(d['signed'],columns=genes,index=m.index)],axis=1)
    temp=d['scores'];d['scores']=gg
    # Same unit extraction for genes via the original target keys temporarily replaced by gene columns.
    oldtargets=targets;targets=list(genes);a,b,_=units(s);targets=oldtargets;d['scores']=temp
    eff=a.to_numpy().mean(0)-b.to_numpy().mean(0);n=d['variable'].sum();dv=eff/n
    aa=m.analysis_celltype.eq(s['cell'])&m.analysis_group.eq(s['case'])&m.view.eq('canonical');bb=m.analysis_celltype.eq(s['cell'])&m.analysis_group.eq(s['control'])&m.view.eq('canonical')
    if s['source'] in ['Infant_PBMC','CD1c_DC']:
        aa&=m.cells.ge(30);bb&=m.cells.ge(30)
    if s['source']=='CD1c_DC':
        aa&=m.time.isin(['4h','8h','18h']);bb&=m.time.isin(['4h','8h','18h'])
    for j,gene in enumerate(genes):
        row=dict(key=s['key'],human_ensembl=gene,display_symbol=core.iloc[j].display_symbol,gene_effect=eff[j],contribution=dv[j],remaining_total_after_gene_omission=(np.nansum(eff)-eff[j])/(n-1) if d['variable'][j] else np.nan)
        if 'detection' in d:row.update(case_detection_fraction=float(d['detection'][aa,j].mean()),control_detection_fraction=float(d['detection'][bb,j].mean()))
        contrib.append(row)
pd.DataFrame(contrib).to_csv(OUT/'results/gene_contributions_and_detection.csv',index=False)
pd.DataFrame(coverage).to_csv(OUT/'results/measurement_coverage.csv',index=False)
dump(OUT/'audit/analysis_receipt.json',dict(status='PASS',completed_at=datetime.now(timezone.utc).isoformat(),direct_total_hypotheses=7,common_members=int(common.sum()),discovery_differential_genes=len(locked),replicated_genes=int(rep.replicated.sum()),profile_rows=sum(len(d['scores']) for d in data.values()),source_scaling_separate=True,unchanged_frozen_members=388,raw_resources_modified=False))
print('Gene discovery/replication:',len(locked),int(rep.replicated.sum()),'common_members',int(common.sum()),flush=True)
~~~~~~~~

### analysis/Result5_analysis/scripts/03_supplementary_checks.py

<!-- source-file {"path":"results/05_cross_virus/analysis/Result5_analysis/scripts/03_supplementary_checks.py","bytes":5832,"sha256":"5617f301d16e63ddff776591bcd65acc20c172f6956e265a96ccb05fdd80c102"} -->
~~~~~~~~python
from pathlib import Path
from itertools import product
import ast,json
import numpy as np,pandas as pd
from scipy import stats
OUT=Path(__file__).resolve().parents[1];R4=(OUT.parent/'Result4') if (OUT.parent/'Result4').exists() else (OUT.parent/'Result4_analysis');RESOURCE=OUT.parents[1]
code=(OUT/'scripts/02_score_and_compare.py').read_text();tree=ast.parse(code)
for name in ['infer','bh','hc3','permutations']:
    node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name==name);exec(ast.get_source_segment(code,node))
plan=json.loads((OUT/'parameters/analysis_plan_v1.json').read_text());scores=pd.read_csv(OUT/'results/profile_scores.csv');core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv');sets=json.loads((OUT/'parameters/score_gene_sets.json').read_text());genes=core.human_ensembl.to_numpy();sign=np.where(core.frozen_direction.eq('up'),1.,-1.)
refs=pd.read_csv(OUT/'data/gene_reference_parameters.csv');targets=['CRRM388','IFN-list overlap','Outside IFN lists','Neutrophil degranulation'];rows=[]

# The descriptor author-intent exclusion removes the complete pHC15 sample; no re-extraction or rescaling is needed.
a=pd.read_parquet(R4/'data/atlas_cell_metadata.parquet',columns=['source_label','sample_id','author_intent_sensitivity_included']);a=a[a.source_label.eq('Infant_PBMC')].copy();a['included']=a.author_intent_sensitivity_included.astype(str).str.lower().eq('true');fractions=a.groupby('sample_id',observed=True).included.mean();assert fractions.isin([0.,1.]).all();exclude=fractions[fractions.eq(0)].index.tolist();assert exclude==['pHC15']
pb=scores[scores.source_label.eq('Infant_PBMC')&scores.view.eq('canonical')&scores.cells.ge(30)&scores.analysis_group.isin(['Healthy','RSV','COVID'])]
for cell in ['B_cell','T_cell','NK_cell','Monocyte']:
    g=pb[pb.analysis_celltype.eq(cell)&~pb.participant.isin(exclude)]
    for case,control in [('RSV','COVID'),('RSV','Healthy'),('COVID','Healthy')]:
        x=g[g.analysis_group.eq(case)];y=g[g.analysis_group.eq(control)]
        for target in targets:rows.append(dict(key='PBMC_'+cell+'_'+case+'_'+control,cell=cell,method='Descriptor author-intent subset; fixed original scaling',score=target,n_case=len(x),n_control=len(y),**infer(x[target],y[target])))
ar=pd.DataFrame(rows)
for (comparison,target),ix in ar.groupby([ar.key.str.extract(r'_(RSV_COVID|RSV_Healthy|COVID_Healthy)$')[0],'score']).groups.items():ar.loc[ix,'adjusted_P_BH4']=bh(ar.loc[ix,'P'],4)
ar.to_csv(OUT/'results/PBMC_author_intent_sensitivity.csv',index=False)

dc=scores[scores.source_label.eq('CD1c_DC')&scores.view.eq('canonical')&scores.cells.ge(30)];dcrows=[];donorrows=[]
for cell in ['Dendritic_cell','Monocyte']:
    for time in ['4h','8h','18h']:
        g=dc[dc.analysis_celltype.eq(cell)&dc.time.eq(time)]
        for case,control in [('RSV','Flu'),('RSV','RSV_HK'),('RSV','Untreated'),('Flu','Untreated')]:
            a=g[g.analysis_group.eq(case)].set_index('analysis_unit');b=g[g.analysis_group.eq(control)].set_index('analysis_unit');common=a.index.intersection(b.index);a=a.loc[common];b=b.loc[common]
            for target in targets:
                r=infer(a[target],b[target],True);pp=permutations(a[target],b[target],True) if len(common)>=3 else np.nan
                dcrows.append(dict(cell=cell,time=time,comparison=case+' minus '+control,score=target,n_donors=len(common),exact_signflip_P=pp,**r))
                for u in common:donorrows.append(dict(cell=cell,time=time,case=case,control=control,score=target,donor=u,case_value=a.loc[u,target],control_value=b.loc[u,target],difference=a.loc[u,target]-b.loc[u,target]))
dr=pd.DataFrame(dcrows)
for (cell,comp,target),ix in dr.groupby(['cell','comparison','score']).groups.items():dr.loc[ix,'adjusted_P_BH3']=bh(dr.loc[ix,'P'],3)
dr.to_csv(OUT/'results/DC_time_matched_effects.csv',index=False);pd.DataFrame(donorrows).to_csv(OUT/'results/DC_time_matched_donor_values.csv',index=False)

# Source/sample coverage and covariate summaries without treating cells as replication.
manifest=pd.read_csv(OUT/'data/clinical_sample_manifest.csv');ms=[]
for (source,site,group,primary),g in manifest.groupby(['dataset','site','condition','primary']):ms.append(dict(source=source,site=site,group=group,primary=bool(primary),participants=len(g),median_age_months=float(g.age_months.median()) if g.age_months.notna().any() else np.nan,age_min=g.age_months.min(),age_max=g.age_months.max(),male=int(g.sex.eq('M').sum()),female=int(g.sex.eq('F').sum()),age_sex_available=bool(g.age_months.notna().all()&g.sex.isin(['M','F']).all())))
cross=pd.read_csv(OUT/'data/PBMC_sample_crosswalk.csv')
for group,g in cross[cross.primary].groupby('analysis_group'):ms.append(dict(source='Infant_PBMC',site='Columbus',group=group,primary=True,participants=len(g),median_age_months=g.age_months.median(),age_min=g.age_months.min(),age_max=g.age_months.max(),male=int(g.sex.eq('M').sum()),female=int(g.sex.eq('F').sum()),age_sex_available=True))
pd.DataFrame(ms).to_csv(OUT/'results/sample_and_covariate_summary.csv',index=False)
audit=dict(status='PASS',author_intent_excluded_samples=exclude,author_intent_COVID_RSV_direct_contrasts_unchanged=True,DC_time_hypotheses=len(dr),COVID_included_only_acute_untreated=17,primary_n_case_RSV=19,PBMC_healthy_primary=17,PBMC_healthy_author_intent=16,UK_individual_covariates_available=False,UK_scope='Unadjusted external replication; UK data provide infecting-pathogen but not age/sex/illness-duration/treatment per sample; no fabricated individual adjustment',illness_duration_adjustment_available=False,treatment='PBMC explicitly excludes4steroid-treatedCOVID; no claim that all studies are treatment-adjusted',no_exact_published_DE_reconstruction_claim=True)
(OUT/'audit/supplementary_checks.json').write_text(json.dumps(audit,indent=2)+'\n')
print(json.dumps(audit,indent=2))
~~~~~~~~

### analysis/Result5_analysis/scripts/06_extended_measurement_checks.py

<!-- source-file {"path":"results/05_cross_virus/analysis/Result5_analysis/scripts/06_extended_measurement_checks.py","bytes":6362,"sha256":"ab385fd6138d8716ff13a5b27e92e1f07e71bebf6f08b4ad6927a10d8f4f312d"} -->
~~~~~~~~python
from pathlib import Path
from itertools import product
import ast,json
import numpy as np,pandas as pd
from scipy import stats
OUT=Path(__file__).resolve().parents[1];R4=(OUT.parent/'Result4') if (OUT.parent/'Result4').exists() else (OUT.parent/'Result4_analysis');plan=json.loads((OUT/'parameters/analysis_plan_v1.json').read_text())
code=(OUT/'scripts/02_score_and_compare.py').read_text();tree=ast.parse(code)
for name in ['infer','bh','hc3']:
    n=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name==name);exec(ast.get_source_segment(code,n))
core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv');sets=json.loads((OUT/'parameters/score_gene_sets.json').read_text());sign=np.where(core.frozen_direction.eq('up'),1.,-1.);targets=['CRRM388','IFN-list overlap','Outside IFN lists','Neutrophil degranulation'];scores=pd.read_csv(OUT/'results/profile_scores.csv');old=pd.read_csv(R4/'results/rank_score_profiles.csv');ranks=[]
for source in ['GSE38900_GPL6884','GSE42026']:
    x=pd.read_csv(OUT/'data'/f'{source}_log_expression.csv.gz',index_col=0);g=scores[scores.source_label.eq(source)].copy();assert list(x.columns)==g.geo_accession.tolist();rr=(stats.rankdata(x.to_numpy().T,axis=1)-1)/(len(x)-1)-.5;idx={id:i for i,id in enumerate(x.index)}
    for t in targets:
        members=[id for id in core.human_ensembl if id in sets[t] and id in idx];sg=core.set_index('human_ensembl').loc[members].frozen_direction.map({'up':1.,'down':-1.}).to_numpy();g[t]=(rr[:,[idx[id] for id in members]]*sg).mean(1)
    ranks.append(g)
for source in ['Infant_PBMC','CD1c_DC']:
    g=scores[scores.source_label.eq(source)].copy();o=old[old.source_label.eq(source)].set_index('profile_id').loc[g.profile_id]
    for t in targets:g[t]=o[t].to_numpy()
    ranks.append(g)
rank=pd.concat(ranks,ignore_index=True);rank.to_csv(OUT/'results/rank_profile_scores.csv',index=False)
rows=[]
for s in plan['specifications']:
    if s['total_family']=='Direct virus total':continue
    g=rank[rank.source_label.eq(s['source'])&rank.analysis_celltype.eq(s['cell'])&rank.view.eq('canonical')]
    if s['source'] in ['Infant_PBMC','CD1c_DC']:g=g[g.cells.ge(30)]
    a=g[g.analysis_group.eq(s['case'])];b=g[g.analysis_group.eq(s['control'])]
    if s['paired']:
        aa=a[a.time.isin(['4h','8h','18h'])].groupby(['analysis_unit','time'])[targets].mean();bb=b[b.time.isin(['4h','8h','18h'])].groupby(['analysis_unit','time'])[targets].mean();common=aa.index.intersection(bb.index);aa=aa.loc[common];bb=bb.loc[common];a=aa.groupby(level=0).mean();b=bb.groupby(level=0).mean()
    for t in targets:rows.append(dict(key=s['key'],family=s['total_family'],score=t,method='Signed transcriptome rank',n_case=len(a),n_control=len(b),**infer(a[t],b[t],s['paired'])))
rs=pd.DataFrame(rows)
for (family,target),ix in rs.groupby(['family','score']).groups.items():rs.loc[ix,'adjusted_P']=bh(rs.loc[ix,'P'])
rs.to_csv(OUT/'results/rank_induction_and_replication_effects.csv',index=False)
comp=[];ref=pd.read_csv(OUT/'results/PBMC_fixed_healthy_reference.csv',index_col=0).iloc[:,0];keep=set(pd.read_csv(OUT/'results/PBMC_composition_values.csv').analysis_unit)
four=rank[rank.source_label.eq('Infant_PBMC')&rank.analysis_celltype.isin(['B_cell','T_cell','NK_cell','Monocyte'])&rank.analysis_unit.isin(keep)&rank.view.eq('canonical')].copy();four['fraction']=four.cells/four.groupby('analysis_unit').cells.transform('sum')
for t in ['CRRM388','IFN-list overlap','Outside IFN lists']:
    m=four.pivot(index='analysis_unit',columns='analysis_celltype',values=t);fractions=four.pivot(index='analysis_unit',columns='analysis_celltype',values='fraction').reindex(columns=m.columns);groups=four.drop_duplicates('analysis_unit').set_index('analysis_unit').loc[m.index,'analysis_group'];w=ref.reindex(m.columns).to_numpy();ia=np.flatnonzero(groups.eq('RSV'));ib=np.flatnonzero(groups.eq('COVID'));ih=np.flatnonzero(groups.eq('Healthy'))
    for method,y in [('Observed composition',(m*fractions).sum(1)),('Fixed healthy composition',m@w)]:
        random=np.random.default_rng(20261113);boot=[]
        for _ in range(2000):
            a=random.choice(ia,len(ia),replace=True);b=random.choice(ib,len(ib),replace=True);h=random.choice(ih,len(ih),replace=True);ww=fractions.iloc[h].mean().to_numpy();aa=(m.iloc[a].to_numpy()*(fractions.iloc[a].to_numpy() if method=='Observed composition' else ww)).sum(1).mean();bb=(m.iloc[b].to_numpy()*(fractions.iloc[b].to_numpy() if method=='Observed composition' else ww)).sum(1).mean();boot.append(aa-bb)
        comp.append(dict(score=t,method=method,scoring='Signed transcriptome rank',estimate=y[groups.eq('RSV')].mean()-y[groups.eq('COVID')].mean(),lower=np.quantile(boot,.025),upper=np.quantile(boot,.975),n_RSV=len(ia),n_COVID=len(ib),n_healthy_reference=len(ih)))
pd.DataFrame(comp).to_csv(OUT/'results/PBMC_rank_composition_effects.csv',index=False)

# Gene HC3 sensitivity uses ALL388 hypotheses in the family, regardless of the5replicated findings.
source='GSE38900_GPL6884';x=pd.read_csv(OUT/'data'/f'{source}_log_expression.csv.gz',index_col=0);m=pd.read_csv(OUT/'data'/f'{source}_sample_metadata.csv');r=pd.read_csv(OUT/'data/gene_reference_parameters.csv');r=r[r.source.eq(source)].set_index('human_ensembl');sel=m.condition.isin(['RSV','Influenza']);gene=[]
for id in core.human_ensembl:
    if id not in x.index or not r.loc[id,'variable']:continue
    sg=1 if core.set_index('human_ensembl').loc[id,'frozen_direction']=='up' else -1;y=(x.loc[id].to_numpy()-r.loc[id,'mean'])/r.loc[id,'SD']*sg
    constant=(np.ptp(y[m.condition.eq('RSV')])<=1e-12 and np.ptp(y[m.condition.eq('Influenza')])<=1e-12)
    rr=hc3(y[sel],m.loc[sel,'condition'].eq('RSV').to_numpy(),m.loc[sel,'age_months'].to_numpy(),m.loc[sel,'sex'].to_numpy());
    if constant:rr.update(lower=np.nan,upper=np.nan,P=np.nan)
    gene.append(dict(human_ensembl=id,**rr))
gene=pd.DataFrame(gene);gene['adjusted_P_BH388']=bh(gene.P,len(core));gene.to_csv(OUT/'results/Dallas_gene_age_sex_HC3.csv',index=False)
rep=pd.read_csv(OUT/'results/locked_gene_replication.csv');rep=rep[rep.replicated].merge(gene,on='human_ensembl');rep.to_csv(OUT/'results/replicated_genes_age_sex_sensitivity.csv',index=False)
print(rs[rs.score.eq('CRRM388')][['key','estimate','adjusted_P']].to_string(index=False))
print(rep[['display_symbol','estimate','adjusted_P_BH388']].to_string(index=False))
~~~~~~~~

