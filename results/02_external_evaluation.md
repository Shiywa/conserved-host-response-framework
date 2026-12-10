# 3.2 External evaluation

Figures 2 and S2. Table S2.

## Figure generation

### figures/figure_02_and_s02.py

<!-- source-file {"path":"results/02_external_evaluation/figures/figure_02_and_s02.py","bytes":13248,"sha256":"a193c807715d4b1b3718e42441123537d51f3996b0f0c17771b9f6b764b62d41"} -->
~~~~~~~~python
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

OUT=Path(__file__).resolve().parents[1]
plt.rcParams.update({'font.family':'Arial','font.size':7,'axes.labelsize':7,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'axes.linewidth':.55,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2,'ytick.major.size':0,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
UP='#BA603A';DOWN='#387C98';INK='#244B60';LIGHT='#A6B2B9';BG='#E6E6E6'
keys=['Airway24h','Mouse_multistrain_D1','Mouse119849','Mouse140226_D5','Mouse18170','Hamster_lung','Human_D3']
short=['Airway, 24 h','Mouse, day 1','Mouse, GSE119849','Mouse, day 5','Mouse, GSE18170','Hamster lung','Human, day 3']
columns=['Airway','M1','M2','M3','M4','Ham.','Human']
branches=['IFN-alpha','IFN-gamma','TNF / NF-kB','TLR signaling','Neutrophil degranulation','RTK signaling','Microtubule']
blabels=['IFN-α','IFN-γ','TNF/NF-κB','TLR signaling','Granule\nannotation','RTK signaling','Microtubule']
primary=pd.read_csv(OUT/'tables/07_primary_response_effects.csv').set_index('contrast_key').loc[keys]
core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv');functions=pd.read_csv(OUT/'tables/08_primary_functional_effects.csv');components=pd.read_csv(OUT/'tables/09_directional_component_effects.csv');genes=pd.read_csv(OUT/'tables/10_external_gene_effects.csv')
time=pd.read_csv(OUT/'tables/15_airway_time_effects.csv');donors=pd.read_csv(OUT/'tables/16_airway_donor_changes.csv');human=pd.read_csv(OUT/'tables/19_human_challenge_effects.csv');hpairs=pd.read_csv(OUT/'tables/20_human_challenge_donor_changes.csv')
audit=[]
def axmm(f,x,y,w,h):
 W,H=np.asarray(f.get_size_inches())*25.4
 return f.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def textmm(f,x,y,s,**kw):
 W,H=np.asarray(f.get_size_inches())*25.4
 return f.text(x/W,1-y/H,s,**kw)
def letter(f,x,y,s):textmm(f,x,y,s,fontsize=12,fontweight='bold',va='top')
def clean(ax,zero='x'):
 ax.spines[['top','right']].set_visible(False)
 if zero=='x':ax.axvline(0,color='#ADB4B8',lw=.6,zorder=0)
 if zero=='y':ax.axhline(0,color='#ADB4B8',lw=.6,zorder=0)
def errors(ax,df,y,color=INK,offset=0,markersize=3.3,**kw):
 for i,(_,r) in enumerate(df.iterrows()):
  ax.errorbar(r.effect,y[i]+offset,xerr=[[r.effect-r.CI95_low],[r.CI95_high-r.effect]],fmt='o',color=color,ms=markersize,lw=.8,capsize=1.4,**kw)
def vertical_colorbar(f,im,x,y,h,label):
 cb=f.colorbar(im,cax=axmm(f,x,y,2,h));cb.set_ticks([-2,0,2] if im.norm.vmax==2 else [-1.5,0,1.5]);cb.ax.tick_params(labelsize=7,length=1.5,pad=1);cb.outline.set_linewidth(.4);cb.set_label(label,labelpad=3)
def finish(f,stem,tag):
 textmm(f,207,3,tag,fontsize=12,ha='right',va='top')
 f.canvas.draw();rend=f.canvas.get_renderer();W,H=f.bbox.width,f.bbox.height
 text_objects=[t for t in f.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text()]
 outside=[]
 for t in text_objects:
  b=t.get_window_extent(rend)
  if b.x0<-.2 or b.y0<-.2 or b.x1>W+.2 or b.y1>H+.2:outside.append({'text':t.get_text(),'bbox_px':list(b.extents)})
 sizes=sorted(set(round(t.get_fontsize(),4) for t in text_objects))
 for ext in ['pdf','svg','png']:f.savefig(OUT/'figures'/f'{stem}.{ext}',dpi=600 if ext=='png' else 300)
 audit.append({'figure':stem,'width_mm':f.get_figwidth()*25.4,'height_mm':f.get_figheight()*25.4,'text_sizes_pt':sizes,'all_text_inside_canvas':not outside,'outside_text':outside,'identifier':tag,'identifier_pt':12,'ordinary_pt':7,'panel_letter_pt':12,'single_compact_layout':True})
 plt.close(f)

f=plt.figure(figsize=(210/25.4,193/25.4))
letter(f,2.5,12,'A');ax=axmm(f,48,17,49,44);y=np.arange(7)
for i,(_,r) in enumerate(primary.iterrows()):
 ax.errorbar(r.effect,i,xerr=[[r.effect-r.CI95_low],[r.CI95_high-r.effect]],fmt='o',color=INK,mfc=INK if r.primary_Holm_P<.05 else 'white',ms=3.8,lw=.9,capsize=1.5)
labels=['Human airway, 24 h\nGSE247298; 4 donor pairs','Mouse strains, day 1\nGSE112956; 15 RSV / 14 vehicle','Mouse lung\nGSE119849; 10 / 10','Mouse lung, day 5\nGSE140226; 3 / 3','Mouse lung\nGSE18170; 3 / 3','Hamster lung, day 5\nPRJNA1271255; 4 / 4','Human challenge, day 3\n22 infected / 16 uninfected']
ax.set(yticks=y,yticklabels=labels,ylim=(6.6,-.6),xlim=(-.25,2.12),xticks=[0,.5,1,1.5,2],xlabel='Mean score change (95% CI)');ax.tick_params(axis='y',pad=4);clean(ax)
textmm(f,5,72,'Filled marker: primary Holm P < 0.05',va='top')

letter(f,105,12,'B');ax=axmm(f,126,17,68,44)
order=pd.concat([core[core.frozen_direction.eq(d)].sort_values('display_symbol') for d in ['up','down']]).human_ensembl.tolist()
matrix=genes.pivot(index='human_ensembl',columns='contrast_key',values='aligned_effect').reindex(index=order,columns=keys)
cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad(BG)
im=ax.imshow(np.ma.masked_invalid(matrix.to_numpy()),aspect='auto',interpolation='nearest',cmap=cmap,vmin=-2,vmax=2,rasterized=True)
ax.axhline(327.5,color='white',lw=.7);ax.set(xticks=np.arange(7),xticklabels=columns,yticks=[163.5,389.5],yticklabels=['Up\n328','Down\n124']);ax.tick_params(axis='x',pad=3,length=0);ax.tick_params(axis='y',pad=4);ax.spines[:].set_visible(False)
vertical_colorbar(f,im,197,17,44,'Sign-aligned log effect')

letter(f,2.5,81,'C');ax=axmm(f,30,86,67,35)
v=components.pivot(index='contrast_key',columns='component',values='effect').loc[keys]
ax.barh(y,v['Up contribution'],height=.61,color=UP,label='Up members');ax.barh(y,v['Down contribution'],left=v['Up contribution'],height=.61,color=DOWN,label='Down members')
ax.set(yticks=y,yticklabels=short,ylim=(6.6,-.6),xlim=(0,1.55),xticks=[0,.5,1,1.5],xlabel='Contribution to total score change');clean(ax,zero=None)
ax.legend(handles=[Patch(color=UP,label='Up'),Patch(color=DOWN,label='Down')],loc='lower right',bbox_to_anchor=(1.02,1.03),ncol=2,frameon=False,handlelength=.8,columnspacing=1)

letter(f,105,81,'D');ax=axmm(f,134,86,60,35)
mat=functions.pivot(index='branch',columns='contrast_key',values='effect').reindex(index=branches,columns=keys)
q=functions.pivot(index='branch',columns='contrast_key',values='FDR_BH49').reindex(index=branches,columns=keys)
assert mat.notna().all().all() and q.notna().all().all()
im=ax.imshow(mat,aspect='auto',interpolation='nearest',cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-1.8,vcenter=0,vmax=1.8))
for i in range(7):
 for j in range(7):
  if q.iloc[i,j]<.05:ax.text(j,i,'*',ha='center',va='center',color='white' if mat.iloc[i,j]>1.1 else 'black',fontsize=7)
ax.set(yticks=np.arange(7),yticklabels=blabels,xticks=np.arange(7),xticklabels=columns);ax.tick_params(axis='x',pad=3,length=0);ax.tick_params(axis='y',pad=3);ax.spines[:].set_visible(False)
vertical_colorbar(f,im,197,86,35,'Branch score change')
textmm(f,133,134,'* BH-adjusted P < 0.05 (49 tests)',va='top')

letter(f,2.5,142,'E');ax=axmm(f,13,148,49,32)
for d,g in donors[donors.background.eq('Non-CF')].groupby('donor_id'):
 ax.plot(np.r_[0,g.time_h],np.r_[0,g.delta],lw=.55,color=LIGHT,alpha=.8)
t=time[time.background.eq('Non-CF')];ax.errorbar(t.time_h,t.effect,yerr=[t.effect-t.CI95_low,t.CI95_high-t.effect],fmt='o-',ms=3,color=INK,lw=1,capsize=1.6)
ax.set(xticks=[0,24,48,72,120],xlim=(-3,125),xlabel='Hours after inoculation',ylabel='Change from baseline',ylim=(-.8,1.7),yticks=[-.5,0,.5,1,1.5]);clean(ax,'y');textmm(f,15,144,'Non-CF airway; 4 donors',va='bottom')

letter(f,70,142,'F');ax=axmm(f,91,148,46,32);st=pd.read_csv(OUT/'tables/18_mouse_strain_time_effects.csv');strains=['AJ','AKRJ','Balb','C57BL6J','DBA2J'];display=['A/J','AKR/J','BALB/cJ','C57BL/6J','DBA/2J']
assert set(strains)==set(st.strain)
for day,col,off in [(1,UP,-.13),(5,DOWN,.13)]:
 ss=st[st.time_d.eq(day)].set_index('strain').loc[strains];errors(ax,ss,np.arange(5),color=col,offset=off,markersize=2.8)
ax.set(yticks=np.arange(5),yticklabels=display,ylim=(4.6,-.6),xlim=(-1.3,2.9),xticks=[-1,0,1,2],xlabel='Mean score change');clean(ax)
ax.legend(handles=[Line2D([],[],color=UP,marker='o',ms=3,label='Day 1'),Line2D([],[],color=DOWN,marker='o',ms=3,label='Day 5')],loc='lower right',bbox_to_anchor=(1.04,1.02),ncol=2,frameon=False,handlelength=.6,columnspacing=.7)

letter(f,145,142,'G');ax=axmm(f,158,148,46,32);rng=np.random.default_rng(20261112)
for i,group in enumerate(['Uninfected','Infected']):
 z=hpairs[hpairs.time_d.eq(3)&hpairs.eventual_outcome.eq(group)];ax.scatter(i-.12+rng.uniform(-.14,.14,len(z)),z.delta,s=7,c=LIGHT,alpha=.9,edgecolors='none');r=human[human.time_d.eq(3)&human.target.eq(group.lower())].iloc[0]
 ax.errorbar(i+.23,r.effect,yerr=[[r.effect-r.CI95_low],[r.CI95_high-r.effect]],fmt='D',ms=3.7,color=INK,lw=.9,capsize=2)
ax.set(xticks=[0,1],xticklabels=['Uninfected\nn = 16','Infected\nn = 22'],xlim=(-.6,1.65),xlabel='Infection outcome',ylabel='Day 3 − baseline',ylim=(-1.4,1.25),yticks=[-1,0,1]);clean(ax,'y');textmm(f,159,144,'Human challenge',va='bottom')
finish(f,'Figure2_CRRM_external_response','Liu et al. Fig2')

# Supplementary figure: coverage and prespecified sensitivity/context analyses.
f=plt.figure(figsize=(210/25.4,179/25.4))
datasets=[primary.loc[k,'dataset'] for k in keys]+['PRJNA1271255_Blood'];slabels=short+['Hamster blood'];scols=['Airway','M1','M2','M3','M4','Ham.\nlung','Human','Ham.\nblood'];coverage=pd.read_csv(OUT/'tables/04_coverage_summary.csv').set_index('dataset').loc[datasets]
letter(f,2.5,12,'A');ax=axmm(f,31,18,66,38);ys=np.arange(8)
ax.barh(ys,coverage.n_up,height=.65,color=UP);ax.barh(ys,coverage.n_down,left=coverage.n_up,height=.65,color=DOWN)
for i,(_,r) in enumerate(coverage.iterrows()):ax.text(r.n_scored+5,i,str(int(r.n_scored)),va='center')
ax.set(yticks=ys,yticklabels=slabels,ylim=(7.6,-.6),xlim=(0,500),xticks=[0,100,200,300,452],xlabel='Scored members (of 452)');clean(ax,zero=None)
ax.legend(handles=[Patch(color=UP,label='Up'),Patch(color=DOWN,label='Down')],loc='lower right',bbox_to_anchor=(1,1.02),ncol=2,frameon=False,handlelength=.8,columnspacing=1)

letter(f,106,12,'B');ax=axmm(f,141,18,62,38);common=pd.read_csv(OUT/'tables/13_common_member_sensitivity.csv').set_index('contrast_key').loc[keys]
errors(ax,primary,np.arange(7),color=INK,offset=-.12,markersize=3);errors(ax,common,np.arange(7),color=UP,offset=.12,markersize=3)
ax.set(yticks=np.arange(7),yticklabels=short,ylim=(6.6,-.6),xlim=(-.25,2.12),xticks=[0,1,2],xlabel='Mean score change (95% CI)');clean(ax)
ax.legend(handles=[Line2D([],[],color=INK,marker='o',ms=3,label='Full'),Line2D([],[],color=UP,marker='o',ms=3,label=f'Common {int(common.n_common.iloc[0])}')],loc='lower right',bbox_to_anchor=(1.02,1.02),ncol=2,frameon=False,handlelength=.8,columnspacing=.8)

letter(f,2.5,69,'C');ax=axmm(f,31,75,62,36);cov=pd.read_csv(OUT/'tables/06_functional_branch_coverage.csv');mat=cov.pivot(index='branch',columns='dataset',values='fraction_measured').reindex(index=branches,columns=datasets)
assert mat.notna().all().all()
im=ax.imshow(mat,aspect='auto',interpolation='nearest',cmap='YlGnBu',vmin=.5,vmax=1)
ax.set(yticks=np.arange(7),yticklabels=blabels,xticks=np.arange(8),xticklabels=scols);ax.tick_params(axis='x',length=0,pad=3);ax.spines[:].set_visible(False)
cb=f.colorbar(im,cax=axmm(f,96,75,2,36));cb.set_ticks([.5,.75,1]);cb.ax.tick_params(labelsize=7,length=1.5,pad=1);cb.outline.set_linewidth(.4)

letter(f,111,69,'D');ax=axmm(f,141,75,62,36)
for i,group in enumerate(['Uninfected','Infected']):
 z=hpairs[hpairs.time_d.eq(7)&hpairs.eventual_outcome.eq(group)];ax.scatter(i-.12+rng.uniform(-.13,.13,len(z)),z.delta,s=10,c=LIGHT,edgecolors='none');r=human[human.time_d.eq(7)&human.target.eq(group.lower())].iloc[0];ax.errorbar(i+.23,r.effect,yerr=[[r.effect-r.CI95_low],[r.CI95_high-r.effect]],fmt='D',ms=3.7,color=INK,lw=.9,capsize=2)
ax.set(xticks=[0,1],xticklabels=['Uninfected\nn = 4','Infected\nn = 9'],xlim=(-.6,1.65),xlabel='Infection outcome',ylabel='Day 7 − baseline',yticks=[-1,0,1,2]);clean(ax,'y')

letter(f,2.5,131,'E');ax=axmm(f,14,137,83,30)
for bg,col in [('Non-CF',INK),('CF',UP)]:
 for d,g in donors[donors.background.eq(bg)].groupby('donor_id'):ax.plot(np.r_[0,g.time_h],np.r_[0,g.delta],lw=.5,color=col,alpha=.2)
 t=time[time.background.eq(bg)];ax.errorbar(t.time_h,t.effect,yerr=[t.effect-t.CI95_low,t.CI95_high-t.effect],fmt='o-',ms=3,color=col,lw=.9,capsize=1.5,label=bg)
ax.set(xticks=[0,12,24,48,72,120],xlim=(-3,125),xlabel='Hours after inoculation',ylabel='Change from baseline',ylim=(-1,3),yticks=[-1,0,1,2,3]);clean(ax,'y');ax.legend(loc='upper left',frameon=False,ncol=2,handlelength=1,columnspacing=1)

letter(f,106,131,'F');ax=axmm(f,141,137,62,30);loo=pd.read_csv(OUT/'tables/11_unit_deletion_influence.csv').groupby('contrast_key').effect.agg(['min','max']).loc[keys]
for i,k in enumerate(keys):ax.plot([loo.loc[k,'min'],loo.loc[k,'max']],[i,i],lw=2.1,color=LIGHT,solid_capstyle='round');ax.plot(primary.loc[k,'effect'],i,'o',ms=3.3,color=INK)
ax.set(yticks=np.arange(7),yticklabels=short,ylim=(6.6,-.6),xlim=(0,1.7),xticks=[0,.5,1,1.5],xlabel='Effect after deleting one unit');clean(ax)
finish(f,'FigureS2_CRRM_external_sensitivity','Liu et al. FigS2')
(OUT/'logs/figure_layout_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
for record in audit:print(record)
~~~~~~~~

## Analysis and supplementary workflows

### analysis/external/parameters/analysis_plan_v1.json

<!-- source-file {"path":"results/02_external_evaluation/analysis/external/parameters/analysis_plan_v1.json","bytes":11778,"sha256":"841d853755868750b443467c859366d24ee9d7f75ef90ca7325ccfe995952a2c"} -->
~~~~~~~~json
{
  "version": "Result2_v1_before_new388_external_scoring",
  "declared_at": "2026-11-12T10:34:09.063126+00:00",
  "language": "American English for all authored English prose,figure labels,and table text",
  "scope": "FirstCRRMmanuscript Result2:external response replication,transportability,and contextual heterogeneity;no newCRRMselection,no severity analysis,no single-cell jobs",
  "members": {
    "n": 388,
    "up": 280,
    "down": 108,
    "source": "$PRIOR_ANALYSIS/phase05_mapping_corrected_reconstruction/construction/experimental_consensus/all_three_families_supported.csv",
    "sha256": "fbcbb09193997e23973fff725c3e662e4101debd63cfdf5c8468dd11ccf79f4d"
  },
  "inputs": [
    {
      "path": "$PRIOR_ANALYSIS/phase05_mapping_corrected_reconstruction/construction/experimental_consensus/all_three_families_supported.csv",
      "bytes": 109484,
      "sha256": "fbcbb09193997e23973fff725c3e662e4101debd63cfdf5c8468dd11ccf79f4d"
    },
    {
      "path": "$PRIOR_ANALYSIS/phase16_identifier12pt_20261112/tables/06_all388_annotation_edges.csv",
      "bytes": 6053895,
      "sha256": "65588eb2346c70891c05da52ec8002cd38fdc169a5d836aaf775833cfc267fb7"
    },
    {
      "path": "$PRIOR_ANALYSIS/phase02_crrm_reconstruction/mapping/babelgene22.9_mouse_human_one_to_one.csv",
      "bytes": 2901723,
      "sha256": "a8c425081201941f65a97667a95bbf0abb6df0744439b5db1afee6c7d28658e7"
    },
    {
      "path": "$PROJECT_ROOT/data/raw/postfreeze_cross_system_validation/GSE112956_series_matrix.txt.gz",
      "bytes": 7395502,
      "sha256": "b7bc0d7e9ba6ff8ac29b57840994fe0e7743a2e5a31bb88204840f7239c4182b"
    },
    {
      "path": "$PROJECT_ROOT/data/raw/postfreeze_cross_system_validation/GSE119849_series_matrix.txt.gz",
      "bytes": 9862140,
      "sha256": "fde6e8ff55ace25f3552a4fbff75062d4163a3211214284a3c919cf4f8446b2d"
    },
    {
      "path": "$PROJECT_ROOT/data/raw/postfreeze_cross_system_validation/GSE18170_series_matrix.txt.gz",
      "bytes": 2433767,
      "sha256": "fe93bed14c9e1e41f7c6b8931b8cc7cd53bf040b91fe0c2514370970f0b6bdc7"
    },
    {
      "path": "$PROJECT_ROOT/data/raw/postfreeze_cross_system_validation/GSE247298_RAW.tar",
      "bytes": 111157248,
      "sha256": "ebb8cc4c634d7880e701522dd45d102afffc47ed844bebb72aa6c13613276781"
    },
    {
      "path": "$PROJECT_ROOT/data/metadata/postfreeze_cross_system_validation/GPL1261.annot.gz",
      "bytes": 8389179,
      "sha256": "394c103cf4ca99500d06369e4fb2b9b9bffc2c10fd3cbeb0b0d64c51c3fc95f8"
    },
    {
      "path": "$PROJECT_ROOT/data/metadata/postfreeze_cross_system_validation/GPL17543_platform.txt",
      "bytes": 65186695,
      "sha256": "635e651cb91f1a0f81a0e3a1454c148b5236bc4acc7f5d638d7dc8c689f5f5c0"
    },
    {
      "path": "$PROJECT_ROOT/data/metadata/postfreeze_cross_system_validation/GPL7202.annot.gz",
      "bytes": 8857389,
      "sha256": "bd2f3199bea338b87d12b41f451ea899ac3e52bc5fb62d8e935514504e45c62d"
    },
    {
      "path": "$PROJECT_ROOT/data/processed/postfreeze_cross_system_validation/PRJNA1271255_Zenodo15953852/raw_counts_gene_id.csv.gz",
      "bytes": 1001317,
      "sha256": "ebde98366b9cc59a7dd2b6298e544d7c515537e169f8382af1ec7e00d06d9d58"
    },
    {
      "path": "$PROJECT_ROOT/data/processed/postfreeze_cross_system_validation/PRJNA1271255_Zenodo15953852/gene_annotation.csv",
      "bytes": 8360293,
      "sha256": "caea0dacd1b8d46aeb852a16f4813b103a9210b1e36d32c5b1a68ae687d54723"
    },
    {
      "path": "$PROJECT_ROOT/data/processed/postfreeze_cross_system_validation/PRJNA1271255_Zenodo15953852/sample_metadata.csv",
      "bytes": 7730,
      "sha256": "11e89c77a9d3ba3988f16a457b83657be27f6182be6c3df9fd3419aa9ee4da50"
    },
    {
      "path": "$PROJECT_ROOT/data/processed/next_batch/GSE140226_Mouse_lung_processed/GSE140226_Mouse_lung_processed_expression_matrix.csv",
      "bytes": 7263985,
      "sha256": "88d5a3ef75afaca0e17c4fa17c0da265a61248e683074368188191f005c050e4"
    },
    {
      "path": "$PROJECT_ROOT/data/processed/next_batch/GSE140226_Mouse_lung_processed/GSE140226_Mouse_lung_processed_gene_annotation.csv",
      "bytes": 2827621,
      "sha256": "fdcfb409c2ae8bb0d424eb6d87a12dc56709a14c9cbd77b325a9760a858bf5e9"
    },
    {
      "path": "$PROJECT_ROOT/data/processed/next_batch/GSE140226_Mouse_lung_processed/GSE140226_Mouse_lung_processed_sample_metadata.csv",
      "bytes": 3448,
      "sha256": "a0c8004adf3abd4a0e332e173d8a61984f2184af89cb6cc2f51da1fa7783d7fb"
    },
    {
      "path": "$PROJECT_ROOT/data/raw/GSE155237/GSE155237_gene_counts.csv.gz",
      "bytes": 3494959,
      "sha256": "6e4049683d6dfc03a4a4d8ed9f080f2a7e22c28fd118640a2a92c4c81749081d"
    },
    {
      "path": "$PROJECT_ROOT/data/raw/GSE166161/GSE166161_gene_counts.csv.gz",
      "bytes": 1330933,
      "sha256": "0e4a4e71f0bcf250e13e6695d8e63ae4addbd7d712e3ca50e897b8ee6a3a32ee"
    },
    {
      "path": "$PRIOR_ANALYSIS/phase01_sample_manifest/tables/06_human_challenge_104_record_manifest.csv",
      "bytes": 84373,
      "sha256": "ad12075c5b4d96c64ccfddf9a03c2b219e426a435fc55abfeb60f0ac8bc30b36"
    },
    {
      "path": "$PRIOR_ANALYSIS/phase01_sample_manifest/tables/07_human_challenge_91_unique_specimens.csv",
      "bytes": 73251,
      "sha256": "73d0cef50697873d8d80364240c971b9b0b6e44730ede1576cfb90dafa549fba"
    },
    {
      "path": "$PRIOR_ANALYSIS/phase01_sample_manifest/tables/10_human_primary_D3_76_libraries.csv",
      "bytes": 60866,
      "sha256": "593334ed974fdbd2492ff664a5f0c4ba943c6aa95dabdbc6d410097edf3e6b1a"
    }
  ],
  "mapping": {
    "mouse": "Frozen babelgene22.9 min3 one-to-one Ensembl graph;source probes/transcripts must resolve to one native gene;median log abundance for multiple unambiguous probes",
    "human": "Exact human Ensembl IDs;RefSeq transcripts require unique full-reference human Ensembl mapping before summingTPM",
    "hamster": "Author gene-symbol projection with unique case-insensitive source/human links;qualified projection,not genome-wide orthology"
  },
  "measurement": {
    "counts": "TMM log2CPM with prior.count1",
    "airway247298": "Sum TPM of uniquely mapped RefSeq transcripts per human gene,then log2(TPM+1)",
    "array": "Use supplied log expression;log2(x+1) only if99th percentile>100",
    "mouse140226": "Median transcript-level log2(processed abundance+1) per unambiguous native gene;not a count likelihood"
  },
  "scaling": {
    "rule": "Within-dataset gene z scores from a fixed primary reference block;all score signs fixed;no expression imputation",
    "references": {
      "GSE247298": "24nonCF profiles across0,12,24,48,72,120h;projectCF on this same scale",
      "GSE112956": "Vehicle+RSVD1 across all5strains;projectD5",
      "GSE119849": "RSV-related arms only",
      "GSE140226": "UntreatedD5mock+RSV;projectuntreatedD7",
      "GSE18170": "WTmock+RSV only",
      "PRJNA1271255": "NC+MOCK independently for each tissue;excludeHIRSV",
      "Human_challenge": "76exactD0/D3pairedprofiles;projectD7using the same mean/SD"
    }
  },
  "eligibility": {
    "primary_min_total_fraction": 0.7,
    "primary_min_fraction_each_direction": 0.5,
    "min_units_per_arm": 2,
    "functional_min_genes": 5,
    "functional_min_fraction": 0.5,
    "policy": "Coverage gates applied before seeing score outcomes;retain failures in audit and descriptive outputs;no exclusion for a weak/opposite effect"
  },
  "primary_contrasts": [
    {
      "key": "Airway24h",
      "dataset": "GSE247298",
      "family": "GSE247298",
      "contrast": "NonCF24h minus donor0h",
      "design": "paired4donors",
      "time_reference": "Baseline only;no parallel mock trajectory"
    },
    {
      "key": "Mouse_multistrain_D1",
      "dataset": "GSE112956",
      "family": "GSE112956",
      "contrast": "Equal-strain averageRSVD1 minus vehicleD1",
      "design": "OLSstrain+RSV;5strains,3animals per cell"
    },
    {
      "key": "Mouse119849",
      "dataset": "GSE119849",
      "family": "GSE119849",
      "contrast": "RSV disease versus RSV study controls only",
      "design": "Independent groups"
    },
    {
      "key": "Mouse140226_D5",
      "dataset": "GSE140226",
      "family": "GSE140226",
      "contrast": "UntreatedRSVD5 minus mockD5",
      "design": "Independent groups"
    },
    {
      "key": "Mouse18170",
      "dataset": "GSE18170",
      "family": "GSE18170",
      "contrast": "WTRSV minus WTmock",
      "design": "Independent groups"
    },
    {
      "key": "Hamster_lung",
      "dataset": "PRJNA1271255_Lung",
      "family": "PRJNA1271255",
      "contrast": "MOCK-immunized thenHRSV versusNC",
      "design": "Independent4+4;lungprimary,bloodsecondary"
    },
    {
      "key": "Human_D3",
      "dataset": "Human_challenge",
      "family": "GSE155237_GSE166161",
      "contrast": "D3-baseline change among22eventual-infected participants",
      "design": "OLSdonor+post+post_infected+batch;38pairedparticipants;uninfectedchange and interaction separately reported"
    }
  ],
  "inference": {
    "primary": "Prespecified model-based mean signed-score changes with95%tCIs;pairedt or Welch t as appropriate,strain-adjustedOLS for112956,donor/batch-adjustedOLS for challenge",
    "primary_error_control": "Holm across7planned primary total-score tests;unavailable comparisons do not reduce the family size",
    "permutation_sensitivity": "Exact paired sign flips for<=15donors and exact independent allocations for<=100000combinations;otherwise19999fixed-seed permutations,stratified for112956;human challenge donor-delta interaction permutations within batch-transition strata",
    "functional_error_control": "BH across49planned primary branch-by-contrast tests;functional subsets are fixed overlapping annotations,not new disjoint modules",
    "secondary": "BH separately over declared time/strain contrasts and component comparisons;do not replace primaryP with the smallest alternativeP"
  },
  "gene_direction": "Frozen-direction multiplier times external log-expression coefficient;all mapped variable genes retained in denominator;no DEG filter,no binomial inference treating genes as independent",
  "sensitivities": [
    "Cross-study common measured-member restriction with fixed signs and original gene z scores;report actual up/down coverage",
    "Exact additive decomposition into up and sign-reversed down contributions weighted by measured member counts",
    "Whole-donor/animal deletion influence in the primary contrast;all related profiles removed together,scaling kept fixed to isolate model influence",
    "D7human challenge13pairs within the same family;no second cohort claim",
    "CF/nonCFdonor trajectories relative to own0h;secondary background comparison",
    "Function-specific measured coverage and predeclared coverage gates"
  ],
  "figures": {
    "Figure2": [
      "Aprimaryscoreforest",
      "Bgene-effectconcordance",
      "Cup/downweightedcontributions",
      "Dfunctionalbranchresponse",
      "EnonCFairwaytimecourse",
      "Fmousehoststrainandtime",
      "GhumanD0/D3pairedresponse"
    ],
    "FigureS2": [
      "Amembercoverage",
      "Bcommonsubsetscoreeffects",
      "Cfunctionalcoverage",
      "DhumanD7",
      "ECF/nonCFresponse",
      "Fdeletioninfluence"
    ]
  },
  "display": {
    "width_mm": 210,
    "height": "Compact natural height;one layout only",
    "ordinary_font": "Arial7pt",
    "panel_letters": "Arialbold12pt",
    "upper_right": "Liu et al. Fig2 /Liu et al. FigS2,Arial12pt",
    "no_workflow_panel": true,
    "no_heatmap_cell_numbers": true
  },
  "interpretation": "Retrospective external re-evaluation;legacy70results have been seen;no universal response,RSVspecificity,clinicalprediction,or causal-time claim;report unsupported contexts without tuning388"
}
~~~~~~~~

### analysis/external/parameters/declaration_receipt.json

<!-- source-file {"path":"results/02_external_evaluation/analysis/external/parameters/declaration_receipt.json","bytes":355,"sha256":"d09e70e599705578991dec3751c4e36209fcbb5db3aa58146508fd17849a00fe"} -->
~~~~~~~~json
{
  "declared_at": "2026-11-12T10:34:09.063126+00:00",
  "plan_sha256": "841d853755868750b443467c859366d24ee9d7f75ef90ca7325ccfe995952a2c",
  "core_sha256": "a6d45a6a0fe5818f4215474fdf6fac7caa5207ab3182484027d885b10764652f",
  "branches_sha256": "82c72f51d9955899fd06c31439948f40b267f0b98aa6084b030d96b9de0b9030",
  "external388_scores_computed": false
}
~~~~~~~~

### analysis/external/scripts/external_models.py

<!-- source-file {"path":"results/02_external_evaluation/analysis/external/scripts/external_models.py","bytes":19024,"sha256":"c48dab73de41aeab91609f651231d34e6fb1b534afaa768b8dd511de9348d5ea"} -->
~~~~~~~~python
from pathlib import Path
import hashlib,itertools,json,math,os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np,pandas as pd
from scipy import stats

OUT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
def write(df,name):df.to_csv(OUT/'tables'/name,index=False)
cfg=json.loads((OUT/'parameters/analysis_plan_v1.json').read_text());receipt=json.loads((OUT/'parameters/declaration_receipt.json').read_text())
assert sha(OUT/'parameters/analysis_plan_v1.json')==receipt['plan_sha256']
core=pd.read_csv(OUT/'parameters/frozen_CRRM388.csv').set_index('human_ensembl');branches=pd.read_csv(OUT/'parameters/frozen_functional_branches.csv');branch_names=branches.branch.drop_duplicates().tolist()
rng=np.random.default_rng(20261112)
def truth(x):return pd.Series(x).astype(str).str.lower().eq('true').to_numpy()
def padjust(p,method,n=None):
    p=np.asarray(p,dtype=float);valid=np.flatnonzero(np.isfinite(p));out=np.full(len(p),np.nan)
    n=max(n or len(valid),len(valid))
    if not len(valid):return out
    order=valid[np.argsort(p[valid],kind='stable')];rank=np.arange(1,len(order)+1)
    values=np.maximum.accumulate((n-rank+1)*p[order]) if method=='holm' else np.minimum.accumulate((p[order]*n/rank)[::-1])[::-1]
    out[order]=np.minimum(values,1);return out
def one_ols(y,X,c):
    y=np.asarray(y,dtype=float);X=np.asarray(X,dtype=float);c=np.asarray(c,dtype=float)
    if len(y)<=X.shape[1] or np.linalg.matrix_rank(X)<X.shape[1] or not np.isfinite(y).all():return dict(effect=np.nan,se=np.nan,df=np.nan,CI95_low=np.nan,CI95_high=np.nan,p_value=np.nan)
    pinv=np.linalg.pinv(X);coef=pinv@y;res=y-X@coef;df=len(y)-X.shape[1];var=float((res@res)/df);se=float(np.sqrt(max(0,var*(c@np.linalg.inv(X.T@X)@c))));effect=float(c@coef)
    if se<=1e-15:p=float(effect==0);lo=hi=effect
    else:p=float(2*stats.t.sf(abs(effect/se),df));q=stats.t.ppf(.975,df);lo=effect-q*se;hi=effect+q*se
    return dict(effect=effect,se=se,df=df,CI95_low=float(lo),CI95_high=float(hi),p_value=p)
def one_welch(y,g):
    y=np.asarray(y,dtype=float);g=np.asarray(g,dtype=bool);a=y[g];b=y[~g]
    if len(a)<2 or len(b)<2 or not np.isfinite(y).all():return dict(effect=np.nan,se=np.nan,df=np.nan,CI95_low=np.nan,CI95_high=np.nan,p_value=np.nan)
    va=np.var(a,ddof=1)/len(a);vb=np.var(b,ddof=1)/len(b);se=np.sqrt(va+vb);df=(va+vb)**2/(va**2/(len(a)-1)+vb**2/(len(b)-1));eff=float(a.mean()-b.mean());q=stats.t.ppf(.975,df);p=2*stats.t.sf(abs(eff/se),df)
    return dict(effect=eff,se=float(se),df=float(df),CI95_low=float(eff-q*se),CI95_high=float(eff+q*se),p_value=float(p))
def fit(spec,metric='Total',keep=None):
    y=spec['Y'][metric].to_numpy();keep=np.ones(len(y),bool) if keep is None else np.asarray(keep)
    return one_welch(y[keep],spec['group'][keep]) if spec['kind']=='welch' else one_ols(y[keep],spec['X'][keep],spec['c'])
def signflip(values):
    values=np.asarray(values,dtype=float);n=len(values);obs=abs(values.mean())
    if n<=15:
        signs=np.asarray(list(itertools.product([-1,1],repeat=n)));null=signs@values/n;return float(np.mean(np.abs(null)>=obs-1e-12)),'Exact paired sign flips',len(null)
    signs=rng.choice([-1,1],size=(19999,n));null=signs@values/n;return float((1+np.sum(np.abs(null)>=obs-1e-12))/(len(null)+1)),'Monte Carlo paired sign flips',len(null)
def permutation(spec):
    y=spec['Y']['Total'].to_numpy();obs=abs(fit(spec)['effect'])
    if spec['kind']=='paired':return signflip(y)
    if spec['kind']=='welch':
        n1=int(spec['group'].sum());N=len(y);comb=math.comb(N,n1)
        if comb<=100000:
            indices=np.asarray(list(itertools.combinations(range(N),n1)));sums=y[indices].sum(axis=1);null=sums/n1-(y.sum()-sums)/(N-n1)
            return float(np.mean(np.abs(null)>=obs-1e-12)),'Exact group-label permutation',len(null)
        indices=np.argsort(rng.random((19999,N)),axis=1)[:,:n1];sums=y[indices].sum(axis=1);null=sums/n1-(y.sum()-sums)/(N-n1)
        return float((1+np.sum(np.abs(null)>=obs-1e-12))/(len(null)+1)),'Monte Carlo group-label permutation',len(null)
    if spec['kind']=='strain':
        null=np.zeros(19999)
        for strain in sorted(set(spec['strata'])):
            mask=spec['strata']==strain;v=y[mask];nt=int(spec['group'][mask].sum());idx=np.argsort(rng.random((19999,len(v))),axis=1)[:,:nt];sums=v[idx].sum(axis=1);null+=(sums/nt-(v.sum()-sums)/(len(v)-nt))/5
        return float((1+np.sum(np.abs(null)>=obs-1e-12))/(len(null)+1)),'Monte Carlo strain-blocked permutation',len(null)
    # Donor-level Rademacher residual flips under the constrained primary null.
    X=spec['X'];c=spec['c'];_,_,Vt=np.linalg.svd(c[None,:],full_matrices=True);N=Vt[1:].T;X0=X@N;y0=X0@np.linalg.pinv(X0)@y;res=y-y0;signs=rng.choice([-1,1],size=(19999,len(y)));w=c@np.linalg.pinv(X);null=(signs*res)@w+float(y0@w)
    return float((1+np.sum(np.abs(null)>=obs-1e-12))/(len(null)+1)),'Wild donor residual sign flips (sensitivity)',len(null)

datasets={};score_rows=[];functional_cov=[]
for dataset in json.loads((OUT/'data/processed/datasets.json').read_text()):
    x=pd.read_csv(OUT/'data/processed'/f'{dataset}_log_expression.csv.gz',index_col=0,float_precision='round_trip');m=pd.read_csv(OUT/'data/processed'/f'{dataset}_metadata.csv');assert list(x.columns)==m.sample_id.tolist()
    # Numerical amendment: do not amplify machine-precision variation in otherwise constant genes.
    ref=truth(m.reference_for_scaling);sd=x.loc[:,ref].std(axis=1,ddof=1);usable=np.isfinite(sd)&sd.gt(1e-8);x=x.loc[usable];mu=x.loc[:,ref].mean(axis=1);sd=sd.loc[usable];z=x.sub(mu,axis=0).div(sd,axis=0)
    signs=core.loc[x.index,'frozen_direction'].map({'up':1,'down':-1});directed=z.mul(signs,axis=0);up=signs.eq(1);down=~up
    scores=pd.DataFrame({'Total':directed.mean(axis=0),'Up contribution':directed.loc[up].sum(axis=0)/len(x),'Down contribution':directed.loc[down].sum(axis=0)/len(x)})
    assert np.max(np.abs(scores.Total-scores['Up contribution']-scores['Down contribution']))<1e-12
    for branch in branch_names:
        frozen=branches[branches.branch==branch].human_ensembl.tolist();measured=[g for g in frozen if g in directed.index];eligible=len(measured)>=5 and len(measured)/len(frozen)>=.5
        scores[branch]=directed.loc[measured].mean(axis=0) if eligible else np.nan
        functional_cov.append(dict(dataset=dataset,branch=branch,n_frozen=len(frozen),n_measured=len(measured),fraction_measured=len(measured)/len(frozen),eligible=eligible))
    assert len(scores)==len(m);scores=scores.reset_index(drop=True);merged=pd.concat([m,scores.add_prefix('score_')],axis=1);score_rows.append(merged)
    datasets[dataset]=dict(x=x,m=m,z=z,scores=scores,signs=signs)
    z.to_csv(OUT/'data/processed'/f'{dataset}_gene_z.csv.gz',index_label='human_ensembl',compression='gzip')
    scores.to_csv(OUT/'data/processed'/f'{dataset}_scores.csv',index=False)
write(pd.concat(score_rows,ignore_index=True),'05_sample_scores.csv');write(pd.DataFrame(functional_cov),'06_functional_branch_coverage.csv')

def paired_spec(dataset,ids0,ids1,key,label,family,**extra):
    o=datasets[dataset];assert len(ids0)==len(ids1);Y=o['scores'].iloc[ids1].reset_index(drop=True)-o['scores'].iloc[ids0].reset_index(drop=True);gene=o['x'].iloc[:,ids1].to_numpy().T-o['x'].iloc[:,ids0].to_numpy().T
    return dict(key=key,dataset=dataset,label=label,family=family,kind='paired',Y=Y,X=np.ones((len(Y),1)),c=np.ones(1),gene=gene,genes=o['x'].index.to_numpy(),units=o['m'].iloc[ids1].unit_id.astype(str).to_numpy(),n_RSV=len(ids1),n_control=len(ids0),n_units=len(ids1),**extra)
def simple_spec(dataset,mask,key,label,family):
    o=datasets[dataset];ids=np.flatnonzero(mask);g=o['m'].iloc[ids].condition.eq('RSV').to_numpy();Y=o['scores'].iloc[ids].reset_index(drop=True)
    return dict(key=key,dataset=dataset,label=label,family=family,kind='welch',Y=Y,group=g,gene=o['x'].iloc[:,ids].to_numpy().T,genes=o['x'].index.to_numpy(),units=o['m'].iloc[ids].unit_id.astype(str).to_numpy(),n_RSV=int(g.sum()),n_control=int((~g).sum()),n_units=len(ids))
def airway_pairs(hour,background='Non-CF'):
    m=datasets['GSE247298']['m'];donors=sorted(m.loc[m.background==background,'donor_id'].unique());i0=[];i1=[]
    for d in donors:i0.append(int(np.flatnonzero((m.donor_id==d)&(m.time_h==0))[0]));i1.append(int(np.flatnonzero((m.donor_id==d)&(m.time_h==hour))[0]))
    return i0,i1
def challenge_spec(day,cname,key,label):
    o=datasets['Human_challenge'];m=o['m'];primary_donors=set(m.loc[truth(m.primary),'donor_id']);donors=sorted(d for d,v in m.groupby('donor_id') if {0,day}.issubset(set(v.time_d)) and (day==7 or d in primary_donors))
    assert len(donors)==(38 if day==3 else 13)
    i0=[int(np.flatnonzero((m.donor_id==d)&(m.time_d==0))[0]) for d in donors];i1=[int(np.flatnonzero((m.donor_id==d)&(m.time_d==day))[0]) for d in donors]
    s=paired_spec('Human_challenge',i0,i1,key,label,'GSE155237_GSE166161');inf=m.iloc[i1].condition.eq('Infected').astype(int).to_numpy();batch=m.batch.eq('new').astype(int).to_numpy();bd=batch[i1]-batch[i0]
    X=np.column_stack([np.ones(len(donors)),inf,bd]) if day==3 else np.column_stack([np.ones(len(donors)),inf]);c={'infected':np.array([1.,1.,0.]) if day==3 else np.array([1.,1.]),'uninfected':np.array([1.,0.,0.]) if day==3 else np.array([1.,0.]),'interaction':np.array([0.,1.,0.]) if day==3 else np.array([0.,1.])}[cname]
    s.update(kind='challenge',X=X,c=c,infected=inf,batch_transition=bd,n_RSV=int(inf.sum()),n_control=int((1-inf).sum()),i0=i0,i1=i1,day=day,target=cname);assert np.linalg.matrix_rank(X)==X.shape[1]
    return s

specs=[];i0,i1=airway_pairs(24);specs.append(paired_spec('GSE247298',i0,i1,'Airway24h','Human airway, 24 h','GSE247298'))
o=datasets['GSE112956'];mask=o['m'].time_d.eq(1).to_numpy();ids=np.flatnonzero(mask);m=o['m'].iloc[ids];strains=sorted(m.strain.unique());cell=m.strain+'_'+m.condition;levels=[s+'_'+c for s in strains for c in ['Control','RSV']];X=np.column_stack([cell.eq(v).astype(float) for v in levels]);c=np.tile([-.2,.2],5)
specs.append(dict(key='Mouse_multistrain_D1',dataset='GSE112956',label='Mouse strains, day 1',family='GSE112956',kind='strain',Y=o['scores'].iloc[ids].reset_index(drop=True),group=m.condition.eq('RSV').to_numpy(),strata=m.strain.to_numpy(),X=X,c=c,gene=o['x'].iloc[:,ids].to_numpy().T,genes=o['x'].index.to_numpy(),units=m.unit_id.astype(str).to_numpy(),n_RSV=15,n_control=14,n_units=29))
for dataset,key,label in [('GSE119849','Mouse119849','Mouse lung, GSE119849'),('GSE140226','Mouse140226_D5','Mouse lung, day 5'),('GSE18170','Mouse18170','Mouse lung, GSE18170'),('PRJNA1271255_Lung','Hamster_lung','Hamster lung, day 5')]:
    mask=datasets[dataset]['m'].time_d.eq(5) if dataset=='GSE140226' else np.ones(len(datasets[dataset]['m']),bool);specs.append(simple_spec(dataset,mask,key,label,dataset.split('_Lung')[0]))
specs.append(challenge_spec(3,'infected','Human_D3','Human challenge, day 3'))
assert [s['key'] for s in specs]==[s['key'] for s in cfg['primary_contrasts']]
eligibility=pd.read_csv(OUT/'tables/04_coverage_summary.csv').set_index('dataset');primary=[];functions=[];components=[];genes=[];influence=[];perm_rows=[]
for s in specs:
    common=dict(contrast_key=s['key'],dataset=s['dataset'],label=s['label'],study_family=s['family'],design=s['kind'],n_RSV=s['n_RSV'],n_control=s['n_control'],n_units=s['n_units'],n_measured=len(datasets[s['dataset']]['x']))
    eligible=bool(eligibility.loc[s['dataset'],'eligible_primary']);r=fit(s);primary.append(dict(**common,**r,eligible_primary=eligible))
    pp,method,nperm=permutation(s);perm_rows.append(dict(contrast_key=s['key'],permutation_p=pp,permutation_method=method,n_permutations=nperm))
    for b in branch_names:functions.append(dict(**common,branch=b,**fit(s,b)))
    for metric in ['Up contribution','Down contribution']:components.append(dict(**common,component=metric,**fit(s,metric)))
    if s['kind']=='welch':effect=s['gene'][s['group']].mean(axis=0)-s['gene'][~s['group']].mean(axis=0)
    else:effect=s['c']@np.linalg.pinv(s['X'])@s['gene']
    for gene,eff in zip(s['genes'],effect):
        sign=1 if core.loc[gene,'frozen_direction']=='up' else -1;genes.append(dict(contrast_key=s['key'],dataset=s['dataset'],human_ensembl=gene,display_symbol=core.loc[gene,'display_symbol'],frozen_direction=core.loc[gene,'frozen_direction'],log_expression_effect=float(eff),aligned_effect=float(eff*sign),direction_concordant=bool(eff*sign>0)))
    for i,unit in enumerate(s['units']):
        keep=np.ones(len(s['Y']),bool);keep[i]=False;rloo=fit(s,keep=keep);influence.append(dict(contrast_key=s['key'],removed_unit=unit,full_effect=r['effect'],**rloo))
primary=pd.DataFrame(primary);primary['primary_Holm_P']=padjust(primary.p_value.where(primary.eligible_primary),'holm',7);primary=primary.merge(pd.DataFrame(perm_rows),on='contrast_key',validate='one_to_one');primary['permutation_Holm_P']=padjust(primary.permutation_p.where(primary.eligible_primary),'holm',7)
functions=pd.DataFrame(functions);functions['FDR_BH49']=padjust(functions.p_value,'BH',49);components=pd.DataFrame(components);components['FDR_BH14']=padjust(components.p_value,'BH',14)
write(primary,'07_primary_response_effects.csv');write(functions,'08_primary_functional_effects.csv');write(components,'09_directional_component_effects.csv');write(pd.DataFrame(genes),'10_external_gene_effects.csv');write(pd.DataFrame(influence),'11_unit_deletion_influence.csv')
gene_df=pd.DataFrame(genes);concordance=gene_df.groupby(['contrast_key','frozen_direction']).agg(n_measured=('direction_concordant','size'),n_concordant=('direction_concordant','sum')).reset_index();concordance['fraction_concordant']=concordance.n_concordant/concordance.n_measured;write(concordance,'12_direction_concordance_summary.csv')

# Common measured-member sensitivity retains the original z scores and frozen signs.
common_genes=set.intersection(*(set(datasets[s['dataset']]['x'].index) for s in specs if bool(eligibility.loc[s['dataset'],'eligible_primary'])))
common_scores={}
for name,o in datasets.items():
    keep=[g for g in o['z'].index if g in common_genes];sg=core.loc[keep,'frozen_direction'].map({'up':1,'down':-1});common_scores[name]=o['z'].loc[keep].mul(sg,axis=0).mean(axis=0).to_numpy()
common_rows=[]
for s in specs:
    o=datasets[s['dataset']];oldY=s['Y'];cs=common_scores[s['dataset']]
    if s['kind'] in ['paired','challenge']:
        if 'i0' in s:i0=s['i0'];i1=s['i1']
        else:i0,i1=airway_pairs(24)
        y=cs[i1]-cs[i0]
    elif s['key']=='Mouse_multistrain_D1':y=cs[o['m'].time_d.eq(1)]
    elif s['key']=='Mouse140226_D5':y=cs[o['m'].time_d.eq(5)]
    else:y=cs
    ss={**s,'Y':pd.DataFrame({'Total':y})};r=fit(ss);common_rows.append(dict(contrast_key=s['key'],dataset=s['dataset'],n_common=len(common_genes),n_common_up=sum(core.loc[g,'frozen_direction']=='up' for g in common_genes),n_common_down=sum(core.loc[g,'frozen_direction']=='down' for g in common_genes),full_score_correlation=float(np.corrcoef(o['scores'].Total,cs)[0,1]),**r))
write(pd.DataFrame(common_rows),'13_common_member_sensitivity.csv');write(core.loc[sorted(common_genes)].reset_index()[['human_ensembl','display_symbol','frozen_direction']],'14_common_measured_members.csv')

time_rows=[];time_pairs=[];cf_rows=[]
for background in ['Non-CF','CF']:
    for hour in [12,24,48,72,120]:
        i0,i1=airway_pairs(hour,background);s=paired_spec('GSE247298',i0,i1,f'{background}_{hour}',f'{background}, {hour} h','GSE247298');r=fit(s);p,method,np0=signflip(s['Y'].Total)
        time_rows.append(dict(background=background,time_h=hour,n_donors=4,**r,exact_signflip_p=p))
        for donor,v in zip(s['units'],s['Y'].Total):time_pairs.append(dict(background=background,time_h=hour,donor_id=donor,delta=float(v)))
for hour in [12,24,48,72,120]:
    z=pd.DataFrame(time_pairs);z=z[z.time_h==hour];r=one_welch(z.delta,z.background.eq('CF'));cf_rows.append(dict(time_h=hour,contrast='CF change minus non-CF change',**r))
time_df=pd.DataFrame(time_rows);time_df['FDR_BH_within_background']=np.nan
for bg in ['Non-CF','CF']:
    ix=time_df.background.eq(bg);time_df.loc[ix,'FDR_BH_within_background']=padjust(time_df.loc[ix,'p_value'],'BH',5)
cf_df=pd.DataFrame(cf_rows);cf_df['FDR_BH5']=padjust(cf_df.p_value,'BH',5)
write(time_df,'15_airway_time_effects.csv');write(pd.DataFrame(time_pairs),'16_airway_donor_changes.csv');write(cf_df,'17_CF_background_effects.csv')

strain_rows=[]
o=datasets['GSE112956']
for strain in sorted(o['m'].strain.unique()):
    for day in [1,5]:
        mask=o['m'].strain.eq(strain)&(o['m'].condition.eq('Control')|o['m'].time_d.eq(day));s=simple_spec('GSE112956',mask,f'{strain}_{day}',f'{strain}, day {day}','GSE112956');strain_rows.append(dict(strain=strain,time_d=day,n_control=s['n_control'],n_RSV=s['n_RSV'],**fit(s)))
strain_df=pd.DataFrame(strain_rows);strain_df['FDR_BH10']=padjust(strain_df.p_value,'BH',10);write(strain_df,'18_mouse_strain_time_effects.csv')

human_rows=[];human_pairs=[]
for day in [3,7]:
    for target in ['infected','uninfected','interaction']:
        s=challenge_spec(day,target,f'Human_D{day}_{target}',target);human_rows.append(dict(time_d=day,target=target,n_infected=s['n_RSV'],n_uninfected=s['n_control'],**fit(s)))
        if target=='infected':
            for donor,delta,inf,bd in zip(s['units'],s['Y'].Total,s['infected'],s['batch_transition']):human_pairs.append(dict(time_d=day,donor_id=donor,eventual_outcome='Infected' if inf else 'Uninfected',delta=float(delta),batch_transition=int(bd)))
human_df=pd.DataFrame(human_rows);human_df['secondary_BH']=np.nan
for day in [3,7]:
    ix=human_df.time_d.eq(day);human_df.loc[ix,'secondary_BH']=padjust(human_df.loc[ix,'p_value'],'BH',3)
write(human_df,'19_human_challenge_effects.csv');write(pd.DataFrame(human_pairs),'20_human_challenge_donor_changes.csv')

secondary=[]
for dataset,day,key,label in [('GSE140226',7,'Mouse140226_D7','Mouse lung, day 7'),('PRJNA1271255_Blood',5,'Hamster_blood','Hamster blood, day 5')]:
    mask=datasets[dataset]['m'].time_d.eq(day);s=simple_spec(dataset,mask,key,label,dataset);secondary.append(dict(contrast_key=key,dataset=dataset,**fit(s)))
write(pd.DataFrame(secondary),'21_additional_context_effects.csv')

summary=dict(status='ANALYZED',frozen_members=len(core),primary_tests=7,primary_positive=int((primary.effect>0).sum()),primary_Holm_supported=int(((primary.effect>0)&(primary.primary_Holm_P<.05)).sum()),functional_tests=49,functional_BH_supported=int((functions.FDR_BH49<.05).sum()),n_common_genes=len(common_genes),n_datasets=len(datasets),no_CRRM_reselection=True,language='American English',primary_results=primary.replace({np.nan:None}).to_dict('records'))
save(OUT/'analysis_summary.json',summary)
print(primary[['contrast_key','n_measured','effect','CI95_low','CI95_high','p_value','primary_Holm_P','permutation_p']].to_string(index=False));print('Common measured genes:',len(common_genes));print(human_df.to_string(index=False))
~~~~~~~~

