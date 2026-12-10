# 3.1 Discovery

Figures 1, S1 and S8. Tables S1, S10 and S11.

## Figure generation

### figures/figure_01_and_s01.py

<!-- source-file {"path":"results/01_discovery/figures/figure_01_and_s01.py","bytes":14208,"sha256":"b72b9c4cee7d3869b466da24f7cc0c53946214cc7a39e70bc69ab412d7f2af54"} -->
~~~~~~~~python
from pathlib import Path
import json,os,textwrap
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors,font_manager,patches
import numpy as np,pandas as pd

OUT=Path(__file__).resolve().parents[1]
font_manager.findfont(font_manager.FontProperties(family='Arial'),fallback_to_default=False)
plt.rcParams.update({'font.family':'Arial','font.size':7,'axes.titlesize':7,'axes.labelsize':7,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'legend.title_fontsize':7,'figure.titlesize':7,'axes.linewidth':.5,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2,'ytick.major.size':2,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','axes.formatter.use_mathtext':False,'savefig.facecolor':'white'})
UP='#B54C48';DOWN='#347CA6';TEAL='#398979';GOLD='#C99744';GREY='#8B969B';CMAP=colors.LinearSegmentedColormap.from_list('fc',[DOWN,'#FFFFFF',UP])
W=210;H=174
def read(name):return pd.read_csv(OUT/'tables'/name)
atlas=read('member_evidence.csv');bp=read('Fig1C_terms.csv');pr=read('Fig1D_terms.csv');diag=read('Fig1E_Wang_gene_comparison.csv');decomp=read('Fig1G_epithelial_estimates.csv');cov=read('annotation_coverage.csv');cc=read('FigS1C_terms.csv');matrix=read('FigS1D_annotation_matrix.csv')
keys=[('GSE231666','Y0'),('GSE231666','Y1'),('GSE270463','All'),('GSE309353','All')]
build=[]
def newfig(height):
    global H
    H=height
    return plt.figure(figsize=(W/25.4,H/25.4))
def axmm(fig,x,top,w,h,label):return fig.add_axes([x/W,(H-top-h)/H,w/W,h/H],label=label)
def txt(fig,x,top,s,**kw):return fig.text(x/W,(H-top)/H,s,fontsize=7,va='top',**kw)
def tag(fig,l,x,top):return fig.text(x/W,(H-top)/H,l,fontsize=12,fontweight='bold',va='top')
def clean(ax):ax.spines[['top','right']].set_visible(False);ax.tick_params(pad=2)
def wr(s,width=36):return '\n'.join(textwrap.wrap(s,width=width,break_long_words=False))
def save(fig,stem):
    config=json.loads((OUT/'parameters/figure_identifier.json').read_text())
    number='S1' if stem.startswith('FigureS1') else '1'
    identifier=config['format'].format(surname=config['surname'],number=number)
    fig.text(config['right_mm']/W,(H-config['top_mm'])/H,identifier,ha='right',va='top',fontfamily=config['font'],fontsize=config['font_pt'])
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    axes=[dict(label=ax.get_label(),position=list(ax.get_position().bounds),tight_bbox_mm=[v/fig.dpi*25.4 for v in ax.get_tightbbox(renderer).bounds]) for ax in fig.axes]
    for ext in ['pdf','svg','png']:fig.savefig(OUT/'figures'/f'{stem}.{ext}',dpi=600)
    build.append(dict(figure=stem,artwork_mm=[210,H],ordinary_pt=7,panel_letter_pt=12,identifier=identifier,identifier_font_pt=config['font_pt'],single_layout=True,axes=axes))
    plt.close(fig)

fig=newfig(172);tag(fig,'A',8,3)
ax=axmm(fig,8,9,128,26,'A');ax.set(xlim=(-1,101),ylim=(-1,51));ax.axis('off')
labels=['Human A549\nGSE231788; 48 h\n3 Mock / 3 RSV','Mouse lung\nGSE197868; 12 h\n3 control / 3 RSV','Cotton-rat lung\nGSE297903\nPBS / D1; n = 24']
for x,label in zip([0,35,70],labels):
    ax.add_patch(patches.FancyBboxPatch((x,32),30,17,boxstyle='round,pad=.35',facecolor='#EDF3F6',edgecolor='#7895A6',lw=.5));ax.text(x+15,40.5,label,ha='center',va='center',linespacing=1.08)
    ax.annotate('',xy=(50,28),xytext=(x+15,31),arrowprops=dict(arrowstyle='->',lw=.5,color='#7895A6'))
ax.add_patch(patches.FancyBboxPatch((4,15),92,13,boxstyle='round,pad=.35',facecolor='#F3F4F2',edgecolor=GREY,lw=.5));ax.text(50,21.5,'Integer host counts; unique human mapping\nFDR < 0.05; |log2FC| > 0.58; same direction',ha='center',va='center',linespacing=1.1)
ax.annotate('',xy=(50,10.5),xytext=(50,14.5),arrowprops=dict(arrowstyle='->',lw=.5,color='#7895A6'))
ax.add_patch(patches.FancyBboxPatch((6,0),88,10,boxstyle='round,pad=.35',facecolor='#E2EEF4',edgecolor=DOWN,lw=.7));ax.text(50,5,'3 / 3 models: 452 genes; 328 up / 124 down',ha='center',va='center',linespacing=1.04)
txt(fig,8,36.5,'Expanded pool: 2,153 genes supported by at least 2 models')

tag(fig,'B',150,3);ax=axmm(fig,167,10,35,24,'B')
am=atlas.sort_values(['frozen_direction','human_ensembl'],ascending=[False,True]);hm=am[['A549_log2FC','mouse_log2FC','cotton_rat_log2FC']].to_numpy();ax.imshow(hm,aspect='auto',interpolation='nearest',cmap=CMAP,vmin=-4,vmax=4);ax.axhline(327.5,color='white',lw=.6);ax.set_xticks([0,1,2],['A549','Mouse','Cotton rat']);ax.xaxis.tick_top();ax.set_yticks([163.5,389.5],['328 up','124 down']);ax.tick_params(length=0,pad=2);ax.spines[:].set_visible(False)
cax=axmm(fig,167,37,35,1.5,'B_colorbar');cb=fig.colorbar(plt.cm.ScalarMappable(norm=colors.Normalize(-4,4),cmap=CMAP),cax=cax,orientation='horizontal');cb.set_ticks([-4,0,4]);cb.outline.set_linewidth(.4);txt(fig,149,36,'log2FC')

tag(fig,'C',8,43);ax=axmm(fig,64,50,38,30,'C');yy=np.arange(len(bp))[::-1]
ax.scatter(bp.fold_enrichment,yy,s=10+bp.k_overlap.to_numpy()*.55,c=[UP if v=='up' else DOWN for v in bp.direction],edgecolors='white',linewidths=.3)
ax.set_yticks(yy,[wr(t,36) for t in bp.term]);ax.set_ylim(-.8,len(bp)-.2);ax.set_xlim(0,max(bp.fold_enrichment)*1.24);ax.set_xlabel('Fold enrichment (GO BP)',labelpad=1.5);clean(ax);ax.tick_params(axis='y',length=0)
ax.plot([],[],marker='o',linestyle='',color=UP,label='Up');ax.plot([],[],marker='o',linestyle='',color=DOWN,label='Down');ax.legend(loc='lower right',bbox_to_anchor=(1.02,1.035),ncol=2,frameon=False,handletextpad=.3,columnspacing=.7,borderpad=0)

tag(fig,'D',111,43);ax=axmm(fig,165,50,28,30,'D');norm=colors.Normalize(0,50);cm=plt.get_cmap('YlOrRd');yy=np.arange(len(pr))[::-1]
for y,(_,r) in zip(yy,pr.iterrows()):
    sig=r.FDR_global_BH<.05;ax.scatter(r.fold_enrichment,y,s=12+r.k_overlap*.7,c=[cm(norm(min(50,-np.log10(r.FDR_global_BH))))] if sig else ['white'],edgecolors='#898989' if not sig else 'white',linewidths=.6 if not sig else .3,zorder=3)
ax.set_yticks(yy,[wr(s,33) for s in pr.display_label]);ax.set_ylim(-.8,len(pr)-.2);ax.set_xlim(0,max(pr.fold_enrichment)*1.18);ax.set_xticks([0,5,10,15]);ax.set_xlabel('Fold enrichment',labelpad=1.5);ax.tick_params(axis='y',length=0);clean(ax)
handles=[ax.scatter([],[],s=12+n*.7,facecolor='#B0B0B0',edgecolors='white',linewidths=.3,label=str(n)) for n in [5,20,60]]
ax.legend(handles=handles,title='Genes',loc='lower right',bbox_to_anchor=(1.02,1.025),ncol=3,frameon=False,handletextpad=.2,columnspacing=.5,labelspacing=.1,borderpad=0)
cax=axmm(fig,198,50.5,1.5,29,'D_colorbar');cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cm),cax=cax);cb.set_ticks([0,25,50]);cb.ax.yaxis.set_label_position('left');cb.set_label('−log10 FDR',labelpad=2);cb.outline.set_linewidth(.4)

# The eleven-gene diagnostic matrix is taller;F/G now share the right column.
tag(fig,'E',8,91)
codes=['UP','DOWN','EFFECT','FDR','FILTER','MAP','NO_ANNOT'];palette=[TEAL,DOWN,'#D8A24E','#D8DDE1','#EDF1F4','#B49ACB','#FFFFFF'];glyph={'UP':'↑','DOWN':'↓','EFFECT':'Δ','FDR':'q','FILTER':'F','MAP':'M','NO_ANNOT':'?'}
data=np.array([[codes.index(r[fam+'_evidence_code']) for fam in ['A549','mouse','cotton_rat']] for _,r in diag.iterrows()]);ax=axmm(fig,45,102,53,43,'E');ax.imshow(data,aspect='auto',interpolation='nearest',cmap=colors.ListedColormap(palette),vmin=-.5,vmax=len(codes)-.5)
ax.set_yticks(range(len(diag)),diag.gene);ax.set_xticks([0,1,2],['A549','Mouse','Cotton rat']);ax.xaxis.tick_top();ax.tick_params(length=0,pad=2);ax.spines[:].set_visible(False)
for y,r in diag.iterrows():
    for x,fam in enumerate(['A549','mouse','cotton_rat']):
        code=r[fam+'_evidence_code'];ax.text(x,y,glyph[code],ha='center',va='center',color='white' if code in ['UP','DOWN'] else '#202020',fontsize=7)
ma=axmm(fig,104,102,4.5,43,'E_members');ma.imshow(diag.CRRM_member.astype(int).to_numpy()[:,None],cmap=colors.ListedColormap(['#EEEEEE',TEAL]),vmin=0,vmax=1,aspect='auto');ma.set_xticks([0],['CRRM'],rotation=45,ha='left');ma.xaxis.tick_top();ma.set_yticks([]);ma.tick_params(length=0,pad=1);ma.spines[:].set_visible(False)
for x,label,color in [(8,'↑ Up',TEAL),(28,'↓ Down',DOWN),(54,'Δ Effect','#9F7027'),(82,'q FDR','#5F6B72')]:txt(fig,x,148,label,color=color)
for x,label,color in [(8,'F Filtered','#5F6B72'),(42,'M Mapping','#806397'),(78,'? Coverage','#5F6B72')]:txt(fig,x,153,label,color=color)

tag(fig,'F',119,91);txt(fig,130,92,'89 of 452 in IFN reference; 363 outside')
ax=axmm(fig,137,100,65,10,'F');ax.barh([1,0],[88,1],color=GOLD,height=.5,label='IFN overlap');ax.barh([1,0],[240,123],left=[88,1],color=TEAL,height=.5,label='Outside IFN reference')
ax.text(44,1,'88',ha='center',va='center',color='white');ax.text(208,1,'240',ha='center',va='center',color='white');ax.text(62,0,'123',ha='center',va='center',color='white');ax.text(129,0,'+ 1',va='center',ha='left');ax.set_yticks([1,0],['Up','Down']);ax.set_xlim(0,350);ax.set_xticks([0,100,200,300]);ax.set_xlabel('Genes',labelpad=1);clean(ax)
fh,fl=ax.get_legend_handles_labels();fig.legend(fh,fl,loc='upper right',bbox_to_anchor=(202/W,1-117/H),ncol=2,frameon=False,handlelength=1,columnspacing=.7,borderpad=0,handletextpad=.4)

tag(fig,'G',119,123);ax=axmm(fig,160,133,42,18,'G')
labels=['Nasal 96 h, Y0; n = 11','Nasal 96 h, Y1; n = 11','Lung ALI 72 h; n = 3','Nasal ALI 20 h; n = 3']
for j,(component,color,label) in enumerate([('CRRM total',DOWN,'CRRM 452'),('Outside IFN reference',TEAL,'Outside IFN reference')]):
    for y,(cohort,stratum) in zip(np.arange(4)[::-1],keys):
        z=decomp[(decomp.cohort==cohort)&(decomp.stratum==stratum)&(decomp.component==component)].iloc[0];ax.errorbar(z.mean_delta,y+(j-.5)*.22,xerr=[[z.mean_delta-z.CI95_low],[z.CI95_high-z.mean_delta]],fmt='o',markersize=3,color=color,lw=.8,capsize=1.5,label=label if y==3 else None)
ax.axvline(0,ls='--',lw=.5,color=GREY);ax.set_yticks(np.arange(4)[::-1],labels);ax.set_ylim(-.5,3.5);ax.set_xlim(min(-0.1,decomp[decomp.component.ne('IFN-list overlap')].CI95_low.min()-.05),max(1.65,decomp[decomp.component.ne('IFN-list overlap')].CI95_high.max()+.05));ax.set_xticks([0,.5,1,1.5]);ax.set_xlabel('Mean paired signed-score change\n95% CI',labelpad=1.5);clean(ax)
gh,gl=ax.get_legend_handles_labels();fig.legend(gh,gl,loc='upper right',bbox_to_anchor=(202/W,1-125/H),ncol=2,frameon=False,handlelength=1,columnspacing=1,borderpad=0,handletextpad=.4)
save(fig,'Figure1_CRRM_7pt')

fig=newfig(172);tag(fig,'A',8,3);pp=read('paired_epithelial_scores.csv');pp=pp[(pp['set']=='core')&(pp['method']=='primary')];levels=pp.panel.drop_duplicates().tolist()
for i,l in enumerate(levels):
    ax=axmm(fig,20+i*48,14,37,21,'A'+str(i));x=pp[pp.panel==l]
    for unit,s in x.groupby('unit_id'):
        v=s.set_index('condition').score;ax.plot([0,1],[v['mock'],v['RSV']],color='#ADB5BA',lw=.5,zorder=1);ax.scatter([0,1],[v['mock'],v['RSV']],c=['#697782',DOWN],s=8,zorder=2)
    ax.set_xticks([0,1],['Mock','RSV']);ax.set_xlim(-.25,1.25);ax.set_ylabel('Signed score' if i==0 else '');clean(ax);ax.set_title(['Nasal 96 h, Y0\nn = 11 pairs','Nasal 96 h, Y1\nn = 11 pairs','Lung ALI 72 h\nn = 3 donors','Nasal ALI 20 h\nn = 3 donors'][i],pad=3)

tag(fig,'B',8,42);ax=axmm(fig,38,49,61,28,'B');yy=np.arange(len(cov))[::-1];ax.barh(yy,cov.members_annotated,color=TEAL,height=.55);ax.set_yticks(yy,['GO BP','GO MF','GO CC','Reactome 98','Hallmark']);ax.set_xlim(0,500);ax.set_xticks([0,100,200,300,452]);ax.set_xlabel('Annotated CRRM members (of 452)',labelpad=1.5);clean(ax)
for y,n in zip(yy,cov.members_annotated):ax.text(n+5,y,str(n),va='center')
tag(fig,'C',111,42);ax=axmm(fig,173,49,29,28,'C');yy=np.arange(len(cc))[::-1];ax.scatter(cc.fold_enrichment,yy,s=14+cc.k_overlap*.6,c=[UP if d=='up' else DOWN for d in cc.direction],edgecolor='white',lw=.3);ax.set_yticks(yy,cc.display_label);ax.set_ylim(-.7,len(cc)-.3);ax.set_xlim(0,cc.fold_enrichment.max()*1.2);ax.set_xticks([0,5,10]);ax.set_xlabel('Fold enrichment',labelpad=1.5);clean(ax);ax.tick_params(axis='y',length=0)

tag(fig,'D',8,90);ax=axmm(fig,28,100,74,37,'D');ax.imshow(matrix.iloc[:,2:].to_numpy(),aspect='auto',interpolation='nearest',cmap=colors.ListedColormap(['white',TEAL]),vmin=0,vmax=1);ax.axhline(327.5,color=UP,lw=.7);ax.set_yticks([163.5,389.5],['328 up','124 down']);ax.set_xticks(range(matrix.shape[1]-2),matrix.columns[2:],rotation=43,ha='right');ax.tick_params(length=0,pad=2);ax.spines[:].set_visible(False)

tag(fig,'E',119,90);ee=read('FigS1E_core_and_expanded.csv');ax=axmm(fig,160,101,42,20,'E')
for j,(geneset,color,label) in enumerate([('core',DOWN,'CRRM 452'),('expanded',GOLD,'Expanded 2,153')]):
    for y,(cohort,stratum) in zip(np.arange(4)[::-1],keys):
        r=ee[(ee.cohort==cohort)&(ee.stratum==stratum)&(ee['set']==geneset)].iloc[0];ax.errorbar(r.mean_delta,y+(j-.5)*.22,xerr=[[r.mean_delta-r.CI95_low],[r.CI95_high-r.mean_delta]],fmt='o',markersize=3,color=color,lw=.8,capsize=1.4,label=label if y==3 else None)
ax.axvline(0,color=GREY,ls='--',lw=.5);ax.set_yticks(np.arange(4)[::-1],['Nasal 96 h, Y0','Nasal 96 h, Y1','Lung ALI 72 h','Nasal ALI 20 h']);ax.set_ylim(-.5,3.5);ax.set_xlim(min(-0.1,ee.CI95_low.min()-.08),max(1.65,ee.CI95_high.max()+.08));ax.set_xlabel('Paired score change; 95% CI',labelpad=1.5);clean(ax);ax.legend(loc='lower right',bbox_to_anchor=(1,1.025),ncol=1,frameon=False,handlelength=1,columnspacing=.8,borderpad=0,labelspacing=.2)

tag(fig,'F',119,130);nest=read('epithelial_paired_changes.csv');nest=nest[nest.cohort=='GSE309353']
for i,geneset in enumerate(['core','expanded']):
    ax=axmm(fig,130+i*43,139,29,18,'F'+str(i));z=nest[nest['set']==geneset]
    for unit,s in z.groupby('donor_id'):
        v=s.set_index('method').delta;ax.plot([0,1],[v['primary'],v['culture_profile_mean']],color='#ADB5BA',lw=.6);ax.scatter([0,1],[v['primary'],v['culture_profile_mean']],color=DOWN,s=11)
    ax.axhline(0,color=GREY,ls='--',lw=.5);ax.set_xticks([0,1],['Sum counts\nthen score','Score profiles\nthen average']);ax.set_xlim(-.25,1.25);ax.set_ylabel('Paired change' if i==0 else '',labelpad=1.5);ax.set_title('CRRM 452' if i==0 else 'Expanded 2,153',pad=3);clean(ax)
save(fig,'FigureS1_CRRM_7pt')
(OUT/'logs/figure_build.json').write_text(json.dumps(dict(layout_only=False,figures=build,ordinary_pt=7,panel_letter_pt=12),ensure_ascii=False,indent=2)+'\n')
print('Exported Figure 1 and Figure S1 from CRRM452.')
~~~~~~~~

### figures/figure_s08.py

<!-- source-file {"path":"results/01_discovery/figures/figure_s08.py","bytes":6353,"sha256":"974decd8468fbe74c1c37d59c63602f4bc5642df136c903242b99c09aadf3e06"} -->
~~~~~~~~python
"""Render Figure S8 from the frozen CRRM452 memberships and gene evidence."""
from collections import defaultdict
import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

SUBSETS = (
    ("IFN-alpha", "IFN-α response", "up"),
    ("IFN-gamma", "IFN-γ response", "up"),
    ("TNF / NF-kB", "TNF/NF-κB", "up"),
    ("TLR signaling", "TLR signaling", "up"),
    ("Neutrophil degranulation", "Granule annotation", "up"),
    ("RTK signaling", "RTK signaling", "down"),
    ("Microtubule", "Microtubule", "down"),
)
WIDTH_MM = 210
HEIGHT_MM = 74
SINGLE = "#8F9FA5"
SHARED = "#237079"
INK = "#172A33"


def render(patterns, labels, out):
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 7,
        "axes.labelsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "pdf.fonttype": 42, "svg.fonttype": "none",
        "svg.hashsalt": "FigS8-CRRM452", "savefig.facecolor": "white",
    })
    fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4))
    fig.text(204 / WIDTH_MM, 1 - 2 / HEIGHT_MM, "Liu et al. FigS8",
             ha="right", va="top", fontsize=12)
    left, width = 36 / WIDTH_MM, 168 / WIDTH_MM
    bars = fig.add_axes([left, 1 - 38 / HEIGHT_MM, width, 27 / HEIGHT_MM])
    matrix = fig.add_axes([left, 1 - 71 / HEIGHT_MM, width, 31 / HEIGHT_MM], sharex=bars)
    xs = range(len(patterns))
    max_size = max(n for _, n in patterns)
    bars.set(xlim=(-.59, len(patterns) - .41), ylim=(0, max_size * 1.17),
             ylabel="Genes per intersection")
    bars.yaxis.grid(True, color="#E5E9EA", linewidth=0.45)
    bars.set_axisbelow(True)
    bars.tick_params(axis="x", bottom=False, labelbottom=False)
    bars.tick_params(axis="y", length=2.5, pad=2)
    for name in ("top", "right"):
        bars.spines[name].set_visible(False)

    for i, (pattern, n) in enumerate(patterns):
        color = SHARED if len(pattern) > 1 else SINGLE
        bars.bar(i, n, width=.72, color=color, linewidth=0)
        bars.text(i, n + max_size * .027, str(n), ha="center", va="bottom", color=INK)
    for i in range(len(labels)):
        if i % 2 == 0:
            matrix.axhspan(i - .5, i + .5, color="#F1F5F6", linewidth=0, zorder=0)
        matrix.scatter(xs, [i] * len(patterns), s=11, color="#BFCBD0", linewidths=0, zorder=1)
    matrix.axhline(4.5, color="#6A7A80", linewidth=.5, linestyle=(0, (2, 2)), zorder=1)
    for i, (pattern, _) in enumerate(patterns):
        color = SHARED if len(pattern) > 1 else INK
        if len(pattern) > 1:
            matrix.vlines(i, min(pattern), max(pattern), color=color, linewidth=1, zorder=2)
        matrix.scatter([i] * len(pattern), pattern, s=16, color=color, linewidths=0, zorder=3)
    matrix.set(ylim=(len(labels) - .5, -.5), yticks=range(len(labels)), yticklabels=labels)
    matrix.tick_params(axis="y", length=0, pad=5)
    matrix.tick_params(axis="x", bottom=False, labelbottom=False)
    for spine in matrix.spines.values():
        spine.set_visible(False)

    fig.savefig(out / "FigS8.pdf", metadata={"CreationDate": None})
    fig.savefig(out / "FigS8.svg", metadata={"Date": None})
    fig.savefig(out / "FigS8.png", dpi=600)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    sets = json.loads((args.frozen / "CRRM452_score_sets.json").read_text(encoding="utf-8"))
    with (args.frozen / "CRRM452_members_and_evidence.tsv").open(encoding="utf-8", newline="") as f:
        evidence = {row["human_ensembl"]: row for row in csv.DictReader(f, delimiter="\t")}

    universe = set(sets["CRRM452"])
    assert len(universe) == 452 and universe == set(evidence)
    up, down = set(sets["Up"]), set(sets["Down"])
    assert len(up) == 328 and len(down) == 124 and (up | down) == universe and not (up & down)
    assert all(evidence[g]["rebuilt_direction"] == "up" for g in up)
    assert all(evidence[g]["rebuilt_direction"] == "down" for g in down)
    members = []
    for key, _, direction in SUBSETS:
        group = set(sets[key])
        assert len(group) == len(sets[key]) and group <= (up if direction == "up" else down)
        members.append(group)

    groups = defaultdict(list)
    for gene in sorted(universe):
        key = tuple(i for i, subset in enumerate(members) if gene in subset)
        if key:
            groups[key].append(gene)
    keys = sorted(groups, key=lambda key: (-len(groups[key]), -len(key), key))
    labels = [f"{subset[1]} ({len(members[i])})" for i, subset in enumerate(SUBSETS)]
    patterns = [(key, len(groups[key])) for key in keys]

    with (args.output / "FigS8_gene_intersections.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(("figure_column", "exact_subsets", "intersection_size",
                         "human_ensembl", "gene_symbol", "discovery_direction"))
        for column, key in enumerate(keys, 1):
            name = " | ".join(SUBSETS[i][1] for i in key)
            for gene in groups[key]:
                row = evidence[gene]
                writer.writerow((column, name, len(groups[key]), gene,
                                 row["display_symbol"], row["rebuilt_direction"]))

    render(patterns, labels, args.output)
    union_size = sum(map(len, groups.values()))
    print(json.dumps({
        "members": len(universe),
        "subset_union": union_size,
        "outside_seven": len(universe) - union_size,
        "shared": sum(n for pattern, n in patterns if len(pattern) > 1),
        "patterns": len(patterns),
        "ifn_pair": len(members[0] & members[1]),
        "ifn_pair_only": len(groups[(0, 1)]),
        "ifng_tnf": len(members[1] & members[2]),
        "ifn_up_union": len(members[0] | members[1]),
        "ifn_both_directions": len(sets["IFN-list overlap"]),
        "rtk_microtubule": len(members[5] & members[6]),
        "subset_sizes": [len(group) for group in members],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

~~~~~~~~

### figures/parameters/figure_identifier.json

<!-- source-file {"path":"results/01_discovery/figures/parameters/figure_identifier.json","bytes":286,"sha256":"f8bfaa45aa38b1ebe4c12a898843aa4c6916e4bb28df151b67ec2a200908bbdd"} -->
~~~~~~~~json
{
  "surname": "Liu",
  "format": "{surname} et al. Fig{number}",
  "font": "Arial",
  "font_pt": 12,
  "right_mm": 202,
  "top_mm": 1.5,
  "basis": "User explicitly specified12pt for the upper-right author/figure identifier;Liu et al. previously confirmed",
  "user_confirmed": true
}
~~~~~~~~

### figures/preparation/export_epithelial_pairs.R

<!-- source-file {"path":"results/01_discovery/figures/preparation/export_epithelial_pairs.R","bytes":2024,"sha256":"a8f6ee6edeffc60f52667947ca389fe0d34cb9322ab5c93c90e5ae8706370406"} -->
~~~~~~~~r
args <- commandArgs(trailingOnly=TRUE)
revision <- args[1]
replay <- args[2]
paper <- args[3]
out <- args[4]
dir.create(out, recursive=TRUE, showWarnings=FALSE)

source_lines <- readLines(file.path(replay,"execution/compare_primary_epithelium.R"))
end <- grep("^old <- read.csv",source_lines)
stopifnot(length(end)==1)
eval(parse(text=source_lines[seq_len(end-1)][-c(3,4,5)]))

sets <- list(
  core=read.csv(file.path(replay,"reanalysis/panel_impact/452/core.csv")),
  expanded=read.csv(file.path(paper,"CRRM452_扩展池成员.csv")))
pair_scores <- list()
for (set in names(sets)) {
  core <- sets[[set]]
  for (study in names(objects)) {
    methods <- list(primary=objects[[study]])
    if (study=="GSE309353") methods$culture_profile_mean <- alternate[[study]]
    for (method in names(methods)) {
      x <- methods[[method]]
      md <- x$metadata
      genes <- intersect(core$human_ensembl,rownames(x$z))
      signs <- core$direction_multiplier[match(genes,core$human_ensembl)]
      score <- colMeans(sweep(x$z[genes,,drop=FALSE],1,signs,"*"))
      scores <- aggregate(score,list(stratum=md$stratum,unit_id=md$unit,
         condition=md$condition),mean)
      names(scores)[4] <- "score"
      scores$cohort <- study
      scores$panel <- paste(study,scores$stratum,sep=" ")
      scores$set <- set
      scores$method <- method
      scores$n_measured <- length(genes)
      pair_scores[[length(pair_scores)+1]] <- scores
    }
  }
}
all <- do.call(rbind,pair_scores)
stopifnot(nrow(all)==2*(2*28+6),all$condition %in% c("mock","RSV"))
write.csv(all,file.path(out,"paired_epithelial_scores.csv"),row.names=FALSE)
paired <- reshape(all,idvar=c("set","cohort","stratum","unit_id","method","panel","n_measured"),
                  timevar="condition",direction="wide")
stopifnot(all(is.finite(paired$score.RSV)),all(is.finite(paired$score.mock)))
paired$delta <- paired$score.RSV-paired$score.mock
paired$donor_id <- paired$unit_id
write.csv(paired,file.path(out,"epithelial_paired_changes.csv"),row.names=FALSE)
~~~~~~~~

### figures/preparation/stage_discovery_figures.py

<!-- source-file {"path":"results/01_discovery/figures/preparation/stage_discovery_figures.py","bytes":8875,"sha256":"93648de0421e7d1d0f5c91356429cf4e7580ef6564135d60d8540590b563ccff"} -->
~~~~~~~~python
from pathlib import Path
from shutil import copyfile
import sys

import numpy as np
import pandas as pd


revision, replay, manuscript = map(Path, sys.argv[1:])
layout = revision / "phase16_identifier12pt_20261112"
out = Path.cwd() / "plots/discovery"
tables = out / "tables"
for part in ("figures", "logs", "parameters", "scripts"):
    (out / part).mkdir(parents=True, exist_ok=True)
evidence = manuscript / "分析/Result1"
reanalysis = replay / "reanalysis/panel_impact"
source = reanalysis / "discovery/tables"

panel = pd.read_csv(evidence / "CRRM452_成员与发现证据.tsv", sep="\t")
atlas = pd.read_csv(source / "01_all452_gene_function_atlas.csv")
atlas = atlas.merge(panel, how="left", on=["human_ensembl", "display_symbol"], validate="one_to_one")
assert len(atlas) == 452 and atlas.frozen_direction.eq(atlas.rebuilt_direction).all()
atlas.to_csv(tables / "member_evidence.csv", index=False)

ora = pd.read_csv(source / "04_functional_ORA_all_terms.csv")
keys = ["library", "direction", "term_id"]
for letter, file in (
    ("Fig1C", "17_Figure1_GO_terms.csv"),
    ("Fig1D", "33_Figure1_interpretive_pathways.csv"),
    ("FigS1C", "19_FigureS1_MF_CC_terms.csv"),
):
    prior = pd.read_csv(layout / "tables" / file)
    columns = keys + (["display_label"] if "display_label" in prior else [])
    new = prior[columns].merge(ora, on=keys, how="left", validate="one_to_one")
    assert new.fold_enrichment.notna().all()
    if letter == "Fig1D":
        new.loc[new.term_id.eq("R-HSA-6798695"), "display_label"] = "Granule annotation"
    new.to_csv(tables / f"{letter}_terms.csv", index=False)

edges = pd.read_csv(source / "06_all452_annotation_edges.csv")
annotations = (
    ("IFN-γ", "HALLMARK_INTERFERON_GAMMA_RESPONSE"),
    ("IFN-α", "HALLMARK_INTERFERON_ALPHA_RESPONSE"),
    ("TNF / NF-κB", "HALLMARK_TNFA_SIGNALING_VIA_NFKB"),
    ("Inflammation", "HALLMARK_INFLAMMATORY_RESPONSE"),
    ("TLR cascades", "R-HSA-168898"),
    ("Cytokine activity", "GO:0005125"),
    ("RTK signaling", "GO:0007169"),
    ("Microtubule", "GO:0005874"),
)
matrix = atlas[["human_ensembl", "frozen_direction"]].copy()
for label, term in annotations:
    matrix[label] = matrix.human_ensembl.isin(edges.loc[edges.term_id.eq(term), "human_ensembl"]).astype(int)
assert matrix.frozen_direction.value_counts().to_dict() == {"up": 328, "down": 124}
from scipy.cluster.hierarchy import leaves_list, linkage
matrix = pd.concat([
    block.iloc[leaves_list(linkage(block.iloc[:, 2:].to_numpy(), method="average", metric="euclidean"))]
    for _, block in matrix.groupby("frozen_direction", sort=False)
]).sort_values("frozen_direction", ascending=False, kind="stable")
matrix.to_csv(tables / "FigS1D_annotation_matrix.csv", index=False)

mapping = revision / "phase05_mapping_corrected_reconstruction/mapping"
stage = replay.parent / "cotton_stat1_stat4_recount/reanalysis"
graph = pd.read_csv(mapping / "babelgene22.9_mouse_human_one_to_one.csv")
bridge = pd.read_csv(stage / "orthology/cotton_rat_mouse_gene_bridge.tsv", sep="\t")
mouse_ids = graph.loc[graph.eligible_one_to_one & graph.support_n_max.ge(3)].set_index("human_ensembl").ensembl
cotton_ids = bridge.loc[bridge.passes_primary_score_gap].set_index("mouse_ensembl").cotton_rat_gene_id
assert mouse_ids.index.is_unique and cotton_ids.index.is_unique
examples = pd.read_csv(layout / "tables/34_Figure1_reason_examples.csv")
diag = examples[["gene", "human_ensembl", "contexts", "published_directions"]].copy()
diag["CRRM_member"] = diag.human_ensembl.isin(atlas.human_ensembl)
projections = {
    "A549": diag.human_ensembl,
    "mouse": diag.human_ensembl.map(mouse_ids),
    "cotton_rat": diag.human_ensembl.map(mouse_ids).map(cotton_ids),
}
for model, ids in projections.items():
    new = pd.read_csv(stage / f"de/{model}_edgeR_QLF.tsv.gz", sep="\t").set_index("feature_id")
    universe = pd.read_csv(stage / f"de/{model}_testing_universe.tsv.gz", sep="\t").set_index("feature_id")
    diag[f"{model}_native_gene"] = ids
    fc, q = ids.map(new.logFC), ids.map(new.FDR)
    diag[f"{model}_native_log2FC"], diag[f"{model}_native_FDR"] = fc, q
    diag[f"{model}_evidence_code"] = np.select(
        [ids.isna(), ~ids.isin(universe.index), fc.isna(), q.ge(.05), fc.abs().le(.58), fc.gt(0)],
        ["MAP", "NO_ANNOT", "FILTER", "FDR", "EFFECT", "UP"],
        default="DOWN",
    )
cells = diag[[f"{model}_evidence_code" for model in projections]]
assert (cells.eq("UP").all(axis=1) | cells.eq("DOWN").all(axis=1)).equals(diag.CRRM_member)
diag.to_csv(tables / "Fig1E_Wang_gene_comparison.csv", index=False)

decomp = pd.read_csv(evidence / "原代上皮_配对评分.csv")
decomp.component = decomp.component.replace({
    "IFN_overlap": "IFN-list overlap",
    "Outside_IFN_reference": "Outside IFN reference",
})
decomp.to_csv(tables / "Fig1G_epithelial_estimates.csv", index=False)
exp = pd.read_csv(evidence / "FigS1E_扩展池原代上皮对照.csv")
exp = exp[exp.version.eq("integer_recount")].copy().assign(set="expanded")
full = decomp[decomp.component.eq("CRRM total")].copy().assign(set="core")
effects = pd.concat([full, exp])
effects.to_csv(tables / "FigS1E_core_and_expanded.csv", index=False)
paired = pd.read_csv(tables / "epithelial_paired_changes.csv")
for row in effects.itertuples():
    observed = paired[(paired["set"] == row.set) & paired.cohort.eq(row.cohort)
                      & paired.stratum.eq(row.stratum) & paired.method.eq("primary")]
    assert np.isclose(row.mean_delta, observed.delta.mean(), atol=1e-12)
    assert row.n_measured == observed.n_measured.iloc[0]

copyfile(source / "05_annotation_coverage.csv", tables / "annotation_coverage.csv")
copyfile(layout / "parameters/figure_identifier.json", out / "parameters/figure_identifier.json")
script = (layout / "scripts/01_build_figures.py").read_text()
script = script[:script.index("REV=Path")] + script[script.index("font_manager.findfont"):]
for old, new in {
    "01_all388_gene_function_atlas.csv": "member_evidence.csv",
    "17_Figure1_GO_terms.csv": "Fig1C_terms.csv",
    "33_Figure1_interpretive_pathways.csv": "Fig1D_terms.csv",
    "34_Figure1_reason_examples.csv": "Fig1E_Wang_gene_comparison.csv",
    "15_IFN_component_summary.csv": "Fig1G_epithelial_estimates.csv",
    "05_annotation_coverage.csv": "annotation_coverage.csv",
    "19_FigureS1_MF_CC_terms.csv": "FigS1C_terms.csv",
    "20_FigureS1_all388_function_matrix.csv": "FigS1D_annotation_matrix.csv",
    "Native DE; unique human mapping": "Integer host counts; unique human mapping",
    "388 genes; 280 up / 108 down": "452 genes; 328 up / 124 down",
    "Broad pool: 1,980": "Expanded pool: 2,153",
    "279.5": "327.5",
    "139.5,333.5": "163.5,389.5",
    "280 up": "328 up",
    "108 down": "124 down",
    "79 of 388 in IFN reference; 309 outside": "89 of 452 in IFN reference; 363 outside",
    "[78,1]": "[88,1]",
    "[202,107]": "[240,123]",
    "ax.text(39,1,'78'": "ax.text(44,1,'88'",
    "ax.text(179,1,'202'": "ax.text(208,1,'240'",
    "ax.text(54,0,'107'": "ax.text(62,0,'123'",
    "ax.text(111,0,'+ 1'": "ax.text(129,0,'+ 1'",
    "ax.set_xlim(0,295)": "ax.set_xlim(0,350)",
    "[0,100,200,280]": "[0,100,200,300]",
    "'CRRM388'": "'CRRM total'",
    "'Outside_IFN_reference'": "'Outside IFN reference'",
    "'CRRM 388'": "'CRRM 452'",
    "'Broad 1,980'": "'Expanded 2,153'",
    "pp=pd.read_csv(P7/'tables/11_Figure1_external_paired_scores.csv')": "pp=read('paired_epithelial_scores.csv');pp=pp[(pp['set']=='core')&(pp['method']=='primary')]",
    "ax.set_xlim(0,435)": "ax.set_xlim(0,500)",
    "300,388": "300,452",
    "(of 388)": "(of 452)",
    "ee=pd.read_csv(P7/'tables/12_all_external_effects.csv')": "ee=read('FigS1E_core_and_expanded.csv')",
    "ee.subset==stratum": "ee.stratum==stratum",
    "'priority388'": "'core'",
    "'broad1980'": "'expanded'",
    "nest=pd.read_csv(P6/'tables/05_external_donor_pairs.csv')": "nest=read('epithelial_paired_changes.csv')",
    "ax.set_xlim(0,1.7)": "ax.set_xlim(min(-0.1,ee.CI95_low.min()-.08),max(1.65,ee.CI95_high.max()+.08))",
    "ax.set_xlim(-.08,1.7)": "ax.set_xlim(min(-0.1,decomp[decomp.component.ne('IFN-list overlap')].CI95_low.min()-.05),max(1.65,decomp[decomp.component.ne('IFN-list overlap')].CI95_high.max()+.05))",
    "layout_only=True": "layout_only=False",
    "Single compact figure layout with top-right author/number identifiers built;source values unchanged.": "Exported Figure 1 and Figure S1 from CRRM452.",
}.items():
    script = script.replace(old, new)
script = "\n".join(
    line for line in script.splitlines()
    if not line.startswith(("for sep in", "for y,label in [(0.5,"))
)
script = (script.replace("55,102,43,43", "45,102,53,43")
          .replace("ax.set_xlim(-.08,1.7)", "ax.set_xlim(-.2,1.65)")
          .replace("ax.set_xticks([0,5,10,15])", "ax.set_xticks([0,5,10,15])"))
(out / "scripts/plot.py").write_text(script)
~~~~~~~~

## Analysis and supplementary workflows

### discovery/scripts/audit_cotton_stat1_stat4_recount.py

<!-- source-file {"path":"results/01_discovery/discovery/scripts/audit_cotton_stat1_stat4_recount.py","bytes":9037,"sha256":"a3d887dd495bf597522b3a7f1f80ab26f0bf5a7e641a26b5d3770a6083331875"} -->
~~~~~~~~python
"""Compare split-locus integer counts and the resulting CRRM membership."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

from compare_major2_crrm_membership import (
    MODELS, native_evidence, read_table, summarize, write_table,
)
from recount_cotton_stat1_stat4 import ORIGINAL, REPLACEMENTS, write_json


REVIEW_GENES = {
    'STAT1':'ENSG00000115415',
    'STAT4':'ENSG00000138378',
}


def count_comparison(work, stage, output):
    mat = 'counts/cotton_rat/host_integer_counts.tsv.gz'
    old = pd.read_csv(work/mat,sep='\t',index_col=0)
    new = pd.read_csv(stage/mat,sep='\t',index_col=0)
    assert old.columns.tolist()==new.columns.tolist() and len(new.columns)==24
    assert set(old)-set(new)==set() and old.shape[0]+1==new.shape[0]
    assert set(new.index)-set(old.index)==set(REPLACEMENTS)
    assert set(old.index)-set(new.index)=={ORIGINAL}
    shared=old.index.drop(ORIGINAL)
    delta=new.loc[shared,old.columns]-old.loc[shared,old.columns]
    meta=pd.read_csv(stage/'inputs/discovery_libraries.tsv',sep='\t').set_index('gsm')
    old_norm=pd.read_csv(work/'reanalysis/de/cotton_rat_sample_qc.tsv',sep='\t').set_index('gsm')
    new_norm=pd.read_csv(stage/'reanalysis/de/cotton_rat_sample_qc.tsv',sep='\t').set_index('gsm')
    counts=pd.DataFrame({'old_composite_integer_count':old.loc[ORIGINAL],
                         'Stat1_integer_count':new.loc[REPLACEMENTS[0]],
                         'Stat4_integer_count':new.loc[REPLACEMENTS[1]]})
    counts.index.name='library'
    counts['group']=meta.loc[counts.index,'group']
    counts['run']=meta.loc[counts.index,'run_accession']
    counts['split_sum_minus_old_composite']=counts.Stat1_integer_count+counts.Stat4_integer_count-counts.old_composite_integer_count
    counts['n_other_genes_with_changed_counts']=delta.ne(0).sum()
    counts['max_absolute_count_change_other_genes']=delta.abs().max()
    for short,norm,source in [('old_composite',old_norm,'old_composite_integer_count'),
                              ('Stat1',new_norm,'Stat1_integer_count'),
                              ('Stat4',new_norm,'Stat4_integer_count')]:
        effective=norm.loc[counts.index,'filtered_library_size']*norm.loc[counts.index,'TMM_factor']
        counts[short+'_normalized_CPM']=1.e6*counts[source]/effective
    counts.reset_index().to_csv(output/'stat1_stat4_sample_counts.tsv',sep='\t',index=False)
    run_checks=[]
    for r in counts.reset_index().itertuples(index=False):
        other_path=work/'counts/cotton_rat'/r.run/'qc.json'
        split_path=stage/'counts/cotton_rat'/r.run/'qc.json'
        old_qc=json.loads(other_path.read_text())
        new_qc=json.loads(split_path.read_text())
        assert new_qc['input_md5']==old_qc['input_md5'] and new_qc['input_fragments']==old_qc['input_fragments']
        run_checks.append(dict(run=r.run,
                               uniquely_mapped_fragment_change=new_qc['uniquely_mapped_fragments']-old_qc['uniquely_mapped_fragments']))
    qc=dict(samples=len(counts),old_counted_genes=len(old),new_counted_genes=len(new),
            split_sum_matches_composite_in=int(counts.split_sum_minus_old_composite.eq(0).sum()),
            max_absolute_split_count_sum_difference=int(counts.split_sum_minus_old_composite.abs().max()),
            unaffected_gene_rows_with_changed_counts=int(delta.ne(0).any(axis=1).sum()),
            max_absolute_count_change_other_genes=int(delta.abs().max().max()),
            max_absolute_change_in_uniquely_mapped_fragments=max(abs(x['uniquely_mapped_fragment_change']) for x in run_checks))
    return counts, qc, run_checks


def compare_membership(work, atlas, output):
    prior = {g['human_ensembl']:g['rebuilt_direction'] for g in
             read_table(work/'reanalysis/results/rebuilt_CRRM.tsv')}
    current = {g['human_ensembl']:g['rebuilt_direction'] for g in read_table(output/'rebuilt_CRRM.tsv')}
    assert len(prior)==451
    source=atlas/'revisions/crrm_revision_20261111/phase05_mapping_corrected_reconstruction'
    graph=read_table(source/'mapping/babelgene22.9_mouse_human_one_to_one.csv')
    symbols={r['human_ensembl']:r['display_symbol']
             for r in read_table(source/'construction/experimental_consensus/all_mapped_gene_evidence.csv')}
    ids=prior.keys() | current.keys()
    rows=[]
    for ident in sorted(ids):
        old,new=prior.get(ident,''),current.get(ident,'')
        status='added' if not old else 'removed' if not new else 'direction_changed' if old!=new else 'retained'
        rows.append(dict(human_ensembl=ident,display_symbol=symbols.get(ident,''),
                         previous_451_direction=old,split_recount_direction=new,status=status))
    write_table(output/'split_recount_vs_451.tsv',rows)
    return prior,current,graph,[r for r in rows if r['status']!='retained']


def gene_evidence(stage, graph, panel):
    b=read_table(stage/'reanalysis/orthology/cotton_rat_mouse_gene_bridge.tsv')
    ct={r['mouse_ensembl']:r['cotton_rat_gene_id'] for r in b if r['cotton_rat_gene_id'] in REPLACEMENTS}
    hm={r['human_ensembl']:r['ensembl'] for r in graph}
    params=dict(fdr=.05,abs_logFC=.58)
    stats,_=native_evidence(stage/'reanalysis/de',params)
    rows=[]
    for symbol,human in REVIEW_GENES.items():
        mouse=hm.get(human,'')
        ids=(human,mouse,ct.get(mouse,''))
        for model,native in zip(MODELS,ids):
            result=stats[model].get(native)
            rows.append(dict(symbol=symbol,human_ensembl=human,model=model,native_gene=native,
                             tested=result is not None,log2FC=None if result is None else result[0],
                             FDR=None if result is None else result[1],
                             passes_original_thresholds=None if result is None else result[2],
                             split_recount_CRRM_direction=panel.get(human,'')))
    return rows


def verify_non_cotton_models(work, stage):
    result = {}
    for model in ('A549','mouse'):
        file = f'{model}_edgeR_QLF.tsv.gz'
        source = pd.read_csv(work/'reanalysis/de'/file,sep='\t').set_index('feature_id')
        current = pd.read_csv(stage/'reanalysis/de'/file,sep='\t').set_index('feature_id')
        assert source.index.equals(current.index)
        assert source.passes_original_thresholds.equals(current.passes_original_thresholds)
        columns = ['logFC','FDR']
        np.testing.assert_allclose(source[columns],current[columns],rtol=1e-8,atol=1e-10)
        result[model] = {
            'genes':len(source),
            'max_abs_log2FC_change':float((source.logFC-current.logFC).abs().max()),
            'max_abs_FDR_change':float((source.FDR-current.FDR).abs().max()),
        }
    return result


def compare_orthology(work, stage):
    table = 'reanalysis/orthology/cotton_rat_mouse_gene_bridge.tsv'
    prior, current = ({r['cotton_rat_gene_id']:r for r in read_table(root/table)}
                      for root in (work,stage))
    shared = prior.keys() & current.keys()
    fields = ('mouse_ensembl','passes_primary_score_gap')
    different = sorted(g for g in shared if any(prior[g][f]!=current[g][f] for f in fields))
    return {
        'previous_pairs': len(prior),
        'split_recount_pairs': len(current),
        'added_cotton_loci': sorted(current.keys()-prior.keys()),
        'lost_cotton_loci': sorted(prior.keys()-current.keys()),
        'shared_cotton_loci_with_changed_mouse_partner_or_gate': different,
    }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work',type=Path)
    parser.add_argument('atlas',type=Path)
    args=parser.parse_args()
    work,atlas=args.work.resolve(),args.atlas.resolve()
    stage=work/'reanalysis/cotton_stat1_stat4_recount'
    output=stage/'reanalysis/results'
    summarize(stage,atlas)
    replay = verify_non_cotton_models(work,stage)
    counts, qc, run_checks=count_comparison(work,stage,output)
    old,new,graph,changes=compare_membership(work,atlas,output)
    evidence=gene_evidence(stage,graph,new)
    write_table(output/'stat1_stat4_discovery_evidence.tsv',evidence)
    summary=dict(count_validation=qc, whole_library_alignment_checks=run_checks,
                 other_discovery_model_replay=replay,
                 orthology_comparison=compare_orthology(work,stage),
                 previous_members=len(old),split_recount_members=len(new),
                 upregulated=sum(s=='up' for s in new.values()),
                 downregulated=sum(s=='down' for s in new.values()),
                 membership_changes=changes,
                 gene_evidence=evidence,
                 normalized_CPM_medians_by_group=counts.groupby('group')[
                     ['Stat1_normalized_CPM','Stat4_normalized_CPM']].median().to_dict(orient='index'))
    write_json(output/'STAT1_STAT4_recount_summary.json',summary)
    print(json.dumps({k:v for k,v in summary.items() if k!='whole_library_alignment_checks'},indent=2),flush=True)


if __name__=='__main__':
    main()
~~~~~~~~

### discovery/scripts/build_cotton_rat_ncbi_reference.py

<!-- source-file {"path":"results/01_discovery/discovery/scripts/build_cotton_rat_ncbi_reference.py","bytes":6663,"sha256":"f5bcc7ff2bdc417508492c10e4eeb92255be654d4cdf7f77e6d933866bbfcd20"} -->
~~~~~~~~python
"""Build the HispidOSU host index and document its relationship to the source gene IDs."""

import argparse
import csv
import fcntl
import gzip
import json
import math
import re
import subprocess
import tempfile
from pathlib import Path

from download_reads import md5
from host_recount import SJDB_OVERHANG, STAR, stage_reference, star_run


ACCESSION = 'GCA_041721565.1'
ASSEMBLY = f'{ACCESSION}_HispidOSU'
FTP = f'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/041/721/565/{ASSEMBLY}/'
GENE_ID = re.compile(r'\bgene_id "([^"]+)"')


def verified_archive(directory, suffix):
    archive = directory / f'{ASSEMBLY}_{suffix}'
    with (directory / 'md5checksums.txt').open() as handle:
        entries = (line.split() for line in handle if line.strip())
        checksums = {name.removeprefix('./'): checksum for checksum, name in entries}
    digest = md5(archive)
    if digest != checksums[archive.name]:
        raise ValueError(f'{archive.name} failed the published NCBI MD5 check')
    return archive, {'url': FTP + archive.name, 'md5': digest, 'bytes': archive.stat().st_size}


def expected_sequences(assembly_report):
    with assembly_report.open() as handle:
        rows = csv.reader((line for line in handle if not line.startswith('#')), delimiter='\t')
        return {row[4]: int(row[8]) for row in rows if row}


def validate_annotation(gtf, lengths):
    annotated_loci = {}
    exons = 0
    with gtf.open() as handle:
        for record in csv.reader((line for line in handle if not line.startswith('#')), delimiter='\t'):
            if not record or record[2] != 'exon':
                continue
            seqid, _, _, begin, end, _, strand, _, attributes = record
            match = GENE_ID.search(attributes)
            if match is None or not 1 <= int(begin) <= int(end) <= lengths.get(seqid, 0):
                raise ValueError(f'Invalid exon in {gtf.name} at {seqid}:{begin}-{end}')
            gene = match[1]
            if annotated_loci.setdefault(gene, (seqid, strand)) != (seqid, strand):
                raise ValueError(f'Gene ID has incompatible loci: {gene}')
            exons += 1
    if not annotated_loci:
        raise ValueError(f'No exon gene IDs found in {gtf.name}')
    return set(annotated_loci), exons


def build(work, original_counts, threads):
    root = work / 'references' / f'cotton_rat_ncbi_{ACCESSION}'
    index = root / 'STAR'
    with (root / 'build.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (index / 'complete.json').is_file():
            print(f'Existing reference index: {index}', flush=True)
            return

        fasta_archive, fasta_source = verified_archive(root, 'genomic.fna.gz')
        gtf_archive, gtf_source = verified_archive(root, 'genomic.gtf.gz')
        assembly_report, assembly_report_source = verified_archive(root, 'assembly_report.txt')
        lengths = expected_sequences(assembly_report)
        files = root / 'index_inputs'
        files.mkdir(exist_ok=True)
        fasta = stage_reference(fasta_archive, files / 'assembly.fa')
        gtf = stage_reference(gtf_archive, files / 'annotation.gtf')
        subprocess.run(['samtools', 'faidx', str(fasta)], check=True)
        with fasta.with_suffix('.fa.fai').open() as handle:
            observed = {row[0]: int(row[1]) for row in csv.reader(handle, delimiter='\t')}
        if observed != lengths:
            raise ValueError('FASTA sequences and lengths differ from the NCBI assembly report')
        gene_ids, exon_count = validate_annotation(gtf, lengths)
        with gzip.open(original_counts, 'rt') as handle:
            original_ids = {row['GeneID'] for row in csv.DictReader(handle, delimiter='\t')}
        star_version = subprocess.check_output([STAR, '--version'], text=True).strip()
        if star_version != '2.7.4a':
            raise ValueError(f'Unexpected STAR version: {star_version}')
        mean_sequence_length = sum(lengths.values()) / len(lengths)
        chr_bin_bits = min(18, int(math.log2(max(mean_sequence_length, SJDB_OVERHANG + 1))))
        print(f'Validated {len(lengths)} sequences, {len(gene_ids)} genes and {exon_count} exons', flush=True)

        staging = Path(tempfile.mkdtemp(prefix='STAR_build_', dir=root))
        command = [
            STAR, '--runMode', 'genomeGenerate', '--runThreadN', str(threads),
            '--genomeDir', str(staging), '--genomeFastaFiles', str(fasta),
            '--sjdbGTFfile', str(gtf), '--sjdbOverhang', str(SJDB_OVERHANG),
            '--genomeChrBinNbits', str(chr_bin_bits), '--limitGenomeGenerateRAM', '45000000000',
            '--outFileNamePrefix', str(staging) + '/',
        ]
        star_run(command, work / 'logs' / 'index_cotton_rat_ncbi.log')
        for name in ('Genome', 'SA', 'SAindex', 'genomeParameters.txt', 'geneInfo.tab'):
            if (staging / name).stat().st_size == 0:
                raise ValueError(f'STAR wrote an empty index component: {name}')
        with (staging / 'geneInfo.tab').open() as handle:
            indexed_count = int(next(handle))
            indexed_genes = {line.split('\t', 1)[0] for line in handle}
        if indexed_count != len(gene_ids) or indexed_genes != gene_ids:
            raise ValueError('STAR indexed gene IDs differ from the validated annotation')
        receipt = {
            'assembly': 'HispidOSU',
            'assembly_accession': ACCESSION,
            'fasta': fasta_source,
            'gtf': gtf_source,
            'assembly_report': assembly_report_source,
            'sequence_count': len(lengths),
            'genome_bp': sum(lengths.values()),
            'annotated_exons': exon_count,
            'indexed_genes': len(indexed_genes),
            'source_counts': str(original_counts),
            'source_gene_ids': len(original_ids),
            'direct_source_gene_id_matches': len(indexed_genes & original_ids),
            'star_version': star_version,
            'sjdb_overhang': SJDB_OVERHANG,
            'genome_chr_bin_nbits': chr_bin_bits,
            'build_command': command,
        }
        (staging / 'complete.json').write_text(json.dumps(receipt, indent=2) + '\n')
        staging.rename(index)
        print(f'Completed reference index: {index}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--original-counts', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=12)
    args = parser.parse_args()
    build(args.work.resolve(), args.original_counts.resolve(), args.threads)


if __name__ == '__main__':
    main()
~~~~~~~~

### discovery/scripts/build_major2_cotton_rat_gene_bridge.py

<!-- source-file {"path":"results/01_discovery/discovery/scripts/build_major2_cotton_rat_gene_bridge.py","bytes":7688,"sha256":"7d2cf2f90b531e9696c58f0c1f61653280e775525037c7683b2eae2a61d62002"} -->
~~~~~~~~python
"""Map cotton-rat coding loci to Ensembl 102 mouse loci by reciprocal protein hits."""

import argparse
import csv
import gzip
import json
import os
import re
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import unquote


DIAMOND = Path(os.environ.get('CRRM_DIAMOND_BIN','diamond'))
MIN_COVERAGE = 70
MAX_EVALUE = '1e-10'
MIN_RELATIVE_SCORE_GAP = 0.05


def protein_gene_links(gff):
    links = defaultdict(set)
    with gzip.open(gff, 'rt') as handle:
        for line in handle:
            if '\tCDS\t' not in line:
                continue
            fields = line.rstrip().split('\t')
            attributes = {k: unquote(v) for k, v in
                          (part.split('=', 1) for part in fields[8].split(';') if '=' in part)}
            if attributes.get('protein_id') and attributes.get('locus_tag'):
                links[attributes['protein_id']].add(attributes['locus_tag'])
    return {protein: next(iter(genes)) for protein, genes in links.items() if len(genes) == 1}


def annotated_fasta(source, target, cotton_links=None):
    links = {}
    with gzip.open(source, 'rt') as handle, target.open('w') as out:
        write_sequence = False
        for line in handle:
            if not line.startswith('>'):
                if write_sequence:
                    out.write(line)
                continue
            protein = line[1:].split()[0]
            if cotton_links is None:
                match = re.search(r'\bgene:(ENSMUSG\d+)', line)
                gene = match.group(1) if match else None
            else:
                gene = cotton_links.get(protein)
            write_sequence = gene is not None
            if write_sequence:
                if protein in links:
                    raise ValueError(f'Duplicate peptide accession {protein} in {source}')
                links[protein] = gene
                out.write(f'>{protein}\n')
    if not links:
        raise ValueError(f'No peptide-to-gene links from {source}')
    return links


def search(query, database, output, threads):
    partial = output.with_suffix('.tsv.part')
    command = [str(DIAMOND), 'blastp', '--db', str(database), '--query', str(query),
               '--out', str(partial), '--threads', str(threads), '--sensitive', '--ignore-warnings',
               '--evalue', MAX_EVALUE, '--query-cover', str(MIN_COVERAGE),
               '--subject-cover', str(MIN_COVERAGE), '--max-target-seqs', '0',
               '--outfmt', '6', 'qseqid', 'sseqid', 'evalue', 'bitscore', 'pident']
    with output.with_suffix('.log').open('w') as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    partial.replace(output)


def gene_best_hits(path, query_links, target_links):
    pairs = defaultdict(dict)
    with path.open() as handle:
        for query, subject, evalue, bits, pident in csv.reader(handle, delimiter='\t'):
            source, target = query_links[query], target_links[subject]
            score = (float(bits), -float(evalue), float(pident))
            options = pairs[source]
            if target not in options or score > options[target]:
                options[target] = score
    best = {}
    for query, hits in pairs.items():
        ranked = sorted(hits.items(), key=lambda item: (-item[1][0], item[0]))
        top_gene, score = ranked[0]
        runner = ranked[1][1][0] if len(ranked) > 1 else None
        gap = (score[0] - runner) / score[0] if runner is not None else 1.0
        best[query] = (top_gene, score, gap)
    return best


def reciprocal(cotton_best, mouse_best):
    for cotton, (mouse, score, cotton_gap) in sorted(cotton_best.items()):
        reverse = mouse_best.get(mouse)
        if reverse is None or reverse[0] != cotton or min(cotton_gap, reverse[2]) <= 0:
            continue
        yield {
            'cotton_rat_gene_id': cotton,
            'mouse_ensembl': mouse,
            'cotton_to_mouse_bitscore': score[0],
            'mouse_to_cotton_bitscore': reverse[1][0],
            'cotton_to_mouse_identity_pct': score[2],
            'mouse_to_cotton_identity_pct': reverse[1][2],
            'cotton_best_vs_second_gap': cotton_gap,
            'mouse_best_vs_second_gap': reverse[2],
            'passes_primary_score_gap': min(cotton_gap, reverse[2]) >= MIN_RELATIVE_SCORE_GAP,
        }


def build(work, threads):
    root = work / 'reanalysis' / 'orthology'
    root.mkdir(parents=True, exist_ok=True)
    reference = work / 'references' / 'cotton_rat_ncbi_GCA_041721565.1'
    sources = json.loads((work / 'references' / 'host_orthology_inputs' / 'download_sources.json').read_text())
    cotton_gff = reference / 'GCA_041721565.1_HispidOSU_genomic.gff.gz'
    proteins = [
        Path(sources['cotton_rat']['path']),
        Path(sources['mouse']['path']),
    ]
    staged = [root / 'cotton_rat_proteins.fa', root / 'mouse_proteins.fa']
    databases = [path.with_suffix('.dmnd') for path in staged]
    links = [
        annotated_fasta(proteins[0], staged[0], protein_gene_links(cotton_gff)),
        annotated_fasta(proteins[1], staged[1]),
    ]
    print('Linked peptides and native coding loci:', [(len(link), len(set(link.values()))) for link in links], flush=True)
    # These are verified peptide releases. Short compositionally simple peptides
    # can trigger DIAMOND's heuristic warning about a nucleotide-like input.
    for fasta, database in zip(staged, databases):
        subprocess.run([str(DIAMOND), 'makedb', '--in', str(fasta), '--db', str(database),
                        '--threads', str(threads), '--ignore-warnings'], check=True)

    alignments = [root / 'cotton_rat_to_mouse.tsv', root / 'mouse_to_cotton_rat.tsv']
    with ThreadPoolExecutor(max_workers=2) as pool:
        tasks = [pool.submit(search, staged[i], databases[1 - i], alignments[i], threads) for i in range(2)]
        for task in tasks:
            task.result()

    options = [gene_best_hits(alignments[i], links[i], links[1 - i]) for i in range(2)]
    rows = list(reciprocal(*options))
    if not rows:
        raise ValueError('No unique reciprocal coding-locus matches')
    bridge = root / 'cotton_rat_mouse_gene_bridge.tsv'
    partial = bridge.with_suffix('.tsv.part')
    with partial.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    partial.replace(bridge)
    audit = {
        'method': 'Reciprocal unique best protein bit scores, collapsed to gene loci over all annotated isoforms',
        'minimum_coverage_pct_for_each_protein': MIN_COVERAGE,
        'maximum_evalue': float(MAX_EVALUE),
        'minimum_primary_best_over_runner_up_relative_gap': MIN_RELATIVE_SCORE_GAP,
        'sensitivity_rule': 'Retain unique reciprocal best hits with any strictly positive score gap',
        'reciprocal_unique_gene_pairs': len(rows),
        'primary_gene_pairs': sum(row['passes_primary_score_gap'] for row in rows),
        'software': subprocess.check_output([str(DIAMOND), 'version'], text=True).strip(),
        'sources': sources,
        'cotton_rat_gff': str(cotton_gff),
        'bridge': str(bridge),
    }
    (root / 'bridge_summary.json').write_text(json.dumps(audit, indent=2) + '\n')
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=20)
    args = parser.parse_args()
    build(args.work.resolve(), args.threads)
~~~~~~~~

### discovery/scripts/compare_major2_crrm_membership.py

<!-- source-file {"path":"results/01_discovery/discovery/scripts/compare_major2_crrm_membership.py","bytes":15514,"sha256":"8942f772dd3bd02231e8a28d3c4d4a09d39ba926c3e6f4d237c27482e2b1f201"} -->
~~~~~~~~python
"""Reconstruct the three-model CRRM and compare it to the submitted frozen sets."""

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile


MODELS = ('A549', 'mouse', 'cotton_rat')
XLSX_NS = {'s': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}


def read_table(path):
    opener = gzip.open if path.suffix == '.gz' else open
    delimiter = ',' if path.suffix == '.csv' else '\t'
    with opener(path, 'rt', encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def write_table(path, rows):
    if not rows:
        raise ValueError(f'No rows for {path}')
    partial = path.with_suffix(path.suffix + '.part')
    with partial.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    partial.replace(path)


def yes(value):
    return str(value).strip().lower() in {'true', 't', '1'}


def direction(value):
    return 'up' if value > 0 else 'down' if value < 0 else 'zero'


def canonical_direction(value):
    value = value.strip().lower()
    if value in {'up', 'upregulated', 'up-regulated'}:
        return 'up'
    if value in {'down', 'downregulated', 'down-regulated'}:
        return 'down'
    raise ValueError(f'Unrecognized frozen direction {value!r}')


def submitted_directions(path):
    with ZipFile(path) as workbook:
        sheet = ElementTree.fromstring(workbook.read('xl/worksheets/sheet1.xml'))
        strings = []
        if 'xl/sharedStrings.xml' in workbook.namelist():
            shared = ElementTree.fromstring(workbook.read('xl/sharedStrings.xml'))
            strings = [''.join(t.text or '' for t in entry.findall('.//s:t', XLSX_NS))
                       for entry in shared.findall('s:si', XLSX_NS)]
    items = {}
    for row in sheet.findall('.//s:sheetData/s:row', XLSX_NS):
        fields = {}
        for cell in row.findall('s:c', XLSX_NS):
            column = re.match(r'[A-Z]+', cell.attrib['r']).group()
            value = cell.findtext('s:v', default='', namespaces=XLSX_NS)
            if cell.attrib.get('t') == 's' and value:
                value = strings[int(value)]
            elif cell.attrib.get('t') == 'inlineStr':
                value = ''.join(t.text or '' for t in cell.findall('.//s:t', XLSX_NS))
            fields[column] = value
        ident = fields.get('B', '')
        if re.fullmatch(r'ENSG\d+', ident):
            if ident in items:
                raise ValueError(f'Duplicate submitted gene ID in {path}: {ident}')
            items[ident] = canonical_direction(fields['C'])
    return items


def full_projected_sets(atlas, baseline_directory, thresholds):
    previous_file = baseline_directory / 'construction' / 'experimental_consensus' / 'all_mapped_gene_evidence.csv'
    old_results = {row['human_ensembl']: row for row in read_table(previous_file)}
    tested = {human for human, row in old_results.items()
              if all(yes(row[f'{model}_mapped_and_tested']) for model in MODELS)}
    membership = {}
    for human in sorted(tested):
        row = old_results[human]
        effects = tuple(float(row[f'{model}_log2FC']) for model in MODELS)
        fdrs = tuple(float(row[f'{model}_FDR']) for model in MODELS)
        signs = {direction(x) for x in effects}
        if (len(signs) == 1 and all(abs(x) > thresholds['abs_logFC'] for x in effects)
                and all(q < thresholds['fdr'] for q in fdrs)):
            membership[human] = next(iter(signs))

    frozen = {row['human_ensembl']: row for row in
              read_table(baseline_directory / 'tables' / '04_CRRM_v2_priority388_members.csv')}
    frozen_signs = {human: canonical_direction(row['frozen_direction']) for human, row in frozen.items()}
    table_s1 = atlas / '当前稿件' / '补充表' / 'TableS1_388基因与功能.xlsx'
    table_s9 = atlas / 'resubmit' / 'TableS9_25基因颗粒定位证据.xlsx'
    if len(tested) != 8607 or len(frozen_signs) != 388 or membership != frozen_signs:
        raise ValueError('The archived original model evidence did not reconstruct the submitted 388-gene module')
    if submitted_directions(table_s1) != frozen_signs:
        raise ValueError('Frozen gene IDs or directions differ from the submitted Table S1A')

    annotated = submitted_directions(table_s9)
    atlas_annotation = (baseline_directory.parent / 'phase10_functional_comparison_20261112' /
                        'tables' / '06_all388_annotation_edges.csv')
    subgroup = {row['human_ensembl'] for row in read_table(atlas_annotation)
                if row['library'] == 'Reactome98' and row['term_id'] == 'R-HSA-6798695'
                and row['direction'] == 'up'}
    if (len(annotated) != 25 or set(annotated) != subgroup
            or any(frozen_signs.get(human) != sign for human, sign in annotated.items())):
        raise ValueError('The original 25 annotated members did not agree with Table S9')
    return tested, frozen_signs, set(annotated), old_results


def native_evidence(directory, thresholds):
    stats = {}
    admitted = {}
    for model in MODELS:
        res = read_table(directory / f'{model}_edgeR_QLF.tsv.gz')
        universe = read_table(directory / f'{model}_testing_universe.tsv.gz')
        evidence = {}
        for row in res:
            effect, q = float(row['logFC']), float(row['FDR'])
            passes = q < thresholds['fdr'] and abs(effect) > thresholds['abs_logFC']
            if passes != yes(row['passes_original_thresholds']):
                raise ValueError(f'Inconsistent threshold at {model} feature {row["feature_id"]}')
            evidence[row['feature_id']] = (effect, q, passes)
        if len(evidence) != len(res) or set(evidence) != {r['feature_id'] for r in universe if yes(r['tested'])}:
            raise ValueError(f'Model evidence and expression-filter file differ for {model}')
        stats[model] = evidence
        admitted[model] = {r['feature_id'] for r in universe if yes(r['admitted_to_filter'])}
    return stats, admitted


def one_to_one_map(pairs, name):
    result = dict(pairs)
    if len(result) != len(pairs) or len(set(result.values())) != len(pairs):
        raise ValueError(f'Nonunique gene projection in {name}')
    return result


def project_models(graph, bridge, admitted, primary):
    human = {gene: gene for gene in admitted['A549']}
    mouse = one_to_one_map([(r['human_ensembl'], r['ensembl']) for r in graph
                            if r['ensembl'] in admitted['mouse']], 'frozen mouse-to-human table')
    cotton_to_mouse = one_to_one_map([
        (r['mouse_ensembl'], r['cotton_rat_gene_id']) for r in bridge
        if r['cotton_rat_gene_id'] in admitted['cotton_rat'] and
        (not primary or yes(r['passes_primary_score_gap']))
    ], 'cotton-rat-to-mouse protein bridge')
    cotton = {h: cotton_to_mouse[m] for h, m in mouse.items() if m in cotton_to_mouse}
    return dict(A549=human, mouse=mouse, cotton_rat=cotton)


def new_membership(projection, stats):
    tested_by_model = {
        model: {human for human, native in projection[model].items() if native in stats[model]}
        for model in MODELS
    }
    tested = set.intersection(*tested_by_model.values())
    results = {}
    for human in sorted(tested):
        effects = [stats[model][projection[model][human]] for model in MODELS]
        signs = {direction(row[0]) for row in effects}
        if len(signs) == 1 and all(row[2] for row in effects):
            results[human] = next(iter(signs))
    return tested, tested_by_model, results


def compare_gene(human, old_sign, projection, stats, historical, subgroup):
    original = historical[human]
    row = {
        'human_ensembl': human,
        'gene_symbol': original['display_symbol'],
        'frozen_direction': old_sign,
        'original_25_gene_subset': human in subgroup,
    }
    states = []
    for model in MODELS:
        feature = projection[model].get(human)
        new = stats[model].get(feature)
        if feature is None:
            state = 'no_eligible_projection_or_annotation'
        elif new is None:
            state = 'expression_filtered'
        elif direction(new[0]) != old_sign:
            state = 'zero_or_different_direction'
        elif not new[2]:
            state = 'same_direction_below_threshold'
        else:
            state = 'same_direction_passes_thresholds'
        states.append(state)
        row.update({
            f'{model}_status': state,
            f'{model}_old_log2FC': original[f'{model}_log2FC'],
            f'{model}_old_FDR': original[f'{model}_FDR'],
            f'{model}_new_native_gene': feature,
            f'{model}_new_log2FC': new[0] if new else None,
            f'{model}_new_FDR': new[1] if new else None,
            f'{model}_new_direction': direction(new[0]) if new else None,
            f'{model}_new_thresholds_met': new[2] if new else None,
        })
    priority = ('no_eligible_projection_or_annotation', 'expression_filtered',
                'zero_or_different_direction', 'same_direction_below_threshold')
    row['comparison_status'] = next((state for state in priority if state in states), 'retained_original_direction')
    return row


def census(rows):
    status = Counter(r['comparison_status'] for r in rows)
    retained = status['retained_original_direction']
    threshold_loss = status['same_direction_below_threshold']
    expression_loss = status['expression_filtered']
    mapping_loss = status['no_eligible_projection_or_annotation']
    discordant = status['zero_or_different_direction']
    return dict(
        original_size=len(rows),
        all_three_testable=retained + threshold_loss + discordant,
        all_three_same_original_direction=retained + threshold_loss,
        all_three_same_direction_and_thresholds=retained,
        same_direction_but_thresholds_failed=threshold_loss,
        testable_but_direction_differs=discordant,
        expression_filter_loss=expression_loss,
        annotation_or_mapping_loss=mapping_loss,
    )


def evaluate(graph, bridge, admitted, stats, historical, original_tested, frozen, subset, primary):
    projection = project_models(graph, bridge, admitted, primary)
    tested, tested_by_model, membership = new_membership(projection, stats)
    rows = [compare_gene(h, d, projection, stats, historical, subset) for h, d in frozen.items()]
    small = [row for row in rows if row['original_25_gene_subset']]
    overlap = set(frozen) & set(membership)
    shared_universe = original_tested & tested
    union = set(frozen) | set(membership)
    if sum(membership[h] == frozen[h] for h in overlap) != census(rows)['all_three_same_direction_and_thresholds']:
        raise ValueError('The frozen retention categories and the rederived membership disagree')
    named_rows = [
        dict(human_ensembl=human, rebuilt_direction=sign, original_member=human in frozen,
             original_direction=frozen.get(human), previously_testable_in_all_three=human in original_tested,
             **{f'{model}_native_gene': projection[model][human] for model in MODELS},
             **{f'{model}_log2FC': stats[model][projection[model][human]][0] for model in MODELS},
             **{f'{model}_FDR': stats[model][projection[model][human]][1] for model in MODELS})
        for human, sign in membership.items()
    ]
    return dict(
        summary=dict(
            model_eligible_mappings={model: len(projection[model]) for model in MODELS},
            model_mapped_and_tested={model: len(tested_by_model[model]) for model in MODELS},
            rebuilt_genes_tested_in_all_three=len(tested),
            tested_in_all_three_in_both_analyses=len(shared_universe),
            rebuilt_size=len(membership),
            rebuilt_up=sum(sign == 'up' for sign in membership.values()),
            rebuilt_down=sum(sign == 'down' for sign in membership.values()),
            overlap_ignoring_direction=len(overlap),
            shared_with_reversed_frozen_direction=sum(membership[h] != frozen[h] for h in overlap),
            new_members=len(set(membership) - set(frozen)),
            new_members_already_testable_in_original=len((set(membership) - set(frozen)) & original_tested),
            jaccard=len(overlap) / len(union),
            jaccard_within_shared_testing_universe=len(overlap) / len(union & shared_universe),
            original_388=census(rows), original_25=census(small),
        ),
        frozen=rows, subset=small, rebuilt=named_rows,
    )


def summarize(work, atlas):
    version = 'crrm_revision_20261111'
    baseline = atlas / 'revisions' / version / 'phase05_mapping_corrected_reconstruction'
    config = baseline / 'parameters' / 'experimental_consensus_v2.json'
    params = json.loads(config.read_text())
    thresholds = dict(fdr=params['per_family_q_lt'], abs_logFC=params['per_family_abs_log2FC_gt'])
    original_tested, frozen, subset, original_results = full_projected_sets(atlas, baseline, thresholds)
    de = work / 'reanalysis' / 'de'
    mapping = work / 'reanalysis' / 'orthology'
    graph_path = baseline / 'mapping' / 'babelgene22.9_mouse_human_one_to_one.csv'
    graph = read_table(graph_path)
    if not all(yes(row['eligible_one_to_one']) and float(row['support_n_max']) >= 3 for row in graph):
        raise ValueError('Unexpected links in the frozen mouse-human table')
    bridge_path = mapping / 'cotton_rat_mouse_gene_bridge.tsv'
    bridge = read_table(bridge_path)
    stats, admitted = native_evidence(de, thresholds)

    arguments = (graph, bridge, admitted, stats, original_results, original_tested, frozen, subset)
    primary = evaluate(*arguments, primary=True)
    sensitivity = evaluate(*arguments, primary=False)
    if not {row['human_ensembl'] for row in primary['rebuilt']} <= {row['human_ensembl'] for row in sensitivity['rebuilt']}:
        raise ValueError('The score-margin sensitivity set unexpectedly changed a primary mapping')

    output = work / 'reanalysis' / 'results'
    output.mkdir(exist_ok=True)
    write_table(output / 'frozen_388_retention.tsv', primary['frozen'])
    write_table(output / 'frozen_25_retention.tsv', primary['subset'])
    write_table(output / 'rebuilt_CRRM.tsv', primary['rebuilt'])
    configurations = dict(primary=primary['summary'], score_gap_sensitivity=sensitivity['summary'])
    report = dict(
        original_tested_in_all_three=len(original_tested),
        original_thresholds=dict(FDR_lt=thresholds['fdr'], absolute_log2FC_gt=thresholds['abs_logFC']),
        original_membership_replayed_and_verified=True,
        comparison_uses_unchanged_within_species_DE_and_selection_rules=True,
        cotton_rat_new_annotation_bridge=json.loads((mapping / 'bridge_summary.json').read_text()),
        frozen_mouse_human_table_sha256=hashlib.sha256(graph_path.read_bytes()).hexdigest(),
        **configurations,
    )
    (output / 'major2_crrm_comparison.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(configurations, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--atlas', type=Path, required=True)
    args = parser.parse_args()
    summarize(args.work.resolve(), args.atlas.resolve())
~~~~~~~~

### discovery/scripts/download_reads.py

<!-- source-file {"path":"results/01_discovery/discovery/scripts/download_reads.py","bytes":3948,"sha256":"77b9ab32c6db93724479cc9dc4eec347a41a73e5e847e53abad465cd3d93d2ed"} -->
~~~~~~~~python
"""Fetch and verify the public paired files for the audited host RNA-seq libraries."""
import argparse
import csv
import fcntl
import hashlib
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def md5(path):
    digest = hashlib.md5()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def download(row, mate, root, protocol, skip_busy):
    run = row['run_accession']
    url, expected_size, expected_md5 = (
        row[f'read{mate}_url'], int(row[f'read{mate}_bytes']), row[f'read{mate}_md5']
    )
    if not url.startswith('https://ftp.sra.ebi.ac.uk/'):
        raise ValueError(f'{run}: unexpected archive host')
    if protocol == 'http':
        url = 'http://' + url[len('https://'):]
    directory = root / row['model'] / run
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / f'{run}_{mate}.fastq.gz'
    partial = target.with_name(target.name + '.part')
    with target.with_name(target.name + '.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | (fcntl.LOCK_NB if skip_busy else 0))
        except BlockingIOError:
            print(f'{run} mate {mate}: already transferring', flush=True)
            return
        if target.exists():
            if target.stat().st_size == expected_size and md5(target) == expected_md5:
                print(f'{run} mate {mate}: verified local file', flush=True)
                return
            raise ValueError(f'{target}: existing file size or checksum differs from ENA')
        if partial.exists() and partial.stat().st_size > expected_size:
            raise ValueError(f'{partial}: partial data larger than archive metadata')
        if not partial.exists() or partial.stat().st_size < expected_size:
            print(f'{run} mate {mate}: fetching {expected_size / 1e9:.2f} GB from ENA', flush=True)
            subprocess.run(['curl', '-4', '--fail', '--location', '--show-error', '--silent',
                            '--retry', '4', '--retry-connrefused', '--retry-delay', '3', '--connect-timeout', '25',
                            '--speed-time', '90', '--speed-limit', '16384', '--continue-at', '-',
                            '--output', str(partial), url], check=True)
        if partial.stat().st_size != expected_size or md5(partial) != expected_md5:
            raise ValueError(f'{partial}: archive checksum or size validation failed')
        partial.rename(target)
        print(f'{run} mate {mate}: transfer and checksum verified', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--run', action='append', help='Include this run (repeatable).')
    parser.add_argument('--model', action='append', choices=('A549', 'mouse', 'cotton_rat'))
    parser.add_argument('--jobs', type=int, default=2)
    parser.add_argument('--protocol', choices=('https', 'http'), default='https')
    parser.add_argument('--skip-busy', action='store_true')
    args = parser.parse_args()
    with args.manifest.open(newline='') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    selected = [row for row in rows
                if (args.run is None or row['run_accession'] in args.run)
                and (args.model is None or row['model'] in args.model)]
    if not selected:
        raise ValueError('No manifest rows match this selection')
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results = [
            pool.submit(download, row, mate, args.out, args.protocol, args.skip_busy)
            for row in selected for mate in (1, 2)
        ]
        for job in results:
            job.result()


if __name__ == '__main__':
    main()
~~~~~~~~

### discovery/scripts/host_recount.py

<!-- source-file {"path":"results/01_discovery/discovery/scripts/host_recount.py","bytes":8288,"sha256":"7866b53cbd29bf359023670e9a7e92c6043d115bad07945834f81a46faf1df1c"} -->
~~~~~~~~python
"""Build species-matched host indexes and generate nonfractional gene counts."""
import argparse
import csv
import fcntl
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

STAR = os.environ.get('CRRM_STAR_BIN', 'STAR')
SJDB_OVERHANG = 149
MODELS = ('A549', 'mouse', 'cotton_rat')
MODES = ('unstranded', 'forward', 'reverse')
COUNT_SUMMARY = ('N_unmapped', 'N_multimapping', 'N_noFeature', 'N_ambiguous')


def stage_reference(source, target):
    if not source.is_file():
        raise FileNotFoundError(f'Missing host reference input: {source}')
    if source.suffix != '.gz':
        return source
    if target.exists():
        return target
    partial = target.with_suffix(target.suffix + '.part')
    with gzip.open(source, 'rb') as incoming, partial.open('wb') as output:
        shutil.copyfileobj(incoming, output, length=8 * 1024 * 1024)
    partial.rename(target)
    return target


def star_run(command, log):
    print(' '.join(map(str, command)), flush=True)
    with log.open('w', encoding='utf-8') as handle:
        subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=True)


def build_index(work, model, threads):
    references = work / 'references'
    declaration = json.loads((references / 'host_sources.json').read_text())
    config = declaration[model]
    index = references / f'{model}_STAR'
    if (index / 'complete.json').exists():
        print(f'{model}: existing index is complete', flush=True)
        return
    inputs = references / f'{model}_inputs'
    inputs.mkdir(exist_ok=True)
    fasta = stage_reference(Path(config['fasta']), inputs / 'assembly.fa')
    gtf = stage_reference(Path(config['gtf']), inputs / 'annotation.gtf')
    index.mkdir(exist_ok=False)

    command = [STAR, '--runMode', 'genomeGenerate', '--runThreadN', str(threads),
               '--genomeDir', str(index), '--genomeFastaFiles', str(fasta),
               '--sjdbGTFfile', str(gtf), '--sjdbOverhang', str(SJDB_OVERHANG),
               '--limitGenomeGenerateRAM', '45000000000', '--outFileNamePrefix', str(index) + '/']
    star_run(command, work / 'logs' / f'index_{model}.log')
    for path in ('Genome', 'SA', 'SAindex', 'genomeParameters.txt', 'geneInfo.tab'):
        assert (index / path).stat().st_size > 0, path
    receipt = dict(config, star_version='2.7.4a', sjdb_overhang=SJDB_OVERHANG)
    (index / 'complete.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(f'{model}: completed host index', flush=True)


def read_gene_counts(path, expected_genes):
    with path.open() as handle:
        rows = list(csv.reader(handle, delimiter='\t'))
    table = {row[0]: tuple(map(int, row[1:])) for row in rows}
    if (len(table) != len(rows) or len(table) != expected_genes + len(COUNT_SUMMARY)
            or not set(COUNT_SUMMARY).issubset(table)
            or any(len(values) != len(MODES) or min(values) < 0 for values in table.values())):
        raise ValueError(f'Invalid integer gene counts in {path}')
    summary = {key: table.pop(key) for key in COUNT_SUMMARY}
    return table, summary


def count_library(work, run_id, threads, genome_dir=None):
    with (work / 'inputs/discovery_libraries.tsv').open() as handle:
        matches = [row for row in csv.DictReader(handle, delimiter='\t')
                   if row['run_accession'] == run_id]
    if len(matches) != 1:
        raise ValueError(f'{run_id}: expected one audited library')
    row = matches[0]
    model = row['model']
    index = (genome_dir or work / 'references' / f'{model}_STAR').resolve()
    receipt_path = index / 'complete.json'
    if not receipt_path.is_file():
        raise FileNotFoundError(f'{model}: complete standard host index required')
    receipt_bytes = receipt_path.read_bytes()
    reference = json.loads(receipt_bytes)
    index_digest = hashlib.sha256(receipt_bytes).hexdigest()
    reads = [work / 'reads' / model / run_id / f'{run_id}_{mate}.fastq.gz' for mate in (1, 2)]
    for mate, path in enumerate(reads, 1):
        if not path.is_file() or path.stat().st_size != int(row[f'read{mate}_bytes']):
            raise FileNotFoundError(f'{path}: finalized input missing or wrong size')
    output = work / 'counts' / model / run_id
    output.parent.mkdir(parents=True, exist_ok=True)
    with (output.parent / f'.{run_id}.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        with (index / 'geneInfo.tab').open() as handle:
            expected_genes = int(next(handle))
        input_md5 = [row[f'read{mate}_md5'] for mate in (1, 2)]
        if output.exists():
            saved = json.loads((output / 'qc.json').read_text())
            if saved.get('index_receipt_sha256') != index_digest or saved.get('input_md5') != input_md5:
                raise ValueError(f'{output}: existing count provenance differs from the selected inputs')
            read_gene_counts(output / 'ReadsPerGene.out.tab', expected_genes)
            print(f'{run_id}: verified count output already present', flush=True)
            return

        with tempfile.TemporaryDirectory(prefix=f'.{run_id}_', dir=output.parent) as temporary:
            stage = Path(temporary) / run_id
            stage.mkdir()
            command = [STAR, '--runThreadN', str(threads), '--genomeDir', str(index),
                       '--readFilesIn', *(str(path) for path in reads), '--readFilesCommand', 'zcat',
                       '--outFileNamePrefix', str(stage) + '/', '--twopassMode', 'None',
                       '--outSAMtype', 'None', '--outSAMunmapped', 'None', '--quantMode', 'GeneCounts']
            star_run(command, work / 'logs' / f'{run_id}_STAR.log')

            genes, count_summary = read_gene_counts(stage / 'ReadsPerGene.out.tab', expected_genes)
            with (stage / 'Log.final.out').open() as handle:
                mapping = {key.strip(): value.strip() for key, value in
                           (line.split('|', 1) for line in handle if '|' in line)}
            input_fragments = int(mapping['Number of input reads'])
            if input_fragments != int(row['ena_read_count']):
                raise ValueError(f'{run_id}: STAR input fragments differ from the ENA manifest')
            assigned = {mode: sum(values[i] for values in genes.values()) for i, mode in enumerate(MODES)}
            informative = assigned['forward'] + assigned['reverse']
            if not assigned['unstranded'] or not informative:
                raise ValueError(f'{run_id}: no informative gene counts')
            qc = {
                'run': run_id, 'model': model, 'library': row['gsm'], 'group': row['group'],
                'index': str(index), 'index_receipt_sha256': index_digest, 'input_md5': input_md5,
                'assembly': reference['assembly'], 'star_version': reference['star_version'],
                'input_fragments': input_fragments,
                'uniquely_mapped_fragments': int(mapping['Uniquely mapped reads number']),
                'uniquely_mapped_pct': float(mapping['Uniquely mapped reads %'].removesuffix('%')),
                'native_genes_in_count_table': len(genes),
                'assigned_host_fragments': assigned, 'unassigned_by_reason': count_summary,
                'forward_fraction_of_strand_assigned': assigned['forward'] / informative,
            }
            (stage / 'qc.json').write_text(json.dumps(qc, indent=2) + '\n')
            stage.rename(output)
            print(json.dumps(qc, ensure_ascii=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=12)
    commands = parser.add_subparsers(dest='action', required=True)
    build = commands.add_parser('index')
    build.add_argument('model', choices=MODELS)
    count = commands.add_parser('count')
    count.add_argument('run')
    count.add_argument('--genome-dir', type=Path, help='Select a particular verified host index')
    args = parser.parse_args()
    if args.action == 'index':
        build_index(args.work, args.model, args.threads)
    else:
        count_library(args.work, args.run, args.threads, args.genome_dir)


if __name__ == '__main__':
    main()
~~~~~~~~

### discovery/scripts/prepare_major2_downstream_check.py

<!-- source-file {"path":"results/01_discovery/discovery/scripts/prepare_major2_downstream_check.py","bytes":8118,"sha256":"0bc18d116899f0f6715b99652035f32bae86249ad824104fda65742b240d8310"} -->
~~~~~~~~python
"""Prepare the two frozen CRRM panels for side-by-side downstream scoring."""

import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from compare_major2_crrm_membership import MODELS, native_evidence, new_membership, project_models, read_table, yes


def write_csv(path, records):
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def needed_gene_symbols(gtf, ids):
    symbols = {}
    with gtf.open() as handle:
        for line in handle:
            if '\tgene\t' not in line:
                continue
            text = line.split('\t', 8)[8]
            key = re.search(r'\bgene_id "([^"]+)"', text)
            match = re.search(r'\bgene_name "([^"]+)"', text)
            if key and match and key[1] in ids:
                symbols[key[1]] = match[1]
    return symbols


def define_panels(work, atlas, output):
    revision = atlas / 'revisions' / 'crrm_revision_20261111'
    external = revision / 'phase18_Result2_external_response_20261112'
    frozen_file = external / 'parameters' / 'frozen_CRRM388.csv'
    rebuilt_file = work / 'reanalysis' / 'results' / 'rebuilt_CRRM.tsv'
    frozen = {r['human_ensembl']: r['frozen_direction'] for r in read_table(frozen_file)}
    rebuilt = {r['human_ensembl']: r['rebuilt_direction'] for r in read_table(rebuilt_file)}
    assert len(frozen) == 388 and len(rebuilt) == 451
    prior = revision / 'phase05_mapping_corrected_reconstruction'
    history = read_table(prior / 'construction' / 'experimental_consensus' / 'all_mapped_gene_evidence.csv')
    old_background = {r['human_ensembl'] for r in history if all(yes(r[f'{m}_mapped_and_tested']) for m in MODELS)}
    symbols = {r['human_ensembl']: r['display_symbol'] for r in history if r['display_symbol']}
    historical_symbols = symbols.copy()
    graph = read_table(prior / 'mapping' / 'babelgene22.9_mouse_human_one_to_one.csv')
    orthology = work / 'reanalysis' / 'orthology' / 'cotton_rat_mouse_gene_bridge.tsv'
    stats, admitted = native_evidence(work / 'reanalysis' / 'de', {'fdr': .05, 'abs_logFC': .58})
    projection = project_models(graph, read_table(orthology), admitted, primary=True)
    new_background, _, rerun = new_membership(projection, stats)
    assert rebuilt == rerun
    reference = json.loads((work / 'references' / 'A549_STAR' / 'complete.json').read_text())
    use = new_background - symbols.keys()
    symbols.update(needed_gene_symbols(Path(reference['gtf']), use))
    term_file = revision / 'phase10_functional_comparison_20261112' / 'data' / 'public' / 'ReactomePathways.gmt'
    with term_file.open() as handle:
        term = next(parts[2:] for line in handle if (parts := line.rstrip().split('\t'))[1] == 'R-HSA-6798695')
    source_symbols = set(term)

    def branch(background, members, labels):
        degree = Counter(labels[h] for h in background if h in labels)
        return {h for h, sign in members.items() if sign == 'up' and
                labels.get(h) in source_symbols and degree[labels[h]] == 1}

    original_branch = branch(old_background, frozen, historical_symbols)
    new_branch = branch(new_background, rebuilt, symbols)
    previous_branch = {r['human_ensembl'] for r in read_table(work / 'reanalysis' / 'results' / 'frozen_25_retention.tsv')}
    assert original_branch == previous_branch and len(original_branch) == 25
    retained_branch = original_branch & rebuilt.keys()
    assert len(retained_branch) == 22
    union = dict(frozen)
    union.update(rebuilt)
    pool = [dict(human_ensembl=h, display_symbol=symbols.get(h) or h, frozen_direction=sign)
            for h, sign in union.items()]
    write_csv(output / 'projection_pool.csv', pool)
    declaration = dict(
        frozen_388=frozen, rebuilt_451=rebuilt,
        original_25=sorted(original_branch), retained_22=sorted(retained_branch),
        rebuilt_annotated_branch=sorted(new_branch),
        original_module_sha256=hashlib.sha256(frozen_file.read_bytes()).hexdigest(),
        rebuilt_module_sha256=hashlib.sha256(rebuilt_file.read_bytes()).hexdigest(),
        branch_reference='Reactome release 98 R-HSA-6798695. Original direction and exact unique symbol rule.',
    )
    (output / 'locked_panels.json').write_text(json.dumps(declaration, indent=2) + '\n')
    print('Panel sizes:', len(frozen), len(rebuilt), 'branch sizes:', len(original_branch), len(new_branch), flush=True)


def prepare_stage(output, kind, source, config, pool, clinical_metadata=None):
    for subdir in ('scripts', 'parameters', 'tables', 'logs', 'mapping', 'data/processed'):
        (output / subdir).mkdir(parents=True, exist_ok=True)
    for name in (config, 'declaration_receipt.json'):
        shutil.copyfile(source / 'parameters' / name, output / 'parameters' / name)
    shutil.copyfile(pool, output / 'parameters' / 'frozen_CRRM388.csv')
    if kind == 'external':
        script = (source / 'scripts' / '01_prepare_external_inputs.R').read_text()
        guard = 'stopifnot(nrow(core)==388)'
        assert script.count(guard) == 1
        script = script.replace(guard, 'stopifnot(nrow(core)==489)')
        export = output / 'scripts' / '02_export_prepared_inputs.R'
        shutil.copyfile(source / 'scripts' / export.name, export)
    else:
        script = (source / 'scripts' / '02_prepare_clinical_inputs.R').read_text()
        first, remainder = script.split('# Primary matrix:', 1)
        core_phase = remainder.split('\nprobeids<-', 1)[0]
        marker = "register('GSE246622',x,m246,rep(TRUE,nrow(m246))"
        assert core_phase.count(marker) == 1 and clinical_metadata
        restriction = (
            f'locked<-read.csv("{clinical_metadata}",check.names=FALSE);'
            'stopifnot(nrow(locked)==262,all(locked$sample_id%in%colnames(x)));'
            'x<-x[,locked$sample_id,drop=FALSE];'
            "register('GSE246622',x,locked,rep(TRUE,nrow(locked))"
        )
        pbmc_lines = [line for line in script.splitlines()
                      if line.startswith(('g<-series(file.path(P,\'data/raw/GSE69606/', 'stopifnot(nrow(m)==43,'))]
        assert len(pbmc_lines) == 2
        script = first + '# Primary matrix:' + core_phase.replace(marker, restriction) + '\n' + '\n'.join(pbmc_lines)
    target = output / 'scripts' / f'prepare_{kind}.R'
    target.write_text(script + '\n')
    with (output / 'logs' / 'prepare.log').open('w') as log:
        subprocess.run(['Rscript', '--vanilla', str(target)], stdout=log, stderr=subprocess.STDOUT, check=True)
        if kind == 'external':
            subprocess.run(['Rscript', '--vanilla', str(export)], stdout=log, stderr=subprocess.STDOUT, check=True)
    print(f'Prepared {kind} comparison expressions', flush=True)


def main(work, atlas):
    out = work / 'reanalysis' / 'downstream_check'
    out.mkdir(exist_ok=True)
    define_panels(work, atlas, out)
    pool = out / 'projection_pool.csv'
    rev = atlas / 'revisions' / 'crrm_revision_20261111'
    metadata = rev / 'clinical_otherwisehealthy_262_r1' / 'main' / 'data' / 'processed' / 'GSE246622_metadata.csv'
    with ThreadPoolExecutor(max_workers=2) as executor:
        jobs = [
            executor.submit(prepare_stage, out / 'external', 'external',
                            rev / 'phase18_Result2_external_response_20261112', 'analysis_plan_v1.json', pool),
            executor.submit(prepare_stage, out / 'clinical', 'clinical',
                            rev / 'phase20_Result3_clinical_analysis_20261112',
                            'clinical_analysis_plan_v1.json', pool, metadata),
        ]
        for job in jobs:
            job.result()


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--work', type=Path, required=True)
    cli.add_argument('--atlas', type=Path, required=True)
    args = cli.parse_args()
    main(args.work.resolve(), args.atlas.resolve())
~~~~~~~~

### discovery/scripts/prepare_manifest.py

<!-- source-file {"path":"results/01_discovery/discovery/scripts/prepare_manifest.py","bytes":6241,"sha256":"a1377d5ec8f893ca7aa1ab65cf26ef0be1ef46097f2ec451d9a2bb2cf3ff19f1"} -->
~~~~~~~~python
"""Join the frozen discovery design to official ENA records using experiment and specimen IDs."""
import argparse
import csv
import json
import re
from collections import Counter
from pathlib import Path


def read_table(path, delimiter=','):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def experiment_id(source):
    return re.search(r'(?:SRX|ERX|DRX)\d+', source).group()


def biosample_id(source):
    return re.search(r'SAM[NED][A-Z]?\d+', source).group()


def discovery_samples(project):
    revision = project / 'revisions/crrm_revision_20261111'
    for sample in read_table(revision / 'phase04_source_qualification/tables/01_A549_identity_crosswalk.csv'):
        yield dict(series='GSE231788', model='A549', gsm=sample['gsm'], sample_id=sample['count_column'],
                   group=sample['condition'], timepoint='48h', age_group='',
                   biosample=sample['BioSample'], experiment=sample['SRA_experiment'],
                   archived_run=sample['SRA_run'])

    phase1 = revision / 'phase01_sample_manifest'
    frozen = read_table(phase1 / 'tables/11_all_construction_176_library_records.csv')
    cotton_metadata = {
        s['sample_id']: s for s in read_table(project / 'data/processed/phase1/GSE297903_sample_metadata.csv')
    }
    for series, model, primary_role in [
        ('GSE197868', 'mouse', 'Primary lung comparison'),
        ('GSE297903', 'cotton_rat', 'Day1 age-averaged contrast with PBS controls'),
    ]:
        geo = {
            row['geo_accession']: row
            for row in read_table(phase1 / 'evidence/geo_cached' / f'{series}_cached_samples.csv')
        }
        for row in frozen:
            if row['accession'] != series or row['primary_role'] != primary_role:
                continue
            gsm = row['gsm']
            sample = geo[gsm]
            sample_id = row['expression_column']
            if model == 'cotton_rat':
                assert sample_id == sample['description.1'], (gsm, sample_id, sample['description.1'])
                age = cotton_metadata[sample_id]['age_group']
                timepoint = row['timepoint']
                group = age + '_' + ('PBS' if timepoint == 'day0' else 'RSV')
            else:
                assert row['tissue'].casefold() == 'lung'
                age = ''
                timepoint = '12h'
                group = row['condition']
            yield dict(series=series, model=model, gsm=gsm, sample_id=sample_id, group=group,
                       timepoint=timepoint, age_group=age, biosample=biosample_id(sample['relation']),
                       experiment=experiment_id(sample['relation.1']), archived_run='')


def join_runs(samples, inputs):
    run_tables = {}
    for series in ('GSE231788', 'GSE197868', 'GSE297903'):
        runs = read_table(inputs / f'{series}_ENA_runs.tsv', delimiter='\t')
        counts = Counter(run['experiment_accession'] for run in runs)
        if any(n != 1 for n in counts.values()):
            raise ValueError(f'{series}: more than one archive run per experiment')
        run_tables[series] = {run['experiment_accession']: run for run in runs}

    for sample in samples:
        run = run_tables[sample['series']][sample['experiment']]
        assert sample['biosample'] == run['sample_accession'], (sample, run['sample_accession'])
        assert run['library_name'] == sample['gsm'], (sample, run['library_name'])
        assert run['library_layout'] == 'PAIRED', run['run_accession']
        if sample['archived_run']:
            assert sample['archived_run'] == run['run_accession'], (sample, run['run_accession'])
        urls, sizes, hashes = (
            run[field].split(';') for field in ('fastq_ftp', 'fastq_bytes', 'fastq_md5')
        )
        assert len(urls) == len(sizes) == len(hashes) == 2
        record = {k: v for k, v in sample.items() if k != 'archived_run'}
        record.update(run_accession=run['run_accession'], study_accession=run['study_accession'],
                      read_layout=run['library_layout'], ena_read_count=run['read_count'],
                      ena_base_count=run['base_count'])
        for mate, (url, size, digest) in enumerate(zip(urls, sizes, hashes), start=1):
            assert url.startswith('ftp.sra.ebi.ac.uk/') and url.endswith(f'_{mate}.fastq.gz'), url
            assert re.fullmatch('[a-f0-9]{32}', digest), digest
            record.update({f'read{mate}_url': 'https://' + url, f'read{mate}_bytes': int(size),
                           f'read{mate}_md5': digest})
        yield record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--inputs', type=Path, required=True)
    args = parser.parse_args()
    samples = list(join_runs(discovery_samples(args.project), args.inputs))
    assert len(samples) == len({s['gsm'] for s in samples}) == len({s['run_accession'] for s in samples}) == 36
    group_counts = Counter((s['model'], s['group']) for s in samples)
    expected = {
        ('A549', 'mock'): 3, ('A549', 'rsv'): 3, ('mouse', 'Control'): 3,
        ('mouse', 'RSV'): 3, ('cotton_rat', 'adult_PBS'): 6, ('cotton_rat', 'adult_RSV'): 6,
        ('cotton_rat', 'geriatric_PBS'): 6, ('cotton_rat', 'geriatric_RSV'): 6,
    }
    assert group_counts == expected, group_counts
    with (args.inputs / 'discovery_libraries.tsv').open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(samples[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(samples)
    summary = {
        model: {
            'libraries': sum(s['model'] == model for s in samples),
            'compressed_bytes': sum(s['read1_bytes'] + s['read2_bytes'] for s in samples if s['model'] == model),
            'groups': {group: n for (label, group), n in group_counts.items() if label == model},
        }
        for model in ('A549', 'mouse', 'cotton_rat')
    }
    (args.inputs / 'discovery_libraries_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
~~~~~~~~

### discovery/scripts/rebuild_cotton_stat1_stat4_bridge.py

<!-- source-file {"path":"results/01_discovery/discovery/scripts/rebuild_cotton_stat1_stat4_bridge.py","bytes":7900,"sha256":"180e1cb87d821945815689946327d5da85bf3d988f3daccf6bc90f54a0e129c1"} -->
~~~~~~~~python
"""Apply the existing reciprocal-gene procedure to the split cotton-rat models."""
import argparse
import csv
import gzip
import json
import os
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from build_major2_cotton_rat_gene_bridge import (
    DIAMOND, MAX_EVALUE, MIN_COVERAGE, MIN_RELATIVE_SCORE_GAP, annotated_fasta,
    gene_best_hits, protein_gene_links, reciprocal, search,
)
from recount_cotton_stat1_stat4 import ORIGINAL, REPLACEMENTS, digest, write_json


SAMTOOLS = 'samtools'
MINIPROT = Path(os.environ.get('CRRM_MINIPROT_BIN', 'miniprot'))


def projected_proteins(temp, base, mouse, evidence):
    input_fasta = temp/'mouse_queries.faa'
    models = evidence['genome_predicted_stat1_stat4']
    order = [m['input_protein'] for m in models]
    sequences = {}
    with gzip.open(mouse,'rt') as handle:
        current = None
        for line in handle:
            if line.startswith('>'):
                protein = line[1:].split()[0]
                current = protein if protein in order else None
                if current:
                    sequences[current] = []
            elif current:
                sequences[current].append(line.strip())
    assert set(sequences)==set(order)
    input_fasta.write_text(''.join(f'>{p}\n'+''.join(sequences[p])+'\n' for p in order))
    # The models and their separate coding intervals were resolved in the parent reference audit.
    chrom = models[0]['chromosome']
    lo,hi = 4220000,4420000
    assert all(m['chromosome']==chrom and lo<=m['start_1_based']<m['end_1_based']<=hi for m in models)
    genome = temp/'host_reference_interval.fa'
    with genome.open('w') as out:
        subprocess.run([SAMTOOLS,'faidx',str(base/'index_inputs/assembly.fa'),f'{chrom}:{lo}-{hi}'],
                       stdout=out,check=True)
    predictions = temp/'projected_cds.gff3'
    with predictions.open('w') as out, (temp/'miniprot.log').open('w') as log:
        subprocess.run([str(MINIPROT),'-t','4','--gff','--trans',str(genome),str(input_fasta)],
                       stdout=out,stderr=log,check=True)
    decoded = {}
    positions = {}
    with predictions.open() as handle:
        for line in handle:
            if line.startswith('##PAF\t'):
                active = line.split('\t')[1]
            elif line.startswith('##STA\t'):
                decoded[active] = line.split('\t')[-1].strip().rstrip('*')
            elif not line.startswith('#'):
                fields = line.rstrip().split('\t')
                if fields[2]=='mRNA':
                    positions[active]=(int(fields[3])+lo-1,int(fields[4])+lo-1,fields[6])
    assert set(decoded)==set(order)==set(positions)
    for m,protein in zip(models,order):
        assert positions[protein]==(m['start_1_based'],m['end_1_based'],m['strand'])
        assert decoded[protein].count('*')==m['internal_stop_indicator']
    return dict((g,decoded[p]) for g,p in zip(REPLACEMENTS,order))


def make_bridge(work, output, threads):
    base = work/'references/cotton_rat_ncbi_GCA_041721565.1'
    evidence_path = work/'reanalysis/orthology/STAT1_reference_model_audit.json'
    evidence = json.loads(evidence_path.read_text())
    inputs = json.loads((work/'references/host_orthology_inputs/download_sources.json').read_text())
    mouse_source = Path(inputs['mouse']['path'])
    original_cotton = work/'reanalysis/orthology/cotton_rat_proteins.fa'
    original_mousedb = work/'reanalysis/orthology/mouse_proteins.dmnd'
    output.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='crrm_stat_split_bridge_') as tmp:
        temp = Path(tmp)
        projections = projected_proteins(temp,base,mouse_source,evidence)
        links = protein_gene_links(base/'GCA_041721565.1_HispidOSU_genomic.gff.gz')
        cotton = temp/'cotton_split_proteins.fa'
        mouse = temp/'mouse_proteins.fa'
        filtered = set()
        with original_cotton.open() as source,cotton.open('w') as target:
            for line in source:
                if line.startswith('>'):
                    p=line[1:].split()[0]
                    save=links[p]!=ORIGINAL
                    if not save:
                        filtered.add(p)
                if save:
                    target.write(line)
            for name,seq in projections.items():
                target.write(f'>{name}\n{seq}\n')
        assert filtered=={'KAL1770700.1'}
        c_links = {p:g for p,g in links.items() if g!=ORIGINAL}
        c_links.update((name,name) for name in projections)
        m_links = annotated_fasta(mouse_source,mouse)
        c_db = temp/'cotton_split_proteins.dmnd'
        with (output/'compound_removal_makedb.log').open('w') as log:
            subprocess.run([str(DIAMOND),'makedb','--in',str(cotton),'--db',str(c_db),
                            '--threads',str(threads),'--ignore-warnings'],check=True,stdout=log,stderr=log)
        forward, reverse = temp/'cotton_to_mouse.tsv', temp/'mouse_to_cotton.tsv'
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs = [pool.submit(search,cotton,original_mousedb,forward,threads),
                    pool.submit(search,mouse,c_db,reverse,threads)]
            for task in jobs:
                task.result()
        a = gene_best_hits(forward,c_links,m_links)
        b = gene_best_hits(reverse,m_links,c_links)
        records = list(reciprocal(a,b))
        stats_by_candidate = {row['cotton_rat_gene_id']:row for row in records
                              if row['cotton_rat_gene_id'] in REPLACEMENTS}
        assert len(stats_by_candidate)==2
        for gene,exp in zip(REPLACEMENTS,('ENSMUSG00000026104','ENSMUSG00000062939')):
            assert stats_by_candidate[gene]['mouse_ensembl']==exp
            assert stats_by_candidate[gene]['passes_primary_score_gap']
        for log_file in (forward.with_suffix('.log'),reverse.with_suffix('.log'),temp/'miniprot.log'):
            (output/log_file.name).write_bytes(log_file.read_bytes())
    bridge = output/'cotton_rat_mouse_gene_bridge.tsv'
    staged = bridge.with_suffix('.tsv.part')
    with staged.open('w',newline='') as handle:
        table = csv.DictWriter(handle,fieldnames=list(records[0]),delimiter='\t')
        table.writeheader()
        table.writerows(records)
    staged.replace(bridge)
    report = {
        'method': 'Existing reciprocal protein-to-gene scoring applied to the cotton-rat '
                  'protein catalogue with the composite entry excluded and the two '
                  'genome-projected models included',
        'same_mouse_reference_database': str(original_mousedb),
        'reference_evidence': str(evidence_path),
        'evidence_sha256': digest(evidence_path),
        'removed_cotton_locus': ORIGINAL,
        'removed_protein_accessions': sorted(filtered),
        'minimum_coverage_pct_for_each_protein': MIN_COVERAGE,
        'maximum_evalue': float(MAX_EVALUE),
        'minimum_primary_best_over_runner_up_relative_gap': MIN_RELATIVE_SCORE_GAP,
        'reciprocal_unique_gene_pairs': len(records),
        'primary_gene_pairs': sum(row['passes_primary_score_gap'] for row in records),
        'projected_protein_qc': [
            dict(gene_id=g,translated_length=len(seq),internal_stop_indicators=seq.count('*'),
                 reverse_mapping=stats_by_candidate[g]) for g,seq in projections.items()
        ],
        'bridge': str(bridge),
    }
    write_json(output/'bridge_summary.json',report)
    print(json.dumps(report['projected_protein_qc'],indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('--threads',type=int,default=10)
    args=p.parse_args()
    work=args.work.resolve()
    make_bridge(work,work/'reanalysis/cotton_stat1_stat4_recount/reanalysis/orthology',args.threads)
~~~~~~~~

### discovery/scripts/recount_cotton_stat1_stat4.py

<!-- source-file {"path":"results/01_discovery/discovery/scripts/recount_cotton_stat1_stat4.py","bytes":13935,"sha256":"e7cdd0ab0e370d34129c0805ff3013b244988e4354a2063d1b56b8be557bfd56"} -->
~~~~~~~~python
"""Reassign STAR integer counts after splitting the composite cotton-rat gene model."""
import argparse
import csv
import fcntl
import gzip
import hashlib
import json
import shutil
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from itertools import islice
from pathlib import Path

from host_recount import STAR, count_library, read_gene_counts, star_run
from run_ready_host_recount import assemble_matrix, ready


ORIGINAL = 'HispidOSU_008688'
REPLACEMENTS = (ORIGINAL + '_Stat1', ORIGINAL + '_Stat4')
TRANSCRIPT_FILES = ('geneInfo.tab', 'transcriptInfo.tab', 'exonInfo.tab', 'exonGeTrInfo.tab')


def digest(path):
    sha = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024*1024), b''):
            sha.update(block)
    return sha.hexdigest()


def write_json(path, data):
    pending = path.with_suffix(path.suffix + '.part')
    pending.write_text(json.dumps(data, indent=2) + '\n')
    pending.replace(path)


def symlink(src, dest):
    assert src.exists(), src
    if dest.exists():
        assert dest.is_symlink() and dest.resolve() == src.resolve(), dest
    else:
        dest.symlink_to(src)


def prepare_work(work, stage):
    for name in ('inputs', 'references', 'logs', 'counts', 'audit'):
        (stage/name).mkdir(parents=True, exist_ok=True)
    symlink(work/'inputs/discovery_libraries.tsv', stage/'inputs/discovery_libraries.tsv')
    symlink(work/'reads', stage/'reads')
    for model in ('A549', 'mouse'):
        symlink(work/'counts'/model, stage/'counts'/model)
    with (stage/'inputs/discovery_libraries.tsv').open() as handle:
        cohort = [r for r in csv.DictReader(handle, delimiter='\t') if r['model']=='cotton_rat']
    if len(cohort) != 24 or any(not ready(stage,row) for row in cohort):
        raise ValueError('The original 24 cotton-rat paired libraries are required')
    for r in cohort:
        run = r['run_accession']
        saved = json.loads((work/'counts/cotton_rat'/run/'qc.json').read_text())
        assert saved['input_md5'] == [r['read1_md5'],r['read2_md5']]
    return cohort


def check_split(work, cohort, chrom, bridge_start, bridge_end):
    matches = []
    for r in cohort:
        run = r['run_accession']
        with (work/'counts/cotton_rat'/run/'SJ.out.tab').open() as handle:
            for fields in csv.reader(handle, delimiter='\t'):
                if fields[:3] != [chrom, str(bridge_start), str(bridge_end)]:
                    continue
                if fields[3] in ('0','2'):
                    matches.append({'run': run, 'unique': int(fields[6]), 'multimapped': int(fields[7])})
    return matches


def prepare_annotation(work, stage, cohort):
    base = work/'references/cotton_rat_ncbi_GCA_041721565.1'
    gtf = base/'index_inputs/annotation.gtf'
    audit_source = work/'reanalysis/orthology/STAT1_reference_model_audit.json'
    audit = json.loads(audit_source.read_text())
    left, right = audit['genome_predicted_stat1_stat4']
    assert [a['best_and_runner_up_mouse_loci'][0]['mouse_symbol'] for a in (left,right)] == ['Stat1','Stat4']
    chromosome = left['chromosome']
    assert right['chromosome'] == chromosome and left['strand'] == right['strand'] == '-'
    gap_left, gap_right = left['end_1_based'], right['start_1_based']
    assert gap_right > gap_left
    split_point = (gap_left + gap_right)//2
    token = f'gene_id "{ORIGINAL}";'
    saved = []
    with gtf.open() as handle:
        for line in handle:
            if token not in line:
                continue
            fields = line.rstrip().split('\t')
            assert fields[0]==chromosome and fields[6]=='-'
            if fields[2]=='exon':
                saved.append((int(fields[3]),int(fields[4])))
    exons = sorted(set(saved))
    assert len(exons)==len(saved)==56 and all(a[1]<b[0] for a,b in zip(exons,exons[1:]))
    groups = ([x for x in exons if x[1]<split_point], [x for x in exons if x[0]>split_point])
    assert all(groups) and len(groups[0])+len(groups[1])==len(exons)
    bridge_start, bridge_end = groups[0][-1][1]+1, groups[1][0][0]-1
    matches = check_split(work,cohort,chromosome,bridge_start,bridge_end)
    if any(x['unique'] or x['multimapped'] for x in matches):
        raise ValueError(f'Unresolved evidence for the annotation junction between loci: {matches}')
    models = []
    for name, values, candidate in zip(REPLACEMENTS, groups, (left,right)):
        name_attr = f'gene_id "{name}"; gene_name "{name}"; gene_biotype "protein_coding";'
        tr_attr = name_attr + f' transcript_id "{name}.t1";'
        bounds = (values[0][0], values[-1][1])
        assert bounds[0]<=candidate['start_1_based']<=candidate['end_1_based']<=bounds[1]
        models.append({
            'gene_id': name, 'bounds': bounds, 'n_exons': len(values),
            'exons': values,
        })
        yield_regions = [('gene', bounds, name_attr), ('transcript', bounds, tr_attr)]
        yield_regions += [('exon', region, tr_attr) for region in reversed(values)]
        models[-1]['gtf_records'] = [
            '\t'.join(map(str, (chromosome, 'CRRM_reference_audit', kind, start, end,
                                '.', '-', '.', attributes))) + '\n'
            for kind,(start,end),attributes in yield_regions
        ]
    output = stage/'references/cotton_rat_split_annotation.gtf'
    pending = output.with_suffix('.gtf.part')
    inserted = False
    with gtf.open() as source, pending.open('w') as destination:
        for line in source:
            if token not in line:
                destination.write(line)
            elif not inserted:
                for model in models:
                    destination.writelines(model['gtf_records'])
                inserted = True
    assert inserted
    pending.replace(output)
    correction = {
        'base_assembly': 'GCA_041721565.1',
        'base_annotation': str(gtf),
        'base_annotation_sha256': digest(gtf),
        'corrected_annotation': str(output),
        'corrected_annotation_sha256': digest(output),
        'evidence': str(audit_source),
        'retained_exons': len(exons),
        'split_coordinate': split_point,
        'chromosome': chromosome,
        'removed_annotated_junction_between_models': [bridge_start,bridge_end],
        'crossing_junction_read_counts_in_original_alignments': matches,
        'libraries_checked': len(cohort),
        'models': [{k:v for k,v in r.items() if k!='gtf_records'} for r in models],
        'rule': 'Assign original exons to the two full-coverage host protein-alignment intervals '
                'by midpoint of their intergenic gap, including the originally annotated UTRs. '
                'Require entirely disjoint sets and no read support for the removed cross-model junction.',
    }
    write_json(stage/'audit/annotation_split.json',correction)
    print('Validated annotation split:', [(x['gene_id'],x['n_exons']) for x in correction['models']],
          'cross-model reads:', sum(x['unique']+x['multimapped'] for x in matches), flush=True)
    return output, correction


def pilot_read_pairs(stage, temporary, run, count):
    outputs = []
    for mate in (1,2):
        source = stage/'reads/cotton_rat'/run/f'{run}_{mate}.fastq.gz'
        dest = temporary/f'pilot_R{mate}.fastq.gz'
        with gzip.open(source,'rb') as inc, gzip.open(dest,'wb') as out:
            n = 0
            for line in islice(inc,4*count):
                out.write(line)
                n += 1
        assert n==4*count, source
        outputs.append(dest)
    return outputs


def pilot_command(index, output, inputs, threads):
    return [STAR,'--runThreadN',str(threads),'--genomeDir',str(index),
            '--readFilesIn',*(str(x) for x in inputs),
            '--readFilesCommand','zcat','--outFileNamePrefix',str(output)+'/',
            '--twopassMode','None','--outSAMtype','None','--outSAMunmapped','None',
            '--quantMode','GeneCounts']


def mapping_fields(path):
    with path.open() as handle:
        return {key.strip(): value.strip() for key,value in
                (line.split('|',1) for line in handle if '|' in line)}


def load_junctions(path):
    with path.open() as handle:
        return {tuple(line.split()[:4]) for line in handle}


def prepare_index(work, stage, annotation, correction, cohort, threads):
    base = work/'references/cotton_rat_ncbi_GCA_041721565.1/STAR'
    out = stage/'references/STAR_split_count'
    receipt = out/'complete.json'
    if receipt.exists():
        saved = json.loads(receipt.read_text())
        assert saved['count_annotation_sha256']==correction['corrected_annotation_sha256']
        assert saved['base_index_receipt_sha256']==digest(base/'complete.json')
        for f, checksum in saved['count_metadata_sha256'].items():
            assert digest(out/f)==checksum
        return out
    pilot_run = next(r['run_accession'] for r in cohort if r['group']=='adult_RSV')
    subset_size = 100000
    with tempfile.TemporaryDirectory(prefix='crrm_split_count_pilot_') as temp:
        tmp = Path(temp)
        reads = pilot_read_pairs(stage,tmp,pilot_run,subset_size)
        runtime, overlay = tmp/'runtime',tmp/'overlay'
        runtime.mkdir()
        overlay.mkdir()
        command = pilot_command(base,runtime,reads,threads)
        command += ['--sjdbGTFfile',str(annotation),'--sjdbInsertSave','Basic']
        star_run(command,stage/'logs/pilot_runtime_annotation.log')
        generated = runtime/'_STARgenome'
        for name in TRANSCRIPT_FILES:
            assert (generated/name).stat().st_size>0, generated/name
        before = load_junctions(base/'sjdbList.out.tab')
        after = load_junctions(generated/'sjdbList.out.tab')
        assert after == before, 'The runtime annotation changed STAR alignment junctions'
        out.mkdir(exist_ok=True)
        for p in base.iterdir():
            if p.name in (*TRANSCRIPT_FILES,'complete.json','Log.out','sjdbList.fromGTF.out.tab'):
                continue
            symlink(p,out/p.name)
        for name in (*TRANSCRIPT_FILES,'sjdbList.fromGTF.out.tab'):
            shutil.copyfile(generated/name,out/name)
        with (base/'geneInfo.tab').open() as handle:
            n_original = int(next(handle))
            original = {line.split('\t',1)[0] for line in handle}
        with (out/'geneInfo.tab').open() as handle:
            n_split = int(next(handle))
            updated = {line.split('\t',1)[0] for line in handle}
        assert n_split==n_original+1 and updated-original==set(REPLACEMENTS) and original-updated=={ORIGINAL}
        star_run(pilot_command(out,overlay,reads,threads),stage/'logs/pilot_split_count_index.log')
        p, p_summary = read_gene_counts(runtime/'ReadsPerGene.out.tab',n_split)
        q, q_summary = read_gene_counts(overlay/'ReadsPerGene.out.tab',n_split)
        assert p==q and p_summary==q_summary, 'Saved count index differs from the official runtime GTF'
        pr, qr = [mapping_fields(x/'Log.final.out') for x in (runtime,overlay)]
        for field in ('Number of input reads','Uniquely mapped reads number','Number of splices: Total'):
            assert pr[field]==qr[field], field
        assert int(pr['Number of input reads'])==subset_size
        assert set(REPLACEMENTS).issubset(q)
    retained = json.loads((base/'complete.json').read_text())
    retained.update({
        'base_index': str(base),
        'base_index_receipt_sha256': digest(base/'complete.json'),
        'method': 'Original sequence index and indexed splice junctions, with STAR-generated split annotation count metadata',
        'count_annotation': str(annotation),
        'count_annotation_sha256': correction['corrected_annotation_sha256'],
        'indexed_genes': n_split,
        'indexed_alignment_junctions_verified_equal_to_base': len(before),
        'count_metadata_sha256': {f:digest(out/f) for f in TRANSCRIPT_FILES},
        'pilot_run': pilot_run,
        'pilot_fragments': subset_size,
        'pilot_integer_counts_match_runtime_gtf': True,
        'pilot_split_reverse_counts': {name:q[name][2] for name in REPLACEMENTS},
    })
    write_json(receipt,retained)
    print('Validated split STAR count index and runtime-annotation agreement',retained['pilot_split_reverse_counts'],
          flush=True)
    return out


def recount(stage, index, cohort, workers, threads):
    errors = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        scheduled = {pool.submit(count_library,stage,r['run_accession'],threads,index):r['run_accession']
                     for r in cohort}
        for task in as_completed(scheduled):
            run = scheduled[task]
            try:
                task.result()
            except Exception as error:
                errors[run] = str(error)
                print(run,error,flush=True)
    if errors:
        raise RuntimeError(json.dumps(errors))
    output = assemble_matrix(stage/'counts/cotton_rat','cotton_rat',
                             [r['run_accession'] for r in cohort],len(cohort))
    assert output['complete_discovery_cohort'] and output['strand_mode']=='reverse'
    print(json.dumps(output),flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--threads',type=int,default=12)
    a = p.parse_args()
    work = a.work.resolve()
    stage = work/'reanalysis/cotton_stat1_stat4_recount'
    stage.mkdir(parents=True,exist_ok=True)
    with (stage/'recount.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        cohort = prepare_work(work,stage)
        annotation, correction = prepare_annotation(work,stage,cohort)
        index = prepare_index(work,stage,annotation,correction,cohort,a.threads)
        recount(stage,index,cohort,a.workers,a.threads)


if __name__=='__main__':
    main()
~~~~~~~~

### discovery/scripts/refit_major2_integer_counts.R

<!-- source-file {"path":"results/01_discovery/discovery/scripts/refit_major2_integer_counts.R","bytes":5569,"sha256":"456d61c1b963773b4788f054fb47d5c1623b6e9ff435fd9ee7c01f3774f79e0a"} -->
~~~~~~~~r
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: refit_major2_integer_counts.R WORK ORIGINAL_DISCOVERY_CONFIG")
}
work <- normalizePath(args[1], mustWork = TRUE)
settings <- fromJSON(args[2])
output <- file.path(work, "reanalysis", "de")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
stopifnot(as.character(packageVersion("edgeR")) == "3.38.4")

samples <- read.delim(file.path(work, "inputs", "discovery_libraries.tsv"),
                      check.names = FALSE)
models <- list(
  A549 = list(groups = c("mock", "rsv"), sizes = c(3L, 3L),
              contrast = c(0, 1), comparisons = "RSV versus mock at 48 h"),
  mouse = list(groups = c("Control", "RSV"), sizes = c(3L, 3L),
               contrast = c(0, 1), comparisons = "RSV versus control at 12 h"),
  cotton_rat = list(groups = c("adult_PBS", "adult_RSV", "geriatric_PBS", "geriatric_RSV"),
                    sizes = rep(6L, 4), contrast = c(-0.5, 0.5, -0.5, 0.5),
                    comparisons = "Equal-weight day-1 RSV versus day-0 PBS contrasts across age strata")
)

canonical_human_gene_ids <- function(gtf) {
  gene_records <- pipe(paste("awk -F '\\t' '$3 == \"gene\" {print $1 \"\\t\" $9}'",
                             shQuote(gtf)))
  on.exit(close(gene_records))
  gene_lines <- readLines(gene_records)
  chrom <- sub("^chr", "", sub("\t.*$", "", gene_lines))
  attr <- sub("^[^\t]+\t", "", gene_lines)
  ids <- sub('.*gene_id "([^"]+)".*', "\\1", attr)
  ids <- sub("\\.[0-9]+$", "", ids)
  eligible <- chrom %in% c(as.character(1:22), "X", "Y", "M", "MT") &
    grepl("^ENSG[0-9]+$", ids)
  eligible_ids <- ids[eligible]
  eligible_ids[!(duplicated(eligible_ids) | duplicated(eligible_ids, fromLast = TRUE))]
}

write_tsv <- function(table, filename) {
  staged <- paste0(filename, ".part")
  handle <- if (endsWith(filename, ".gz")) gzfile(staged, "wt") else file(staged, "wt")
  write.table(table, handle, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
  close(handle)
  if (!file.rename(staged, filename)) stop("Could not publish ", filename)
}

fit_model <- function(model, spec) {
  meta <- samples[samples$model == model, ]
  meta$group <- factor(meta$group, levels = spec$groups)
  stopifnot(identical(as.integer(table(meta$group)), spec$sizes))
  matrix_meta <- fromJSON(file.path(work, "counts", model, "matrix_metadata.json"))
  stopifnot(matrix_meta$complete_discovery_cohort,
            matrix_meta$libraries_quantified == nrow(meta),
            matrix_meta$strand_mode == "reverse")
  tab <- read.delim(gzfile(matrix_meta$matrix), check.names = FALSE)
  stopifnot(setequal(meta$gsm, names(tab)[-1]), !anyDuplicated(meta$gsm))
  feature_id <- sub("\\.[0-9]+$", "", tab$gene_id)
  stopifnot(!anyDuplicated(feature_id))
  counts <- as.matrix(tab[, meta$gsm, drop = FALSE])
  rownames(counts) <- feature_id
  storage.mode(counts) <- "double"
  stopifnot(all(is.finite(counts) & counts >= 0 & counts == floor(counts)),
            all(colSums(counts) > 0))

  admitted <- rep(TRUE, length(feature_id))
  if (model == "A549") {
    reference <- fromJSON(file.path(matrix_meta$index, "complete.json"))
    admitted <- feature_id %in% canonical_human_gene_ids(reference$gtf)
  }
  design <- if (model == "cotton_rat") model.matrix(~ 0 + group, meta) else model.matrix(~ group, meta)
  stopifnot(identical(levels(meta$group), spec$groups),
            ncol(design) == length(spec$contrast), qr(design)$rank == ncol(design))
  y <- DGEList(counts = counts[admitted, , drop = FALSE])
  keep <- filterByExpr(y, group = meta$group)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  result <- as.data.frame(topTags(glmQLFTest(fit, contrast = spec$contrast),
                                 n = Inf, sort.by = "none")$table)
  result <- data.frame(feature_id = rownames(result), result, row.names = NULL)
  result$passes_original_thresholds <- result$FDR < settings$per_family_q_lt &
    abs(result$logFC) > settings$per_family_abs_log2FC_gt
  stopifnot(all(is.finite(result$logFC)), all(is.finite(result$FDR)),
            nrow(result) == sum(keep))
  universe <- data.frame(feature_id = feature_id, admitted_to_filter = admitted,
                         tested = feature_id %in% result$feature_id)
  qc <- data.frame(gsm = meta$gsm, run = meta$run_accession, group = meta$group,
                   as.data.frame(design), contrast_description = spec$comparisons,
                   full_library_size = colSums(counts), filtered_library_size = y$samples$lib.size,
                   TMM_factor = y$samples$norm.factors, row.names = NULL)
  write_tsv(result, file.path(output, paste0(model, "_edgeR_QLF.tsv.gz")))
  write_tsv(universe, file.path(output, paste0(model, "_testing_universe.tsv.gz")))
  write_tsv(qc, file.path(output, paste0(model, "_sample_qc.tsv")))
  data.frame(model = model, contrast = spec$comparisons, libraries = nrow(meta),
             genes_in_counts = nrow(counts), genes_admitted = sum(admitted),
             genes_tested = nrow(result), genes_passing_original_thresholds = sum(result$passes_original_thresholds))
}

report <- do.call(rbind, lapply(names(models), function(model) fit_model(model, models[[model]])))
write_tsv(report, file.path(output, "model_summary.tsv"))
capture.output(sessionInfo(), file = file.path(output, "R_sessionInfo.txt"))
print(report, row.names = FALSE)
~~~~~~~~

### supplements/annotation_source_files.json

<!-- source-file {"path":"results/01_discovery/supplements/annotation_source_files.json","bytes":647,"sha256":"db8a7c4fd87938f46cecf42b5a6ab1683c1d0e73d2dfbf81cf43ea34385cda45"} -->
~~~~~~~~json
[
  {
    "name": "hallmark_2026_1.gmt",
    "url": "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/h.all.v2026.1.Hs.symbols.gmt",
    "sha256": "eecaf6dad908334ae885406ec72bdc0646d8917588ed7c219fac92fc5363f596"
  },
  {
    "name": "Reactome_pathways.gmt.zip",
    "url": "https://reactome.org/download/current/ReactomePathways.gmt.zip",
    "sha256": "6056fcd95dc8f09740c8bb64c2765bea1386ce91b9b19cd10bcd45d30451805c"
  },
  {
    "name": "Reactome_release.json",
    "url": "https://reactome.org/ContentService/data/database/version",
    "sha256": "29db0c6782dbd5000559ef4d9e953e300e2b479eed26d887ef3f92b921c06a67"
  }
]
~~~~~~~~

### supplements/compare_primary_epithelium.R

<!-- source-file {"path":"results/01_discovery/supplements/compare_primary_epithelium.R","bytes":6367,"sha256":"fc82f8955d836af7a726f6af094407a51248a0d12ed4d3a5df014912f093d8ca"} -->
~~~~~~~~r
#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(edgeR); library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE)
revision <- args[1]
audit <- args[2]
discovery <- file.path(revision, 'phase05_mapping_corrected_reconstruction/validation/GSE231666')
epithelial <- file.path(revision, 'phase06_external_validation_figure1')
function_atlas <- file.path(revision, 'phase10_functional_comparison_20261112')
cfg <- fromJSON(file.path(discovery, 'parameters/human_validation_v2.json'))
manifest <- read.csv(cfg$inputs$manifest$path, check.names=FALSE)
raw <- read.csv(gzfile(cfg$inputs$counts$path), check.names=FALSE)
rownames(raw) <- sub('\\.[0-9]+$', '', raw$GeneID)
selected <- tolower(as.character(manifest$complete_mock_RSV_pair)) %in% c('true','t','1')
meta <- manifest[selected, ]
stopifnot(nrow(meta)==44, length(unique(meta$pair_id))==22)
counts <- as.matrix(raw[, meta$expression_column])
storage.mode(counts) <- 'double'
prepare <- function(counts, metadata) {
  long <- cpm(calcNormFactors(DGEList(counts), method='TMM'), log=TRUE, prior.count=1)
  mu <- rowMeans(long)
  sd0 <- apply(long, 1, sd)
  usable <- is.finite(sd0) & sd0>0 & rowSums(counts>0)>0
  z <- sweep(sweep(long[usable,,drop=FALSE], 1, mu[usable], '-'), 1, sd0[usable], '/')
  list(z=z, metadata=metadata)
}
objects <- list(GSE231666=prepare(counts, data.frame(
  stratum=meta$chronological_age, unit=meta$pair_id, condition=meta$condition)))
counts_all <- as.matrix(raw[, manifest$expression_column])
storage.mode(counts_all) <- 'double'
alternate <- list(GSE231666=prepare(counts_all, data.frame(
  stratum=manifest$chronological_age, unit=manifest$pair_id, condition=manifest$condition)))
alternate$GSE231666$z <- alternate$GSE231666$z[,selected,drop=FALSE]
alternate$GSE231666$metadata <- alternate$GSE231666$metadata[selected,]
for (study in c('GSE270463','GSE309353')) {
  raw <- read.csv(gzfile(file.path(epithelial,'data/processed',paste0(study,'_native_counts.csv.gz'))),
                  check.names=FALSE)
  counts <- as.matrix(raw[,-1])
  storage.mode(counts) <- 'double'
  rownames(counts) <- raw$feature_id
  m <- read.csv(file.path(epithelial,'data/processed',paste0(study,'_selected_manifest.csv')),
                check.names=FALSE)
  stopifnot(identical(colnames(counts), m$gsm))
  if (study == 'GSE309353') {
    alternate[[study]] <- prepare(counts, data.frame(stratum='All',unit=m$donor_id,condition=m$condition))
  }
  groups <- paste(m$donor_id, m$condition, sep='__')
  units <- unique(groups)
  pooled <- vapply(units, function(id) rowSums(counts[,groups==id,drop=FALSE]), numeric(nrow(counts)))
  rownames(pooled) <- rownames(counts)
  m <- m[match(units, groups),]
  objects[[study]] <- prepare(pooled, data.frame(stratum='All', unit=m$donor_id, condition=m$condition))
}
old <- read.csv(file.path(function_atlas,'tables/15_IFN_component_summary.csv'), check.names=FALSE)
output <- list()
for (size in c(452)) {
  core <- read.csv(file.path(audit,size,'core.csv'))
  sets <- fromJSON(file.path(audit,size,'sets.json'))
  components <- list(CRRM388=sets[['CRRM388']], IFN_overlap=sets[['IFN-list overlap']],
                     Outside_IFN_reference=sets[['Outside IFN lists']])
  rows <- list()
  for (cohort in names(objects)) {
    o <- objects[[cohort]]
    m <- o$metadata
    for (component in names(components)) {
      genes <- intersect(components[[component]], rownames(o$z))
      sign <- core$direction_multiplier[match(genes, core$human_ensembl)]
      score <- colMeans(sweep(o$z[genes,,drop=FALSE], 1, sign, '*'))
      for (stratum in unique(m$stratum)) {
        use <- m$stratum==stratum
        pair <- unique(m$unit[use])
        v <- vapply(pair, function(unit) {
          a <- use & m$unit==unit & m$condition=='RSV'
          b <- use & m$unit==unit & m$condition=='mock'
          stopifnot(sum(a)==1,sum(b)==1)
          score[a]-score[b]
        }, numeric(1))
        n <- length(v); e <- mean(v)
        ci <- e + c(-1,1)*qt(.975,n-1)*sd(v)/sqrt(n)
        flips <- as.matrix(expand.grid(rep(list(c(-1,1)),n)))
        p <- mean(abs(drop(flips %*% v)/n) >= abs(e)-1e-12)
        rows[[length(rows)+1]] <- data.frame(
          cohort=cohort,stratum=stratum,component=component,n_units=n,n_measured=length(genes),
          n_fixed=length(components[[component]]),n_positive=sum(v>0),mean_delta=e,
          CI95_low=ci[1],CI95_high=ci[2],exact_signflip_p=p)
      }
    }
  }
  res <- do.call(rbind, rows)
  res$FDR_secondary_BH <- p.adjust(res$exact_signflip_p, 'BH')
  res$primary_Holm_P <- NA_real_
  for (blocks in c(TRUE,FALSE)) {
    keep <- res$component=='CRRM388' & ((res$cohort=='GSE231666')==blocks)
    stopifnot(sum(keep)==2)
    res$primary_Holm_P[keep] <- p.adjust(res$exact_signflip_p[keep],'holm',n=2)
  }
  if (size==388) {
    x <- merge(res, old, by=c('cohort','stratum','component'), suffixes=c('.run','.published'))
    for (f in c('mean_delta','CI95_low','CI95_high','exact_signflip_p','FDR_secondary_BH','n_measured')) {
      stopifnot(nrow(x)==12, max(abs(x[[paste0(f,'.run')]]-x[[paste0(f,'.published')]])) < 1e-10)
    }
  }
  write.csv(res,file.path(audit,size,'primary_epithelium.csv'),row.names=FALSE)
  sensitivity <- list()
  for (cohort in names(alternate)) {
    o <- alternate[[cohort]]
    m <- o$metadata
    genes <- intersect(components$CRRM388, rownames(o$z))
    sign <- core$direction_multiplier[match(genes,core$human_ensembl)]
    score <- colMeans(sweep(o$z[genes,,drop=FALSE], 1, sign, '*'))
    for (stratum in unique(m$stratum)) {
      use <- m$stratum==stratum
      pair <- unique(m$unit[use])
      v <- vapply(pair, function(unit) {
        a <- score[use & m$unit==unit & m$condition=='RSV']
        b <- score[use & m$unit==unit & m$condition=='mock']
        stopifnot(length(a)==length(b),length(a)>=1)
        mean(a)-mean(b)
      }, numeric(1))
      ci <- mean(v) + c(-1,1)*qt(.975,length(v)-1)*sd(v)/sqrt(length(v))
      sensitivity[[length(sensitivity)+1]] <- data.frame(
        cohort=cohort,stratum=stratum,n_units=length(v),n_positive=sum(v>0),
        mean_delta=mean(v),CI95_low=ci[1],CI95_high=ci[2])
    }
  }
  write.csv(do.call(rbind,sensitivity),file.path(audit,size,'primary_epithelium_sensitivity.csv'),row.names=FALSE)
  print(res[res$component!='IFN_overlap',c('cohort','stratum','component','n_positive','mean_delta','primary_Holm_P')])
}
~~~~~~~~

### supplements/fit_timepoint_sensitivity.R

<!-- source-file {"path":"results/01_discovery/supplements/fit_timepoint_sensitivity.R","bytes":11663,"sha256":"bb396938c084b68ad8cddd26c45fea692a360d9adce48efaa685c17867408c24"} -->
~~~~~~~~r
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop("Usage: fit_timepoint_sensitivity.R ATLAS ARCHIVE UNIFIED_DE CRRM452 OUTPUT")
}
atlas <- args[1]
archive <- args[2]
unified_de <- args[3]
fixed_members_file <- args[4]
output <- args[5]
dir.create(output, recursive = TRUE, showWarnings = FALSE)
stopifnot(as.character(packageVersion("edgeR")) == "3.38.4")

geo_path <- file.path(archive, "phase01_sample_manifest", "evidence", "geo_fresh",
                      "GSE297903_family.soft.gz")
counts_path <- file.path(atlas, "data", "raw", "GSE297903",
                         "GSE297903_Niewiesk_36CottonRat_rnaseq_featurecounts_anno.txt.gz")
mapping_dir <- file.path(archive, "phase05_mapping_corrected_reconstruction", "mapping")
cotton_map_path <- file.path(mapping_dir, "cotton_rat_feature_map.csv")
mouse_map_path <- file.path(mapping_dir, "babelgene22.9_mouse_human_one_to_one.csv")
human_path <- file.path(unified_de, "A549_edgeR_QLF.tsv.gz")
mouse_path <- file.path(unified_de, "mouse_edgeR_QLF.tsv.gz")
fdr_cutoff <- 0.05
fold_change_cutoff <- 0.58

is_eligible <- function(x) {
  tolower(as.character(x)) %in% c("true", "t", "1")
}
write_tsv <- function(table, name) {
  path <- file.path(output, name)
  con <- if (endsWith(name, ".gz")) gzfile(path, "wt") else file(path, "wt")
  on.exit(close(con))
  write.table(table, con, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
}
read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
}

# GEO titles and matrix columns share the original study's numbered specimen labels.
geo_con <- gzfile(geo_path, "rt")
records <- readLines(geo_con, warn = FALSE)
close(geo_con)
starts <- grep("^\\^SAMPLE = ", records)
ends <- c(starts[-1L] - 1L, length(records))
field <- function(record, prefix) {
  values <- record[startsWith(record, prefix)]
  if (length(values) != 1L) stop("Missing or duplicate GEO field: ", prefix)
  substring(values, nchar(prefix) + 1L)
}
meta <- do.call(rbind, Map(function(first, last) {
  record <- records[first:last]
  data.frame(
    gsm = field(record, "^SAMPLE = "),
    title = field(record, "!Sample_title = "),
    geo_treatment = field(record, "!Sample_characteristics_ch1 = treatment: ")
  )
}, starts, ends))
stopifnot(nrow(meta) == 36L, !anyDuplicated(meta$gsm),
          all(grepl("^[1-6]\\.[0-9]+ (Adult|Geriatric) day (0|1|4)$", meta$title)))
meta$specimen <- sub("^([1-6])\\.([0-9]+) .*", "\\1-\\2", meta$title)
meta$age <- tolower(sub("^.* (Adult|Geriatric) day [014]$", "\\1", meta$title))
geo_day <- sub("^.* day ([014])$", "\\1", meta$title)
meta$condition <- c("PBS", "D1", "D4")[match(geo_day, c("0", "1", "4"))]
expected_treatment <- c(
  PBS = "PBS intranasal 1 day prior to lung collection",
  D1 = "RSV intranasal 1 day prior to lung collection",
  D4 = "RSV intranasal 4 days prior to lung collection"
)
stopifnot(identical(meta$geo_treatment, unname(expected_treatment[meta$condition])))

tab <- read_tsv(counts_path)
stopifnot(identical(names(tab)[1:3], c("GeneID", "ENSID", "GeneName")),
          nrow(tab) > 0L, !anyDuplicated(tab$GeneID), all(nzchar(tab$GeneID)))
count_cols <- names(tab)[-(1:3)]
stopifnot(length(count_cols) == 36L,
          all(grepl("^[1-6]-[0-9]+_S[0-9]+$", count_cols)))
count_specimens <- sub("_S[0-9]+$", "", count_cols)
stopifnot(!anyDuplicated(count_specimens), setequal(meta$specimen, count_specimens))
meta$count_column <- count_cols[match(meta$specimen, count_specimens)]
groups <- c("adult_PBS", "adult_D1", "adult_D4", "geriatric_PBS", "geriatric_D1", "geriatric_D4")
meta$group <- factor(paste(meta$age, meta$condition, sep = "_"), levels = groups)
stopifnot(identical(as.integer(table(meta$group)), rep(6L, 6L)))

counts <- as.matrix(tab[, meta$count_column, drop = FALSE])
rownames(counts) <- tab$GeneID
storage.mode(counts) <- "double"
stopifnot(all(is.finite(counts) & counts >= 0 & counts == floor(counts)),
          all(colSums(counts) > 0))
design <- model.matrix(~ 0 + group, meta)
colnames(design) <- groups
stopifnot(qr(design)$rank == ncol(design))

y <- DGEList(counts = counts)
keep <- filterByExpr(y, group = meta$group)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
y <- estimateDisp(y, design, robust = TRUE)
fit <- glmQLFit(y, design, robust = TRUE)
contrasts <- makeContrasts(
  D1_vs_PBS = (adult_D1 - adult_PBS + geriatric_D1 - geriatric_PBS) / 2,
  D4_vs_PBS = (adult_D4 - adult_PBS + geriatric_D4 - geriatric_PBS) / 2,
  D4_vs_D1 = (adult_D4 - adult_D1 + geriatric_D4 - geriatric_D1) / 2,
  levels = design
)
meets_thresholds <- function(effect, q) q < fdr_cutoff & abs(effect) > fold_change_cutoff
tests <- lapply(colnames(contrasts), function(name) {
  result <- topTags(glmQLFTest(fit, contrast = contrasts[, name]), n = Inf,
                    sort.by = "none")$table
  stopifnot(identical(rownames(result), rownames(y)), nrow(result) == sum(keep),
            all(is.finite(result$logFC)), all(is.finite(result$FDR)))
  data.frame(
    cotton_feature = rownames(result),
    log2FC = result$logFC, FDR = result$FDR, PValue = result$PValue,
    passes = meets_thresholds(result$logFC, result$FDR)
  )
})
names(tests) <- colnames(contrasts)
native <- data.frame(cotton_feature = tests[[1]]$cotton_feature)
for (test in names(tests)) {
  stats <- tests[[test]]
  native[[paste0(test, "_log2FC")]] <- stats$log2FC
  native[[paste0(test, "_FDR")]] <- stats$FDR
  native[[paste0(test, "_PValue")]] <- stats$PValue
  native[[paste0(test, "_passes")]] <- stats$passes
}

mouse_map <- read.csv(mouse_map_path, stringsAsFactors = FALSE)
mouse_map <- mouse_map[is_eligible(mouse_map$eligible_one_to_one), ]
cotton_map <- read.csv(cotton_map_path, stringsAsFactors = FALSE)
cotton_map <- cotton_map[is_eligible(cotton_map$eligible_mapping), ]
stopifnot(!anyDuplicated(mouse_map$ensembl), !anyDuplicated(mouse_map$human_ensembl),
          !anyDuplicated(cotton_map$feature_id), !anyDuplicated(cotton_map$human_ensembl),
          all(cotton_map$feature_id %in% rownames(counts)),
          identical(cotton_map$ensembl, mouse_map$ensembl[match(cotton_map$human_ensembl,
                                                              mouse_map$human_ensembl)]))
human <- read_tsv(human_path)
mouse <- read_tsv(mouse_path)
strict_set <- read_tsv(fixed_members_file)
fixed <- setNames(strict_set$rebuilt_direction, strict_set$human_ensembl)
stopifnot(length(fixed) == 452L, sum(fixed == "up") == 328L, sum(fixed == "down") == 124L,
          !anyDuplicated(names(fixed)), !anyDuplicated(human$feature_id),
          !anyDuplicated(mouse$feature_id))
ix_mouse <- match(cotton_map$ensembl, mouse$feature_id)
ix_human <- match(cotton_map$human_ensembl, human$feature_id)
ix_cotton <- match(cotton_map$feature_id, native$cotton_feature)
complete <- !is.na(ix_mouse) & !is.na(ix_human) & !is.na(ix_cotton)
projection <- cotton_map[complete, ]
fx_human <- human[ix_human[complete], ]
fx_mouse <- mouse[ix_mouse[complete], ]
results <- cbind(
  data.frame(
    human_ensembl = projection$human_ensembl,
    gene_symbol = projection$human_symbol,
    mouse_ensembl = projection$ensembl,
    A549_log2FC = fx_human$logFC, A549_FDR = fx_human$FDR,
    mouse_log2FC = fx_mouse$logFC, mouse_FDR = fx_mouse$FDR
  ),
  native[ix_cotton[complete], ]
)
for (prefix in c("D1", "D4")) {
  cotton_lfc <- results[[paste0(prefix, "_vs_PBS_log2FC")]]
  cotton_pass <- results[[paste0(prefix, "_vs_PBS_passes")]]
  passes <- meets_thresholds(results$A549_log2FC, results$A549_FDR) &
    meets_thresholds(results$mouse_log2FC, results$mouse_FDR) & cotton_pass &
    sign(results$A549_log2FC) == sign(results$mouse_log2FC) &
    sign(results$A549_log2FC) == sign(cotton_lfc)
  results[[paste0(prefix, "_membership")]] <- ifelse(
    passes, ifelse(cotton_lfc > 0, "up", "down"), ""
  )
}
day1 <- nzchar(results$D1_membership)
day4 <- nzchar(results$D4_membership)
both <- day1 & day4
stopifnot(sum(both) > 0L, all(results$D1_membership[both] == results$D4_membership[both]))
results$membership_group <- ifelse(both, "Both", ifelse(day1, "Day 1 only",
                                      ifelse(day4, "Day 4 only", "Neither")))
results$CRRM452_direction <- unname(fixed[results$human_ensembl])
results <- results[order(results$human_ensembl), ]
census <- do.call(rbind, lapply(c("Both", "Day 1 only", "Day 4 only"), function(category) {
  k <- results$membership_group == category
  direction <- if (category == "Day 4 only") results$D4_membership[k] else results$D1_membership[k]
  data.frame(membership = category, total = sum(k), up = sum(direction == "up"),
             down = sum(direction == "down"))
}))
census <- rbind(
  data.frame(membership = "Day 1 total", total = sum(day1),
             up = sum(results$D1_membership == "up"), down = sum(results$D1_membership == "down")),
  data.frame(membership = "Day 4 total", total = sum(day4),
             up = sum(results$D4_membership == "up"), down = sum(results$D4_membership == "down")),
  census
)
matched <- !is.na(results$CRRM452_direction)
d1_matched <- matched & results$D1_membership == results$CRRM452_direction
d4_matched <- matched & results$D4_membership == results$CRRM452_direction
lost <- results$membership_group == "Day 1 only"
gained <- results$membership_group == "Day 4 only"
summary <- list(
  inputs_md5 = as.list(setNames(unname(tools::md5sum(
    c(geo_path, counts_path, cotton_map_path, mouse_map_path, human_path, mouse_path, fixed_members_file)
  )), c("GEO_SOFT", "cotton_published_counts", "cotton_to_human", "mouse_to_human",
       "A549_unified_DE", "mouse_unified_DE", "CRRM452"))),
  cotton_libraries = nrow(meta),
  cotton_features_in_counts = nrow(counts),
  cotton_features_tested = nrow(native),
  cotton_eligible_feature_map = nrow(cotton_map),
  unique_three_model_common_genes_tested = nrow(results),
  FDR_lt = fdr_cutoff,
  absolute_log2FC_gt = fold_change_cutoff,
  shared_membership_jaccard = sum(both) / sum(day1 | day4),
  day1_members_retained_at_day4 = sum(both) / sum(day1),
  day1_only_still_same_direction_at_day4 = sum(lost & sign(results$D1_vs_PBS_log2FC) ==
                                                   sign(results$D4_vs_PBS_log2FC)),
  day4_only_already_same_direction_at_day1 = sum(gained & sign(results$D1_vs_PBS_log2FC) ==
                                                         sign(results$D4_vs_PBS_log2FC)),
  day1_only_D4_vs_D1_FDR_lt_0_05 = sum(lost & results$D4_vs_D1_FDR < 0.05),
  day4_only_D4_vs_D1_FDR_lt_0_05 = sum(gained & results$D4_vs_D1_FDR < 0.05),
  primary_CRRM452 = list(
    total = length(fixed),
    unambiguous_and_testable = sum(matched),
    no_eligible_published_feature_mapping = sum(!names(fixed) %in% cotton_map$human_ensembl),
    eligible_but_not_testable = sum(names(fixed) %in% cotton_map$human_ensembl) - sum(matched),
    day1_same_direction_and_thresholds = sum(d1_matched),
    day4_same_direction_and_thresholds = sum(d4_matched),
    both_same_direction_and_thresholds = sum(d1_matched & d4_matched)
  )
)
meta$published_filtered_library_size <- y$samples$lib.size
meta$TMM_factor <- y$samples$norm.factors
write_tsv(meta, "GSE297903_manifest.tsv")
write_tsv(native, "cotton_native_differential_expression.tsv.gz")
write_tsv(results, "three_model_gene_evidence.tsv.gz")
write_tsv(census, "membership_census.tsv")
write_json(summary, file.path(output, "analysis_summary.json"), auto_unbox = TRUE,
           digits = NA, pretty = TRUE)
capture.output(sessionInfo(), file = file.path(output, "session_info.txt"))
print(census, row.names = FALSE)
print(summary[-1])
~~~~~~~~

### supplements/ifn_union_enrichment.R

<!-- source-file {"path":"results/01_discovery/supplements/ifn_union_enrichment.R","bytes":1071,"sha256":"3b8527bbbb5346816ba81329e8622958b7537ef81f714c6ce7fb7afcccc67738"} -->
~~~~~~~~r
args <- commandArgs(trailingOnly=TRUE)
terms <- c("HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE")
expected <- data.frame(members=c(388,451,452), background=c(8607,9392,9394), hits=c(79,88,89))
rows <- lapply(seq_len(nrow(expected)), function(i) {
  atlas <- readRDS(args[i])
  annotated <- unique(unlist(atlas$sets[["Hallmark2026.1.Hs"]][terms], use.names=FALSE))
  tested <- atlas$universe$human_ensembl
  panel <- atlas$members$human_ensembl
  N <- length(tested)
  K <- length(intersect(annotated, tested))
  n <- length(panel)
  k <- length(intersect(annotated, panel))
  stopifnot(N==expected$background[i],n==expected$members[i],k==expected$hits[i],all(panel %in% tested))
  data.frame(panel=n, common_tested_genes=N, hallmark_IFN_background=K, hallmark_IFN_members=k,
             background_fraction=K/N, panel_fraction=k/n, fold_enrichment=(k/n)/(K/N),
             P_one_sided_hypergeometric=phyper(k-1,K,N-K,n,lower.tail=FALSE))
})
out <- do.call(rbind,rows)
write.table(out,args[4],sep="\t",quote=FALSE,row.names=FALSE)
print(out)
~~~~~~~~

### supplements/prepare_ifn_catalog.py

<!-- source-file {"path":"results/01_discovery/supplements/prepare_ifn_catalog.py","bytes":845,"sha256":"f953b1b5d540855650f72e74e579dc90e0c7a9757266bab0f129d17258dcb9c8"} -->
~~~~~~~~python
"""Export the published type I and II interferon catalog for the airway analysis."""

import argparse
import csv
from pathlib import Path

from openpyxl import load_workbook


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("workbook", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    book = load_workbook(args.workbook,read_only=True,data_only=True)
    try:
        rows = list(book["Table S2 - Interferome Genes"].values)
    finally:
        book.close()
    if len(rows)!=2202 or tuple(rows[0])!=("Gene","IFN_Class"):
        raise ValueError("Unexpected source catalog size or headers")
    with args.output.open("w",encoding="utf-8",newline="") as f:
        csv.writer(f,delimiter="\t",lineterminator="\n").writerows(rows)


if __name__=="__main__":
    main()
~~~~~~~~

### supplements/rebuild_two_model_sensitivity.py

<!-- source-file {"path":"results/01_discovery/supplements/rebuild_two_model_sensitivity.py","bytes":4410,"sha256":"5265f55f6bc97f78a8a4fa3396930f1ac2717c4cdb670c4a95abaffe8b1fb630"} -->
~~~~~~~~python
"""Apply the archived two-model sensitivity rule to the integer-count evidence."""

import csv
import json
import sys
from collections import Counter
from pathlib import Path


def select(effects):
    signs = [direction for _, direction in effects]
    if len(signs) < 2 or len(set(signs)) != 1:
        return None
    return signs[0]


def main(recount, archive, work, output):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "discovery" / "scripts"))
    from compare_major2_crrm_membership import MODELS, native_evidence, project_models, read_table, yes
    from prepare_major2_downstream_check import needed_gene_symbols

    phase = archive / "phase05_mapping_corrected_reconstruction"
    historical = read_table(phase / "construction/experimental_consensus/all_mapped_gene_evidence.csv")
    original = read_table(phase / "tables/04_CRRM_v2_broad1980_members.csv")
    old = {r["human_ensembl"]: r["frozen_direction"] for r in original}
    check = {}
    for row in historical:
        passes = []
        for model in MODELS:
            if yes(row[f"{model}_mapped_and_tested"]):
                effect = float(row[f"{model}_log2FC"])
                q = float(row[f"{model}_FDR"])
                if q < .05 and abs(effect) > .58:
                    passes.append((model, "up" if effect > 0 else "down"))
        decision = select(passes)
        if decision:
            check[row["human_ensembl"]] = decision
    assert len(old) == 1980 and check == old

    latest = recount / "reanalysis/cotton_stat1_stat4_recount/reanalysis"
    stats, admitted = native_evidence(latest / "de", {"fdr": .05, "abs_logFC": .58})
    graph = read_table(phase / "mapping/babelgene22.9_mouse_human_one_to_one.csv")
    bridge = read_table(latest / "orthology/cotton_rat_mouse_gene_bridge.tsv")
    projection = project_models(graph, bridge, admitted, primary=True)
    tested = set().union(*(projections.keys() for projections in projection.values()))
    members = []
    for gene in sorted(tested):
        supported = []
        n_tested = 0
        for model in MODELS:
            stat = stats[model].get(projection[model].get(gene))
            if stat:
                n_tested += 1
                if stat[2]:
                    supported.append((model, "up" if stat[0] > 0 else "down"))
        direction = select(supported)
        if direction:
            row = dict(human_ensembl=gene, frozen_direction=direction,
                       direction_multiplier=1 if direction == "up" else -1,
                       n_tested_models=n_tested, n_supporting_models=len(supported),
                       supporting_models=";".join(model for model, _ in supported))
            members.append(row)

    audit = work / "reanalysis/panel_impact"
    locked = {r["human_ensembl"]: r["frozen_direction"] for r in read_table(audit / "452/core.csv")}
    rebuilt = {r["human_ensembl"]: r["frozen_direction"] for r in members}
    assert {r["human_ensembl"]:r["frozen_direction"] for r in members if r["n_supporting_models"] == 3} == locked
    symbols = {r["human_ensembl"]: r["display_symbol"] for r in historical if r["display_symbol"]}
    symbols.update({r["human_ensembl"]: r["display_symbol"] for r in read_table(audit / "452/core.csv")})
    reference = json.loads((recount / "references/A549_STAR/complete.json").read_text())
    missing = set(rebuilt) - symbols.keys()
    if missing:
        symbols.update(needed_gene_symbols(Path(reference["gtf"]), missing))
    for row in members:
        row["display_symbol"] = symbols.get(row["human_ensembl"], row["human_ensembl"])
    output.mkdir(parents=True, exist_ok=True)
    with (output / "CRRM452_扩展池成员.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(members[0]))
        writer.writeheader()
        writer.writerows(members)
    report = dict(original=1980, rebuilt=len(rebuilt), shared=len(old.keys() & rebuilt.keys()),
                  shared_same_direction=sum(rebuilt[g] == old[g] for g in old.keys() & rebuilt.keys()),
                  directions=dict(Counter(rebuilt.values())), strict_members_reproduced=len(locked),
                  two_model_only=len(rebuilt) - len(locked))
    (output / "broad_pool_audit.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report))


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
~~~~~~~~

### supplements/replay_functional_atlas.R

<!-- source-file {"path":"results/01_discovery/supplements/replay_functional_atlas.R","bytes":10425,"sha256":"cb708b20046e2ad0c05cfd7020607affe37904deb4e573b85087086a7d86c76d"} -->
~~~~~~~~r
#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(AnnotationDbi);library(org.Hs.eg.db);library(GO.db);library(jsonlite);library(digest)})
args<-commandArgs(trailingOnly=FALSE);OUT<-dirname(dirname(normalizePath(sub('^--file=','',grep('^--file=',args,value=TRUE)[1]))))
cfg<-fromJSON(file.path(OUT,'parameters/functional_comparison_plan_v1.json'))
for(k in names(cfg$inputs))stopifnot(digest(file=cfg$inputs[[k]]$path,algo='sha256')==cfg$inputs[[k]]$sha256)
snapshots<-fromJSON(file.path(OUT,'evidence/public_source_downloads.json'))
for(name in c('hallmark_2026_1.gmt','Reactome_pathways.gmt.zip','Reactome_release.json')){
 row<-snapshots[snapshots$name==name,];stopifnot(nrow(row)==1,digest(file=file.path(OUT,'data/public',name),algo='sha256')==row$sha256)
}
stopifnot(trimws(paste(readLines(file.path(OUT,'data/public/Reactome_release.json'),warn=FALSE),collapse=''))=='98')
u<-read.csv(file.path(OUT,'parameters/joint_background_452.csv'),check.names=FALSE)
q<-read.csv(file.path(OUT,'parameters/panel_452.csv'),check.names=FALSE)
stopifnot(nrow(u)==9394,nrow(q)==452,all(q$human_ensembl%in%u$human_ensembl),!anyDuplicated(u$human_ensembl))
valid<-intersect(u$human_ensembl,keys(org.Hs.eg.db,keytype='ENSEMBL'))
ann<-AnnotationDbi::select(org.Hs.eg.db,keys=valid,keytype='ENSEMBL',columns=c('SYMBOL','ENTREZID','GENENAME','GOALL','ONTOLOGYALL'))
go<-AnnotationDbi::select(GO.db,keys=unique(na.omit(ann$GOALL)),keytype='GOID',columns=c('TERM','ONTOLOGY'))
edges<-list();terms<-list();sets<-list();backgrounds<-list();mapping_audit<-list()
for(ont in c('BP','MF','CC')){
 lib<-paste0('GO_',ont);a<-unique(ann[!is.na(ann$GOALL)&ann$ONTOLOGYALL==ont,c('ENSEMBL','GOALL')]);a<-a[a$GOALL%in%go$GOID,];names(a)<-c('human_ensembl','term_id')
 edges[[lib]]<-data.frame(library=lib,a,stringsAsFactors=FALSE)
 terms[[lib]]<-unique(data.frame(library=lib,term_id=a$term_id,term=go$TERM[match(a$term_id,go$GOID)],stringsAsFactors=FALSE))
}
read_gmt<-function(path,lib){
 x<-strsplit(readLines(path,warn=FALSE),'\t',fixed=TRUE);out<-list();meta<-list()
 # Exact frozen display-symbol matching; ambiguous symbols do not silently duplicate identifiers.
 su<-split(u$human_ensembl,u$display_symbol);su<-su[lengths(su)==1]
 for(i in seq_along(x)){
  z<-x[[i]];id<-if(lib=='Reactome98')z[2]else z[1];sy<-unique(z[-c(1,2)]);mapped<-unlist(su[intersect(sy,names(su))],use.names=FALSE)
  if(length(mapped))out[[i]]<-data.frame(library=lib,human_ensembl=unique(mapped),term_id=id)
  meta[[i]]<-data.frame(library=lib,term_id=id,term=z[1],n_source_symbols=length(sy),n_mapped_common=length(unique(mapped)),n_unmapped_symbols=sum(!sy%in%names(su)))
 }
 edges[[lib]]<<-unique(do.call(rbind,out));terms[[lib]]<<-unique(do.call(rbind,meta))[,c('library','term_id','term')]
 mapping_audit[[lib]]<<-do.call(rbind,meta)
}
read_gmt(file.path(OUT,'data/public/ReactomePathways.gmt'),'Reactome98')
read_gmt(file.path(OUT,'data/public/hallmark_2026_1.gmt'),'Hallmark2026.1.Hs')
mapping<-do.call(rbind,mapping_audit);write.csv(mapping,file.path(OUT,'tables/02_reference_mapping_audit.csv'),row.names=FALSE)
all_edges<-do.call(rbind,edges);all_terms<-unique(do.call(rbind,terms));rownames(all_edges)<-NULL
con<-gzfile(file.path(OUT,'data/processed/all_background_annotation_edges.csv.gz'),'wt');write.csv(all_edges,con,row.names=FALSE);close(con)
write.csv(all_terms,file.path(OUT,'tables/03_term_dictionary.csv'),row.names=FALSE)
res<-list();coverage<-list();eligible<-list()
for(lib in names(edges)){
 a<-edges[[lib]];bg<-sort(unique(a$human_ensembl));backgrounds[[lib]]<-bg;ss<-lapply(split(a$human_ensembl,a$term_id),unique);sets[[lib]]<-ss;ss<-ss[lengths(ss)>=10&lengths(ss)<=500];eligible[[lib]]<-names(ss)
 coverage[[lib]]<-data.frame(library=lib,background_common=9394,background_annotated=length(bg),members_annotated=sum(q$human_ensembl%in%bg),up_annotated=sum(q$human_ensembl[q$frozen_direction=='up']%in%bg),down_annotated=sum(q$human_ensembl[q$frozen_direction=='down']%in%bg),n_eligible_terms=length(ss))
 for(dr in c('up','down')){
  query_all<-q$human_ensembl[q$frozen_direction==dr];query<-intersect(query_all,bg);N<-length(bg);n<-length(query)
  rr<-do.call(rbind,lapply(names(ss),function(id){
   hit<-intersect(query,ss[[id]]);K<-length(ss[[id]]);k<-length(hit)
   data.frame(library=lib,direction=dr,term_id=id,term=all_terms$term[match(paste(lib,id),paste(all_terms$library,all_terms$term_id))],N_background=N,n_query=n,K_term=K,k_overlap=k,
              p_value=phyper(k-1,K,N-K,n,lower.tail=FALSE),fold_enrichment=k/n/(K/N),
              p_full9394=phyper(k-1,K,9394-K,length(query_all),lower.tail=FALSE),
              overlap_ensembl=paste(sort(hit),collapse=';'),overlap_symbols=paste(sort(u$display_symbol[match(hit,u$human_ensembl)]),collapse=';'))
  }));res[[paste(lib,dr)]]<-rr
 }
}
r<-do.call(rbind,res);rownames(r)<-NULL;r$FDR_global_BH<-p.adjust(r$p_value,'BH');r$FDR_full9394_global_BH<-p.adjust(r$p_full9394,'BH');r$FDR_library_BH<-ave(r$p_value,r$library,FUN=function(z)p.adjust(z,'BH'));r<-r[order(r$FDR_global_BH,r$p_value,-r$k_overlap,r$library,r$term_id),]
write.csv(r,file.path(OUT,'tables/04_functional_ORA_all_terms.csv'),row.names=FALSE)
cv<-do.call(rbind,coverage);cv$significant_up<-vapply(cv$library,function(l)sum(r$library==l&r$direction=='up'&r$FDR_global_BH<.05),integer(1));cv$significant_down<-vapply(cv$library,function(l)sum(r$library==l&r$direction=='down'&r$FDR_global_BH<.05),integer(1));write.csv(cv,file.path(OUT,'tables/05_annotation_coverage.csv'),row.names=FALSE)
# Complete member-level annotation table, and a compact all452 atlas.
qe<-all_edges[all_edges$human_ensembl%in%q$human_ensembl,];qe$term<-all_terms$term[match(paste(qe$library,qe$term_id),paste(all_terms$library,all_terms$term_id))];qe$display_symbol<-q$display_symbol[match(qe$human_ensembl,q$human_ensembl)];qe$direction<-q$frozen_direction[match(qe$human_ensembl,q$human_ensembl)];write.csv(qe,file.path(OUT,'tables/06_all452_annotation_edges.csv'),row.names=FALSE)
atlas<-u[match(q$human_ensembl,u$human_ensembl),];atlas$frozen_direction<-q$frozen_direction;atlas$direction_multiplier<-q$direction_multiplier
uniq_join<-function(z)paste(sort(unique(na.omit(z))),collapse=';')
atlas$gene_name<-vapply(atlas$human_ensembl,function(id)uniq_join(ann$GENENAME[ann$ENSEMBL==id]),character(1));atlas$EntrezID<-vapply(atlas$human_ensembl,function(id)uniq_join(ann$ENTREZID[ann$ENSEMBL==id]),character(1))
for(lib in names(edges)){
 a<-qe[qe$library==lib,];atlas[[paste0(lib,'_term_count')]]<-vapply(atlas$human_ensembl,function(id)sum(a$human_ensembl==id),integer(1))
 atlas[[paste0(lib,'_terms')]]<-vapply(atlas$human_ensembl,function(id)uniq_join(paste0(a$term_id[a$human_ensembl==id],': ',a$term[a$human_ensembl==id])),character(1))
}
ifna<-sets[['Hallmark2026.1.Hs']][['HALLMARK_INTERFERON_ALPHA_RESPONSE']];ifng<-sets[['Hallmark2026.1.Hs']][['HALLMARK_INTERFERON_GAMMA_RESPONSE']];ifn<-union(ifna,ifng)
atlas$Hallmark_IFNA<-atlas$human_ensembl%in%ifna;atlas$Hallmark_IFNG<-atlas$human_ensembl%in%ifng;atlas$Hallmark_IFN_union<-atlas$human_ensembl%in%ifn
write.csv(atlas,file.path(OUT,'tables/01_all452_gene_function_atlas.csv'),row.names=FALSE)
hm<-mapping[mapping$library=='Hallmark2026.1.Hs'&grepl('INTERFERON_(ALPHA|GAMMA)_RESPONSE',mapping$term_id),];hm$n_CRRM<-vapply(hm$term_id,function(id)sum(q$human_ensembl%in%sets[['Hallmark2026.1.Hs']][[id]]),integer(1));write.csv(hm,file.path(OUT,'tables/07_IFN_reference_overlap.csv'),row.names=FALSE)
# Redundancy reduction for the display only. These representative terms are not inferred biological modules.
picked<-list()
for(lib in names(edges))for(dr in c('up','down')){
 x<-r[r$library==lib&r$direction==dr&r$FDR_global_BH<.05,];ids<-character();lim<-if(lib=='GO_BP')8 else if(lib=='Reactome98')6 else 4
 if(nrow(x))for(i in seq_len(nrow(x))){id<-x$term_id[i];g<-sets[[lib]][[id]];similar<-length(ids)>0&&any(vapply(ids,function(j)length(intersect(g,sets[[lib]][[j]]))/length(union(g,sets[[lib]][[j]]))>.5,logical(1)));if(!similar)ids<-c(ids,id);if(length(ids)>=lim)break}
 picked[[paste(lib,dr)]]<-x[x$term_id%in%ids,]
}
display<-do.call(rbind,picked);write.csv(display,file.path(OUT,'tables/08_representative_functional_terms.csv'),row.names=FALSE)
# Publicly described Wang2026 biology: identify matching pathway definitions without creating an author signature.
focus<-r[grepl('interleukin.?17|IL.?17|Toll.?like|NF.?kappa|NF.?KB|neutrophil degranulation|ZBP1|Z.?DNA|type I interferon|interferon.alpha|interferon.gamma',r$term,ignore.case=TRUE),];write.csv(focus,file.path(OUT,'tables/09_Wang2026_related_pathway_results.csv'),row.names=FALSE)
metadata_out<-list(org_Hs_eg_db=as.character(packageVersion('org.Hs.eg.db')),GO_db=as.character(packageVersion('GO.db')),org_metadata=metadata(org.Hs.eg.db),GO_metadata=metadata(GO.db),org_sqlite_sha256=digest(file=system.file('extdata','org.Hs.eg.sqlite',package='org.Hs.eg.db'),algo='sha256'),GO_sqlite_sha256=digest(file=system.file('extdata','GO.sqlite',package='GO.db'),algo='sha256'),Reactome_release=readLines(file.path(OUT,'data/public/Reactome_release.json')),Hallmark_release='2026.1.Hs',symbol_mapping='Exact frozen display-symbol match to unique symbol-to-Ensembl links within joint9394; all absent mappings recorded')
write_json(metadata_out,file.path(OUT,'evidence/annotation_provenance.json'),pretty=TRUE,auto_unbox=TRUE)
summary<-list(n_members=452,n_up=sum(q$frozen_direction=='up'),n_down=sum(q$frozen_direction=='down'),n_common_background=9394,n_primary_tests=nrow(r),primary_FDR='Global BH over all five libraries and both directions',coverage=cv,IFN_union_members=sum(atlas$Hallmark_IFN_union),IFN_union_up=sum(atlas$Hallmark_IFN_union&atlas$frozen_direction=='up'),IFN_union_down=sum(atlas$Hallmark_IFN_union&atlas$frozen_direction=='down'),outside_IFN_union=sum(!atlas$Hallmark_IFN_union),membership_changed=TRUE)
write_json(summary,file.path(OUT,'functional_summary.json'),pretty=TRUE,auto_unbox=TRUE,digits=16)
saveRDS(list(config=cfg,universe=u,members=q,atlas=atlas,edges=all_edges,dictionary=all_terms,sets=sets,backgrounds=backgrounds,results=r,display=display),file.path(OUT,'data/processed/functional_atlas.rds'))
capture.output(sessionInfo(),file=file.path(OUT,'logs/functional_R_sessionInfo.txt'))
print(cv);print(summary[c('n_primary_tests','IFN_union_members','outside_IFN_union')]);print(display[,c('library','direction','term','k_overlap','FDR_global_BH')],row.names=FALSE)
~~~~~~~~

### supplements/run_functional_atlas.py

<!-- source-file {"path":"results/01_discovery/supplements/run_functional_atlas.py","bytes":2241,"sha256":"ee107ca710d8aef9b5e98a77643f458f73122468a928493c6d694d7bb49533a3"} -->
~~~~~~~~python
"""Stage the recorded annotation inputs and execute the CRRM452 functional atlas."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
DATA = HERE.parents[2] / 'data'


def checksum(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs",type=Path,required=True)
    parser.add_argument("--workspace",type=Path,required=True)
    args = parser.parse_args()
    out = args.workspace.resolve()
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        parser.error("Use an empty annotation workspace")
    provider = HERE/"annotation_source_files.json"
    records = json.loads(provider.read_text())
    for row in records:
        source = args.inputs/row["name"]
        if not source.is_file() or checksum(source)!=row["sha256"]:
            parser.error(f"Missing or different annotation source: {row['name']}")
    for folder in ("parameters","scripts","evidence","data/public","data/processed","tables","logs"):
        (out/folder).mkdir(parents=True,exist_ok=True)
    for row in records:
        shutil.copyfile(args.inputs/row["name"],out/"data/public"/row["name"])
    with ZipFile(out/"data/public/Reactome_pathways.gmt.zip") as archive:
        (out/"data/public/ReactomePathways.gmt").write_bytes(archive.read("ReactomePathways.gmt"))
    shutil.copyfile(provider,out/"evidence/public_source_downloads.json")
    config = {"inputs":{}}
    for name, src in {
        "joint_background_452.csv":DATA / "joint_tested_background.csv",
        "panel_452.csv":DATA / "CRRM452_directional_members.csv",
    }.items():
        copy = out/"parameters"/name
        shutil.copyfile(src,copy)
        config["inputs"][name] = {"path":str(copy),"sha256":checksum(copy)}
    (out/"parameters/functional_comparison_plan_v1.json").write_text(json.dumps(config,indent=2)+"\n")
    script = out/"scripts/replay_functional_atlas.R"
    shutil.copyfile(HERE/script.name,script)
    subprocess.run(["Rscript","--vanilla",str(script)],cwd=out,check=True)


if __name__=="__main__":
    main()
~~~~~~~~

### supplements/score_airway_interferon.py

<!-- source-file {"path":"results/01_discovery/supplements/score_airway_interferon.py","bytes":14513,"sha256":"a72761347b07def68d0c1bde5b8c7e70e6fff6b7f0efcd50165c2d53410bc18c"} -->
~~~~~~~~python
"""Score the fixed CRRM partitions in two GEO airway datasets with IFN-only contrasts."""

import argparse
import csv
import gzip
import hashlib
import itertools
from io import StringIO
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


ARRAY_TREATMENTS = {"no": "Control", "IFNa": "IFN-alpha", "IFNb": "IFN-beta",
                    "IFNg": "IFN-gamma", "IFNL1": "IFN-lambda1", "IFNL3": "IFN-lambda3"}
NASAL_TREATMENTS = {"Control": "Control", "IFN-B1": "IFN-beta", "IFN-L1": "IFN-lambda1",
                    "IFN-L2": "IFN-lambda2", "IFN-L3": "IFN-lambda3", "IFN-L4": "IFN-lambda4"}


def read_geo_matrix(path):
    sample_fields = {}
    with gzip.open(path, "rt", newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row:
                continue
            tag = row[0].rstrip()
            if tag == "!series_matrix_table_begin":
                break
            if tag.startswith("!Sample_"):
                sample_fields.setdefault(tag[len("!Sample_"):], []).append(row[1:])
        else:
            raise ValueError(f"GEO matrix start marker absent in {path}")
        table_header = next(handle)
        table = [table_header]
        for line in handle:
            if line.startswith("!series_matrix_table_end"):
                break
            table.append(line)
    metadata = pd.DataFrame({"sample": sample_fields["geo_accession"][0],
                             "title": sample_fields["title"][0],
                             "source": sample_fields["source_name_ch1"][0]})
    assert metadata["sample"].is_unique
    for source_field in ("characteristics_ch1", "description"):
        for entries in sample_fields.get(source_field, []):
            fields = [v.partition(": ") for v in entries]
            if fields and all(v[1] for v in fields) and len({v[0] for v in fields}) == 1:
                label = fields[0][0]
                if label not in metadata:
                    metadata[label] = [v[2] for v in fields]
    expression = pd.read_csv(StringIO("".join(table)), sep="\t", index_col=0)
    assert tuple(expression.columns) == tuple(metadata["sample"])
    return metadata, expression


def read_platform(path, symbols):
    probes = {}
    with path.open() as handle:
        for line in handle:
            if line.startswith("!platform_table_begin"):
                break
        else:
            raise ValueError(f"Platform table missing: {path}")
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["ID"] == "!platform_table_end":
                break
            gene = symbols.get(row["GENE_SYMBOL"].strip())
            if row["CONTROL_TYPE"] == "FALSE" and gene:
                probe = row["ID"]
                if probe in probes:
                    raise ValueError(f"Duplicate mapped probe {probe}")
                probes[probe] = gene
    return probes


def bronchial_data(inputs, symbols):
    meta, signal = read_geo_matrix(inputs / "GSE209727_series_matrix.txt.gz")
    assert len(meta) == 27 and set(meta["source"]) == {"NHBE"}
    assert set(meta["treatment"]) == set(ARRAY_TREATMENTS)
    assert meta["donor no."].nunique() == 6
    assert float(signal.quantile(.5).median()) < 20 and signal.to_numpy().min() < 0
    probes = read_platform(inputs / "GPL21185_full.txt", symbols)
    keep = signal.index.intersection(probes)
    mapped = signal.loc[keep].set_axis([probes[x] for x in keep])
    expression = mapped.groupby(level=0).median()
    metadata = meta.assign(condition=meta["treatment"].map(ARRAY_TREATMENTS),
                           donor=meta["donor no."].astype(str),
                           stratum="Array")
    return metadata[["sample", "condition", "donor", "stratum"]], expression


def nasal_data(inputs):
    meta, empty_matrix = read_geo_matrix(inputs / "GSE342661_series_matrix.txt.gz")
    assert empty_matrix.empty and len(meta) == 180
    assert set(meta["source"]) == {"human nasal epithelial culture"}
    assert set(meta["time"]) == {"6h", "24h", "72h"} and set(meta["treatment"]) == set(NASAL_TREATMENTS)
    rep = meta["title"].str.extract(r"biol rep (\d+), (a|ab)$")
    assert not rep.isna().any().any() and set(rep[0]) == set("12345")
    assert (meta["route"].map({"apical-only": "a", "apical-basal": "ab"}) == rep[1]).all()
    meta = meta.assign(donor=rep[0], stratum=rep[1], condition=meta["treatment"].map(NASAL_TREATMENTS))
    table = inputs / "GSE342661_counts_tpm.matrix.gz"
    with gzip.open(table, "rt", newline="") as stream:
        header = next(csv.reader(stream, delimiter="\t"))
    assert len(header) == 181 and header.count("") == 1
    libraries = [item for item in header if item]
    library_keys = [re.sub(r"_L\d+\.genes\.results$", "", name) for name in libraries]
    assert len(set(library_keys)) == len(libraries) == 180 and set(library_keys) == set(meta["Library name"])
    library_to_sample = dict(zip(meta["Library name"], meta["sample"]))
    column_labels = [library_to_sample[key] for key in library_keys]
    matched = meta.loc[meta["time"] == "24h", ["sample","condition","donor","stratum"]].copy()
    samples = list(matched["sample"])
    assert len(samples) == 60 and matched.groupby(["condition","donor","stratum"]).size().eq(1).all()
    assert matched.groupby("condition")["donor"].nunique().eq(5).all()
    tpm = pd.read_csv(table, sep="\t", compression="gzip", skiprows=1, header=None,
                      names=["human_ensembl", *column_labels], usecols=["human_ensembl", *samples])
    tpm["human_ensembl"] = tpm["human_ensembl"].str.replace(r"\.\d+$", "", regex=True)
    tpm = tpm.loc[tpm["human_ensembl"].str.fullmatch(r"ENSG\d+")].set_index("human_ensembl")
    assert tpm.index.is_unique and np.isfinite(tpm.to_numpy()).all() and (tpm.to_numpy() >= 0).all()
    return matched, np.log2(tpm + 1)


def paired_summary(delta):
    d = np.asarray(delta)
    n = len(d)
    assert n >= 3 and np.isfinite(d).all()
    mean = float(d.mean())
    se = float(d.std(ddof=1) / np.sqrt(n))
    half_width = float(stats.t.ppf(.975, n - 1) * se)
    p = float(2 * stats.t.sf(abs(mean / se), n - 1)) if se > 0 else float(mean == 0)
    signs = np.asarray(list(itertools.product((-1, 1), repeat=n)), dtype=int)
    p_exact = float(np.mean(np.abs(signs @ d / n) >= abs(mean) - 1e-12))
    return dict(n_donors=n, observed_positive=int((d > 0).sum()), estimate=mean,
                CI95_low=mean-half_width, CI95_high=mean+half_width,
                paired_t_P=p, exact_signflip_P=p_exact)


def bh(p):
    order = np.argsort(p)
    correction = np.empty(len(p))
    scaled = p[order] * len(p) / np.arange(1, len(p)+1)
    correction[order] = np.minimum(1., np.minimum.accumulate(scaled[::-1])[::-1])
    return correction


def analyze_airway(metadata, expression, groups, signs, dataset):
    assert set(metadata["sample"]) == set(expression.columns)
    assert set(metadata["condition"]).issuperset({"Control"})
    key = ["condition", "donor", "stratum"]
    biological = (expression.loc[:, metadata["sample"]].T
                  .join(metadata.set_index("sample")[key])
                  .groupby(key, sort=True).mean().T)
    complete = np.isfinite(biological.to_numpy()).all(axis=1)
    sd = biological.std(axis=1, ddof=1)
    expressed = sd[(sd > 1e-8) & complete].index
    normalized = biological.loc[expressed].sub(biological.loc[expressed].mean(axis=1), axis=0)
    normalized = normalized.div(sd.loc[expressed], axis=0)
    results, donor_rows, coverage = [], [], []
    score_vectors = {}
    for name, genes in groups.items():
        indices = normalized.index.intersection(genes)
        assert len(indices) >= 5 and len(indices)/len(genes) >= .5, (dataset, name, len(indices))
        vectors = normalized.loc[indices].mul(signs.loc[indices], axis=0)
        score_vectors[name] = vectors.mean(axis=0)
        coverage.append(dict(dataset=dataset, score=name, nominal_members=len(genes),
                             measured_members=len(indices),
                             up_measured=int((signs.loc[indices] == 1).sum()),
                             down_measured=int((signs.loc[indices] == -1).sum())))
    series = pd.DataFrame(score_vectors)
    control = series.xs("Control", level="condition")
    for treatment in sorted(set(metadata["condition"]) - {"Control"}):
        exposed = series.xs(treatment, level="condition")
        assert exposed.index.isin(control.index).all()
        matched_delta = exposed.subtract(control.loc[exposed.index]).groupby(level="donor").mean()
        if dataset == "GSE342661":
            assert exposed.groupby(level="donor").size().eq(2).all()
        for metric in matched_delta:
            results.append(dict(dataset=dataset, cytokine=treatment, score=metric,
                                **paired_summary(matched_delta[metric])))
        d = matched_delta.reset_index().assign(dataset=dataset, cytokine=treatment)
        donor_rows.append(d)
    out = pd.DataFrame(results).merge(pd.DataFrame(coverage), on=["dataset","score"], validate="many_to_one")
    for p in ["paired_t_P", "exact_signflip_P"]:
        out[p + "_BH5"] = out.groupby("score")[p].transform(lambda x: bh(x.to_numpy()))
    return out, pd.concat(donor_rows, ignore_index=True), pd.DataFrame(coverage)


def score_partition(sets_path, panel_path, background_path, input_dir, output):
    sets = json.loads(sets_path.read_text())
    signs = pd.read_csv(panel_path, sep="\t").set_index("human_ensembl")["rebuilt_direction"].map({"up": 1,"down": -1})
    background = pd.read_csv(background_path)
    assert len(background) == background["human_ensembl"].nunique() == 9394
    assert background["display_symbol"].is_unique
    symbols = dict(zip(background["display_symbol"], background["human_ensembl"]))
    groups = {k: sets[k] for k in ("IFN-list overlap","Outside IFN lists")}
    assert len(signs) == 452 and signs.notna().all()
    assert len(groups["IFN-list overlap"]) == 89 and len(groups["Outside IFN lists"]) == 363
    assert set(groups["IFN-list overlap"]).isdisjoint(groups["Outside IFN lists"])
    assert set(groups["IFN-list overlap"]).union(groups["Outside IFN lists"]) == set(signs.index)
    catalog_path = input_dir / "Gaudet_2026_IFN_types_I_II.tsv"
    catalog = pd.read_csv(catalog_path, sep="\t").set_index("Gene")["IFN_Class"]
    assert catalog.index.is_unique and len(catalog) == 2201
    assert catalog.value_counts().to_dict() == {"Type I": 778, "Both": 765, "Type II": 658}
    rows = []
    annotations = background.set_index("human_ensembl")["display_symbol"].loc[signs.index].to_frame()
    annotations["frozen_direction"] = signs.map({1:"up",-1:"down"})
    annotations["Hallmark_IFN_reference"] = annotations.index.isin(groups["IFN-list overlap"])
    annotations["broader_IFN_class"] = annotations["display_symbol"].map(catalog)
    for label, ids in [("Common tested background",background["human_ensembl"].tolist()),
                       ("CRRM452",sets["CRRM452"]),*groups.items(),
                       ("Granule annotation subset",sets["Neutrophil degranulation"])]:
        sy = background.set_index("human_ensembl")["display_symbol"].loc[ids]
        counts = sy.map(catalog).value_counts()
        rows.append(dict(gene_set=label,n_genes=len(ids),reference_matches=int(counts.sum()),
                         type_I_only=int(counts.get("Type I",0)),type_II_only=int(counts.get("Type II",0)),
                         both_classes=int(counts.get("Both",0))))
    catalog_overlap = pd.DataFrame(rows)

    diagnostic = {"Outside-list up members": [x for x in groups["Outside IFN lists"] if signs[x]==1],
                  "Outside-list down members": [x for x in groups["Outside IFN lists"] if signs[x]==-1]}
    full_groups = dict(groups, **diagnostic)
    meta, ex = bronchial_data(input_dir, symbols)
    nasal_meta,nasal_ex = nasal_data(input_dir)
    results, donor_deltas, coverage = [], [], []
    for gse, m, e in [("GSE209727",meta,ex),("GSE342661",nasal_meta,nasal_ex)]:
        r,d,c = analyze_airway(m,e,full_groups,signs,gse)
        results.append(r); donor_deltas.append(d); coverage.append(c)
    stats_all = pd.concat(results,ignore_index=True)
    assert set(stats_all.groupby(["dataset","score"]).size()) == {5}
    output.mkdir(parents=True,exist_ok=True)
    used_inputs = [sets_path,panel_path,background_path,catalog_path,
                   input_dir/"Gaudet_Supplementary_File_S1.xlsx",input_dir/"GPL21185_full.txt",
                   input_dir/"GSE209727_series_matrix.txt.gz",input_dir/"GSE342661_series_matrix.txt.gz",
                   input_dir/"GSE342661_counts_tpm.matrix.gz"]
    audit = {
        "inputs_sha256": {str(x): hashlib.sha256(x.read_bytes()).hexdigest() for x in used_inputs},
        "scoring": "Signed mean of within-study gene z scores, donor-matched contrasts",
        "source_blocks": {"GSE209727":"all deposited study arrays, duplicate donor-condition profiles averaged",
                          "GSE342661":"24-hour TPM matrices, equal-weight contrast across source strata within donor"},
        "same_donor_tests": "paired t means and pointwise intervals; exhaustive two-sided sign flips",
        "multiplicity": "BH separately over five IFN arms, each study and each partition",
        "catalog_datasets_include_neither_GEO_series": True,
    }
    catalog_overlap.to_csv(output/"broad_IFN_catalog_overlap.tsv",sep="\t",index=False)
    annotations.to_csv(output/"CRRM452_IFN_catalog_membership.tsv",sep="\t")
    stats_all.to_csv(output/"airway_IFN_only_effects.tsv",sep="\t",index=False)
    pd.concat(coverage).to_csv(output/"airway_IFN_score_coverage.tsv",sep="\t",index=False)
    pd.concat(donor_deltas).to_csv(output/"airway_IFN_paired_donor_deltas.tsv",sep="\t",index=False)
    (output/"analysis_audit.json").write_text(json.dumps(audit,ensure_ascii=False,indent=2)+"\n")
    print(catalog_overlap.to_string(index=False))
    print(stats_all.loc[stats_all["score"].isin(groups), ["dataset","cytokine","score","n_donors","observed_positive",
           "measured_members","estimate","CI95_low","CI95_high","paired_t_P_BH5","exact_signflip_P"]].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("sets", "panel", "background", "inputs", "out"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    score_partition(args.sets,args.panel,args.background,args.inputs,args.out)
~~~~~~~~

### supplements/score_two_model_sensitivity.R

<!-- source-file {"path":"results/01_discovery/supplements/score_two_model_sensitivity.R","bytes":3494,"sha256":"617b6894e8ea6065a773f02e551176ea22abd67158d26c5e70bcee39252ed3bc"} -->
~~~~~~~~r
#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(edgeR);library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE)
archive <- args[1]
output <- args[2]
replay <- readLines(file.path(args[3], "execution/compare_primary_epithelium.R"))
split <- grep("^old <- read.csv", replay)
stopifnot(length(split)==1)

# Reuse the paired profiles and original normalization for all member-set tests.
replay <- replay[seq_len(split-1)]
replay <- replay[!grepl("^args <-|^revision <-|^audit <-",replay)]
env <- new.env()
env$revision <- archive
eval(parse(text=replay),envir=env)
objects <- env$objects
stopifnot(setequal(names(objects),c("GSE231666","GSE270463","GSE309353")))

prior <- file.path(archive,"phase05_mapping_corrected_reconstruction")
baseline <- read.csv(file.path(prior,"tables/04_CRRM_v2_broad1980_members.csv"),check.names=FALSE)
rebuilt <- read.csv(file.path(output,"CRRM452_扩展池成员.csv"),check.names=FALSE)
sets <- list(initial=baseline,integer_recount=rebuilt)
rows <- list()
for (version in names(sets)) {
  core <- sets[[version]]
  for (study in names(objects)) {
    o <- objects[[study]]
    m <- o$metadata
    genes <- intersect(core$human_ensembl, rownames(o$z))
    sign <- core$direction_multiplier[match(genes,core$human_ensembl)]
    score <- colMeans(sweep(o$z[genes,,drop=FALSE],1,sign,"*"))
    for (stratum in unique(m$stratum)) {
      use <- m$stratum==stratum
      pair <- unique(m$unit[use])
      d <- vapply(pair,function(unit) {
        a <- use & m$unit==unit & m$condition=="RSV"
        b <- use & m$unit==unit & m$condition=="mock"
        stopifnot(sum(a)==1,sum(b)==1)
        score[a]-score[b]
      },numeric(1))
      n <- length(d)
      delta <- mean(d)
      ci <- delta + c(-1,1)*qt(.975,n-1)*sd(d)/sqrt(n)
      null <- as.matrix(expand.grid(rep(list(c(-1,1)),n)))
      p <- mean(abs(drop(null %*% d)/n)>=abs(delta)-1e-12)
      rows[[length(rows)+1]] <- data.frame(version=version,cohort=study,stratum=stratum,
        n_fixed=nrow(core),n_measured=length(genes),n_pairs=n,n_positive=sum(d>0),
        mean_delta=delta,CI95_low=ci[1],CI95_high=ci[2],exact_signflip_p=p)
    }
  }
}
out <- do.call(rbind,rows)
previous <- read.csv(file.path(archive,"phase06_external_validation_figure1/tables/12_all_external_effects.csv"))
previous <- previous[previous$set=="broad1980",]
initial <- merge(out[out$version=="initial",],previous,by.x=c("cohort","stratum"),by.y=c("cohort","subset"))
stopifnot(nrow(initial)==4)
for (field in c("mean_delta","CI95_low","CI95_high","exact_signflip_p","n_positive")) {
  stopifnot(max(abs(initial[[paste0(field,".x")]]-initial[[paste0(field,".y")]]))<1e-10)
}
ages <- read.csv(file.path(prior,"validation/GSE231666/tables/05_age_specific_statistics.csv"))
legacy <- ages[ages$method=="complete44" & ages$set=="legacy70","exact_signflip_p"]
stopifnot(length(legacy)==2)
out$BH_adjusted_P <- NA_real_
for (version in names(sets)) {
  older <- out$version==version & out$cohort=="GSE231666"
  other <- out$version==version & out$cohort!="GSE231666"
  out$BH_adjusted_P[older] <- p.adjust(c(out$exact_signflip_p[older],legacy),"BH")[seq_len(2)]
  out$BH_adjusted_P[other] <- p.adjust(out$exact_signflip_p[other],"BH",n=2)
}
initial <- merge(out[out$version=="initial",],previous,by.x=c("cohort","stratum"),by.y=c("cohort","subset"))
stopifnot(max(abs(initial$BH_adjusted_P-initial$adjusted_p))<1e-10)
write.csv(out,file.path(output,"FigS1E_扩展池原代上皮对照.csv"),row.names=FALSE)
print(out)
~~~~~~~~

### supplements/write_table_s10.R

<!-- source-file {"path":"results/01_discovery/supplements/write_table_s10.R","bytes":8280,"sha256":"43623e023ffbbf6ef83f0d7701a15852606f31ec966ecfd6dc6065f03f5b24e4"} -->
~~~~~~~~r
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(openxlsx)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: write_table_s10.R RESULTS OUTPUT_XLSX")
work <- args[1]
output <- args[2]
census <- read.delim(file.path(work, "membership_census.tsv"), check.names = FALSE)
genes <- read.delim(file.path(work, "three_model_gene_evidence.tsv.gz"), check.names = FALSE,
                    na.strings = "")
qc <- fromJSON(file.path(work, "analysis_summary.json"))
stopifnot(nrow(genes) == qc$unique_three_model_common_genes_tested,
          sum(genes$membership_group != "Neither") == sum(census$total[3:5]))

membership <- census
membership$membership <- c("Day 1 total", "Day 4 total", "Both days", "Day 1 only", "Day 4 only")
membership$description <- c(
  "Cotton-rat day-1 RSV versus PBS, combined with the fixed A549 and mouse-lung contrasts.",
  "Cotton-rat day-4 RSV versus the same PBS group, combined with the fixed A549 and mouse-lung contrasts.",
  "Shared members with concordant direction at both cotton-rat times.",
  "Members specific to the analysis using day 1.",
  "Members specific to the analysis using day 4."
)
summary_row <- function(label, total, up = NA_real_, down = NA_real_, description) {
  data.frame(membership = label, total = total, up = up, down = down,
             description = description)
}
count_directions <- function(keep) {
  status <- genes$CRRM452_direction[keep]
  c(sum(status == "up", na.rm = TRUE), sum(status == "down", na.rm = TRUE))
}
fixed_tested <- !is.na(genes$CRRM452_direction)
d1_in_reference_direction <- fixed_tested & !is.na(genes$D1_membership) &
  genes$D1_membership == genes$CRRM452_direction
d4_in_reference_direction <- fixed_tested & !is.na(genes$D4_membership) &
  genes$D4_membership == genes$CRRM452_direction
stopifnot(all(!d4_in_reference_direction | d1_in_reference_direction))
fixed_census <- function(label, keep, description) {
  cuts <- count_directions(keep)
  summary_row(label, sum(cuts), cuts[1], cuts[2], description)
}
early_same_sign <- genes$membership_group == "Day 1 only" &
  sign(genes$D1_vs_PBS_log2FC) == sign(genes$D4_vs_PBS_log2FC)
summary <- rbind(
  summary_row("Genes jointly testable", nrow(genes),
              description = "Genes mapped and tested in all three models using the same eligibility criteria for both cotton-rat time points."),
  membership,
  summary_row("Day 1 members retained at day 4",
              census$total[3] / census$total[1], census$up[3] / census$up[1],
              census$down[3] / census$down[1],
              "The proportion of day-1 members also selected at day 4, overall and within direction."),
  summary_row("Jaccard index", qc$shared_membership_jaccard,
              description = "Shared members divided by the union of members from the two days."),
  summary_row("Day 1 only, same estimated sign at day 4", sum(early_same_sign),
              sum(genes$D1_membership[early_same_sign] == "up"),
              sum(genes$D1_membership[early_same_sign] == "down"),
              "Of the 217 day-1-only members, these retained the estimated cotton-rat direction at day 4 and missed the FDR or effect-size cutoff."),
  fixed_census("CRRM452 members jointly testable", fixed_tested,
               "The fraction of CRRM452 eligible for the timing analysis is 397 out of 452. Membership in the two analyses was compared within this common subset."),
  fixed_census("CRRM452 members qualifying at day 1", d1_in_reference_direction,
               "Testable CRRM452 members meeting the three-model criteria in their fixed discovery direction using day 1."),
  fixed_census("CRRM452 members qualifying at both days",
               d1_in_reference_direction & d4_in_reference_direction,
               "These 184 CRRM452 members also constitute the day-4 overlap with the fixed set.")
)
stopifnot(sum(fixed_tested) == qc$primary_CRRM452$unambiguous_and_testable,
          sum(early_same_sign) == qc$day1_only_still_same_direction_at_day4,
          sum(d1_in_reference_direction) == qc$primary_CRRM452$day1_same_direction_and_thresholds,
          sum(d4_in_reference_direction) == qc$primary_CRRM452$both_same_direction_and_thresholds)
names(summary) <- c("Result", "Overall", "Upregulated", "Downregulated", "Definition or denominator")

members <- genes[genes$membership_group != "Neither", ]
members <- members[order(match(members$membership_group, c("Both", "Day 1 only", "Day 4 only")),
                         members$gene_symbol, members$human_ensembl), ]
table <- members[, c("human_ensembl", "gene_symbol", "membership_group", "D1_membership",
                     "D4_membership", "CRRM452_direction", "A549_log2FC", "A549_FDR",
                     "mouse_log2FC", "mouse_FDR", "D1_vs_PBS_log2FC", "D1_vs_PBS_FDR",
                     "D4_vs_PBS_log2FC", "D4_vs_PBS_FDR", "D4_vs_D1_log2FC", "D4_vs_D1_FDR")]
names(table) <- c(
  "Human Ensembl ID", "Gene symbol", "Membership", "Day 1 direction", "Day 4 direction",
  "CRRM452 direction", "A549 log₂FC", "A549 FDR", "Mouse log₂FC", "Mouse FDR",
  "Cotton rat D1 vs PBS log₂FC", "Cotton rat D1 vs PBS FDR",
  "Cotton rat D4 vs PBS log₂FC", "Cotton rat D4 vs PBS FDR",
  "Cotton rat D4 vs D1 log₂FC", "Cotton rat D4 vs D1 FDR"
)

wb <- createWorkbook(title = "Table S10. Discovery time-point sensitivity")
modifyBaseFont(wb, fontName = "Arial", fontSize = 10, fontColour = "#253342")
title <- createStyle(fontName = "Arial", fontSize = 12, fontColour = "#173F59",
                     textDecoration = "bold", wrapText = TRUE, valign = "center")
header <- createStyle(fontName = "Arial", fontSize = 10, fontColour = "#FFFFFF",
                      fgFill = "#28556C", textDecoration = "bold",
                      wrapText = TRUE, valign = "center")
body <- createStyle(fontName = "Arial", fontSize = 10, fontColour = "#253342",
                    wrapText = TRUE, valign = "center")

add_table <- function(sheet, heading, data, widths, active_col, data_height) {
  addWorksheet(wb, sheet, gridLines = FALSE)
  writeData(wb, sheet, heading, startRow = 1L)
  mergeCells(wb, sheet, cols = seq_len(ncol(data)), rows = 1L)
  addStyle(wb, sheet, title, rows = 1L, cols = 1L)
  writeData(wb, sheet, data, startRow = 2L, headerStyle = header, withFilter = TRUE)
  addStyle(wb, sheet, body, rows = seq_len(nrow(data)) + 2L, cols = seq_len(ncol(data)),
           gridExpand = TRUE)
  freezePane(wb, sheet, firstActiveRow = 3L, firstActiveCol = active_col)
  setColWidths(wb, sheet, cols = seq_len(ncol(data)), widths = widths)
  setRowHeights(wb, sheet, rows = 1:2, heights = c(32, 30))
  setRowHeights(wb, sheet, rows = seq_len(nrow(data)) + 2L, heights = data_height)
}
sheet1 <- "S10A_Membership"
sheet2 <- "S10B_Member_evidence"
add_table(sheet1, "Table S10A. Effect of cotton-rat sampling time on three-model membership",
          summary, c(47, 13, 16, 16, 80), 1L, 35)
percentage_row <- which(summary$Result == "Day 1 members retained at day 4") + 2L
jaccard_row <- which(summary$Result == "Jaccard index") + 2L
addStyle(wb, sheet1, createStyle(numFmt = "0.0%"), rows = percentage_row, cols = 2:4,
         gridExpand = TRUE, stack = TRUE)
addStyle(wb, sheet1, createStyle(numFmt = "0.00"), rows = jaccard_row, cols = 2,
         stack = TRUE)
add_table(sheet2, "Table S10B. Genes meeting the three-model rule at either cotton-rat time point",
          table, c(21, 15, 17, 16, 16, 16, 14, 14, 14, 14, rep(17, 6)), 3L, 20)
addStyle(wb, sheet2, createStyle(numFmt = "0.000"), rows = seq_len(nrow(table)) + 2L,
         cols = seq.int(7, 15, by = 2), gridExpand = TRUE, stack = TRUE)
addStyle(wb, sheet2, createStyle(numFmt = "0.00E+00"), rows = seq_len(nrow(table)) + 2L,
         cols = seq.int(8, 16, by = 2), gridExpand = TRUE, stack = TRUE)
saveWorkbook(wb, output, overwrite = TRUE)
check <- read.xlsx(output, sheet = sheet2, startRow = 2L, check.names = FALSE, sep.names = " ")
stopifnot(identical(names(check), names(table)), nrow(check) == 442L,
          identical(check[["Human Ensembl ID"]], table[["Human Ensembl ID"]]),
          isTRUE(all.equal(check[["Cotton rat D4 vs D1 FDR"]], table[["Cotton rat D4 vs D1 FDR"]],
                           tolerance = 1e-13)))
cat(output, "\n", sep = "")
~~~~~~~~

### supplements/write_table_s11.R

<!-- source-file {"path":"results/01_discovery/supplements/write_table_s11.R","bytes":4867,"sha256":"a98ad090946716c0cfcd5656ade93a3a582f945126c0037de00a2592e9c20841"} -->
~~~~~~~~r
#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(openxlsx))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: write_table_s11.R WORK HALLMARK_ENRICHMENT OUTPUT")
work <- args[1]
out <- args[3]
hallmark <- read.delim(args[2], check.names = FALSE)
hallmark <- hallmark[hallmark$panel %in% c(388L, 452L), ]
stopifnot(identical(hallmark$panel, c(388L, 452L)))
names(hallmark) <- c("CRRM panel size", "Common tested genes", "Hallmark union in background",
                     "Hallmark union in CRRM", "Background proportion", "Panel proportion",
                     "Fold enrichment", "One-sided hypergeometric P")
catalog <- read.delim(file.path(work, "broad_IFN_catalog_overlap.tsv"), check.names = FALSE)
catalog$matched_proportion <- catalog$reference_matches / catalog$n_genes
names(catalog) <- c("Gene set", "Genes in set", "Compendium matches", "Type I only",
                    "Type II only", "Both classes", "Proportion matched")
stopifnot(catalog[catalog$'Gene set' == "Outside IFN lists", "Compendium matches"] == 152L)
airway <- read.delim(file.path(work, "airway_IFN_only_effects.tsv"), check.names = FALSE)
airway <- airway[airway$score %in% c("IFN-list overlap", "Outside IFN lists"), ]
airway <- airway[order(airway$dataset, airway$cytokine, airway$score), ]
airway <- airway[, c("dataset", "cytokine", "score", "nominal_members", "measured_members",
                     "n_donors", "observed_positive", "estimate", "CI95_low", "CI95_high",
                     "paired_t_P", "paired_t_P_BH5", "exact_signflip_P", "exact_signflip_P_BH5")]
stopifnot(nrow(airway) == 20L)
names(airway) <- c("GEO series", "IFN group", "CRRM partition", "Nominal members", "Measured members",
                   "Matched donors", "Positive donor contrasts", "Mean score change",
                   "Pointwise 95% CI lower", "Pointwise 95% CI upper", "Paired t P", "Paired t BH P",
                   "Exact sign-flip P", "Exact sign-flip BH P")

wb <- createWorkbook(title = "Table S11. Interferon-list overlap and IFN-only airway responses")
modifyBaseFont(wb, fontName = "Arial", fontSize = 10, fontColour = "#253342")
title <- createStyle(fontName = "Arial", fontSize = 12, fontColour = "#173F59",
                     textDecoration = "bold", wrapText = TRUE, valign = "center")
header <- createStyle(fontName = "Arial", fontSize = 10, fontColour = "#FFFFFF",
                      fgFill = "#28556C", textDecoration = "bold", wrapText = TRUE, valign = "center")
body <- createStyle(fontName = "Arial", fontSize = 10, fontColour = "#253342",
                    wrapText = TRUE, valign = "center")
sheetA <- "S11A_Hallmark_enrichment"
sheetB <- "S11B_IFN_compendium"
sheetC <- "S11C_Airway_IFN_only"

add_table <- function(sheet, heading, data, widths, frozen_col, h = 23) {
  addWorksheet(wb, sheet, gridLines = FALSE)
  writeData(wb, sheet, heading, startRow = 1L)
  mergeCells(wb, sheet, cols = seq_len(ncol(data)), rows = 1L)
  addStyle(wb, sheet, title, rows = 1L, cols = 1L)
  writeData(wb, sheet, data, startRow = 2L, headerStyle = header, withFilter = TRUE)
  addStyle(wb, sheet, body, rows = seq_len(nrow(data)) + 2L, cols = seq_len(ncol(data)),
           gridExpand = TRUE)
  freezePane(wb, sheet, firstActiveRow = 3L, firstActiveCol = frozen_col)
  setColWidths(wb, sheet, cols = seq_len(ncol(data)), widths = widths)
  setRowHeights(wb, sheet, rows = 1:2, heights = c(32, 34))
  setRowHeights(wb, sheet, rows = seq_len(nrow(data)) + 2L, heights = h)
}
format_columns <- function(sheet, data, cols, format) {
  addStyle(wb, sheet, createStyle(numFmt = format), rows = seq_len(nrow(data)) + 2L,
           cols = cols, gridExpand = TRUE, stack = TRUE)
}

add_table(sheetA, "Table S11A. Hallmark IFN-α/γ union overlap against the common tested background",
          hallmark, c(14,16,20,20,20,17,16,24), 1L)
format_columns(sheetA, hallmark, 5:6, "0.00%")
format_columns(sheetA, hallmark, 7, "0.00")
format_columns(sheetA, hallmark, 8, "0.00E+00")
add_table(sheetB, "Table S11B. Overlap with the 2,201-gene human type I/II IFN compendium",
          catalog, c(35,14,19,14,14,14,18), 2L)
format_columns(sheetB, catalog, 7, "0.0%")
add_table(sheetC, "Table S11C. Donor-matched CRRM partition responses in published IFN-only airway cultures",
          airway, c(16,16,25,13,13,13,14,16,17,17,14,16,15,16), 4L)
format_columns(sheetC, airway, 8:10, "0.000")
format_columns(sheetC, airway, 11:14, "0.00E+00")
saveWorkbook(wb, out, overwrite = TRUE)
roundtrip <- read.xlsx(out, sheet = sheetC, startRow = 2L, sep.names = " ", check.names = FALSE)
stopifnot(identical(names(roundtrip), names(airway)), nrow(roundtrip) == 20L,
          identical(roundtrip[["GEO series"]], airway[["GEO series"]]),
          isTRUE(all.equal(roundtrip[["Paired t BH P"]], airway[["Paired t BH P"]], tolerance = 1e-13)))
cat(out, "\n")
~~~~~~~~

