from pathlib import Path
import json
import os
from sys import argv
from shutil import copy2
import pandas as pd
import re

rev, replay, target = map(Path,argv[1:])
base=Path.cwd()
panel=replay/"reanalysis/panel_impact/452"
build=base/"plots"
modern="452"

def links(dest,source):
    if not source.exists():
        return
    dest.mkdir(parents=True,exist_ok=True)
    for entry in source.iterdir():
        path=dest/entry.name
        if entry.exists() and not path.exists() and not path.is_symlink():
            path.symlink_to(entry.resolve())

def work(name, source):
    root=build/name
    for folder in ("scripts","logs","figures","results","tables","parameters","data","audit"):
        if folder in ("results","tables","parameters","data"):
            links(root/folder,source/folder)
        (root/folder).mkdir(parents=True,exist_ok=True)
    return root

def stage(root,old,label,transform):
    src=(rev/old).read_text()
    src=transform(src)
    p=root/"scripts"/label
    p.write_text(src)
    return p

def norm(s):
    # Display strings only. Score keys in the frozen data API retain their original names.
    return (s.replace(r"'Neutrophil\ndegranulation'",r"'Granule\nannotation'")
            .replace("'Degranulation-annotated'","'Granule annotation'")
            .replace("'Degranulation annotation'","'Granule annotation'")
            .replace("'Degranulation'","'Granule'"))

ext=work("external",panel/"external")
stage(ext,"phase18_Result2_external_response_20261112/scripts/05_plot_figures.py","plot.py",lambda s:norm(s)
      .replace("279.5","327.5").replace("139.5,333.5","163.5,389.5")
      .replace(r"Up\n280",r"Up\n328").replace(r"Down\n108",r"Down\n124")
      .replace("xlim=(0,440)","xlim=(0,500)").replace("300,388","300,452").replace("(of 388)","(of 452)")
      .replace("label='Common 273'","label=f'Common {int(common.n_common.iloc[0])}'")
      .replace("388−gene","452−gene").replace("388-gene","452-gene"))
clin=work("clinical",panel/"clinical")
for auxiliary in ("gene_relationship_summary.json","analysis_summary.json"):
    path=clin/auxiliary
    if not path.exists():path.symlink_to(panel/"clinical"/auxiliary)
core=pd.read_csv(panel/"core.csv").set_index("human_ensembl")
cover=[]
for data in ("GSE246622","GSE246622_RMA","GSE69606","GSE105450"):
    z=pd.read_csv(panel/f"clinical/data/processed/{data}_gene_z.csv.gz",index_col=0)
    n=len(z)
    counts=core.loc[z.index].frozen_direction.value_counts()
    assert n==counts.sum()
    cover.append(dict(dataset=data,n_scored=n,n_up=counts.get("up",0),n_down=counts.get("down",0)))
pd.DataFrame(cover).to_csv(clin/"tables/06_coverage_summary.csv",index=False)
stage(clin,"clinical_otherwisehealthy_262_r1/main/scripts/07_plot_clinical_figures.py","plot.py",lambda s:norm(s)
      .replace("('n_scored',388),('n_up',280),('n_down',108)","('n_scored',452),('n_up',328),('n_down',124)")
      .replace("xlim=(-.25,.43)","xlim=(-.27,.43)"))
inc=work("clinical_incremental",panel/"clinical_incremental")
incidence=target/"分析/Result3/完整与去LCN2评分_留一预测.csv"
if not (inc/"tables/explicit_granule_prediction.csv").exists():
    (inc/"tables/explicit_granule_prediction.csv").symlink_to(incidence)
def increment(s):
    s=norm(s)
    start=s.index("for k,ds in enumerate(DS):",s.index("letter(105,13,'B')"))
    end=s.index("ax.set(",start)
    s=s[:start]+"""full=read('editorial_full_branch_models.csv')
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
"""+s[end:]
    start=s.index("for j,ds in enumerate(DS+['GSE105450']):")
    end=s.index("ax.axhline(1.5",start)
    s=s[:start]+"""perf=read('explicit_granule_prediction.csv')
for j,ds in enumerate(DS+['GSE105450']):
    for q,r in enumerate(perf[perf.dataset.eq(ds)].itertuples(index=False)):
        for k,(metric,mark) in enumerate([('logloss','s'),('Brier','o')]):
            gain=100*getattr(r,metric+'_improvement')/getattr(r,'Baseline_'+metric)
            ax.plot(gain,j+(q-.5)*.36+(k-.5)*.15,marker=mark,color=colors[ds],ms=3.8,ls='none',
                    mfc=colors[ds] if r.augmented_score=='Full 24-gene score' else 'white')
"""+s[end:]
    s=s.replace("xlim=(-2.2,7.0)","xlim=(-2.5,7.0)")
    p=s.index("letter(105,132,'F')")
    s=s[:p]+"textmm(43,182,'Filled: full; open: LCN2 omitted',va='top')\n"+s[p:]
    s=s.replace("mfc='white',ls='none',ms=3,label='Log loss'","ls='none',ms=3,label='Log loss'")
    s=s.replace("a.xaxis.set_major_locator(MaxNLocator(nbins=4))", """locator=MaxNLocator(nbins=4)
            xmin,xmax=a.get_xlim()
            a.set_xticks([v for v in locator.tick_values(xmin,xmax) if xmin<=v<=xmax])""")
    return s
stage(inc,"clinical_otherwisehealthy_262_r1/incremental/scripts/07_plot_exploratory_figure.py","plot.py",increment)

cell=work("Result4_analysis",panel/"Result4_analysis")
links(cell/"results",panel/"Result4_descriptive_analysis/results")
for filename in ("score_measurement_coverage.csv",):
    # Use the descriptive coverage in the atlas-context report.
    dst=cell/"results"/filename
    dst.unlink()
    dst.symlink_to(panel/"Result4_descriptive_analysis/results"/filename)
def cellplot(s):
    s=norm(s)
    s=s[:s.index("baseline=OUT/")]+s[s.index("plt.rcParams.update"):]
    s=s.replace("TAG='cellular_focus_r1'","TAG='CRRM452'")
    s=s.replace("len(degran)==25","len(degran)==24").replace("yticks=range(25),yticklabels=degran","yticks=range(len(degran)),yticklabels=degran")
    s="\n".join(row for row in s.splitlines() if "degran.index('PIGR')" not in row)
    s=s.replace(",'PIGR_B_cell_value':float(z.loc['PIGR','PBMC_B_cell'])","")
    s=s.replace("nominal_members=388","nominal_members=452")
    s=s.replace("'RSV history/wheeze'","'Prior RSV / wheeze'")
    s=s.replace("'Degran.'","'Granule'").replace("'Author subset'","'Source subset'")
    return s
stage(cell,"Result4_analysis/scripts/20_plot_cellular_focus_r1.py","20_plot_cellular_focus_r1.py",cellplot)
for name in ("04_score_and_test_profiles.py",):
    dst=cell/"scripts"/name
    if not dst.exists():dst.symlink_to(panel/"Result4_analysis/scripts"/name)
author=stage(cell,"Result4_analysis/scripts/10_author_scope_sensitivity.py","author_scope.py",
             lambda s:s.replace("np.zeros((len(gp),388))","np.zeros((len(gp),len(core)))"))

cv=work("Result5_analysis",panel/"Result5_analysis")
def cross(s):
    s=norm(s).replace("TAG='crossvirus_focus_r2'","TAG='CRRM452'")
    s=s.replace("'core_members':388","'core_members':452")
    s=s.replace("positions={'RRBP1':(1.7,-.92),'CFLAR':(-.2,-1.15),'ZCCHC2':(1.30,1.65),'LYN':(.30,1.05)}",
                "positions={'RRBP1':(1.72,-1.03),'CFLAR':(-.36,-1.36),'ZCCHC2':(1.35,1.65),'LYN':(.19,1.26),'TLR2':(1.50,.42),'RNF213':(.80,-1.42)}")
    s=s.replace("'Dallas discoveries (97)'","'Dallas discoveries (124)'").replace("'UK-replicated (4)'","'UK-replicated (6)'")
    s=s.replace("gene_family=776,replication_family=388","gene_family=904,replication_family=452")
    s=s.replace("yticks=range(4),yticklabels=R.display_symbol.tolist(),ylim=(3.5,-.6)",
                "yticks=range(len(R)),yticklabels=R.display_symbol.tolist(),ylim=(len(R)-.5,-.6)")
    s=s.replace("xlim=(-2.8,.15)","xlim=(min(-2.8,min(q['lower'] for q in rr)-.06),.15)")
    return s
stage(cv,"Result5_analysis/scripts/15_plot_crossvirus_focus_r2.py","plot.py",cross)

host=work("Result6_analysis",panel/"Result6_analysis")
def perturb(s):
    s=norm(s).replace("TAG='component_focus_r3'","TAG='CRRM452'")
    s=s.replace("every_gene_omission.csv","member_omission_ranges.csv")
    s=s.replace("full=float(g.full_estimate.iloc[0]);lo=g.estimate_without_gene.min();hi=g.estimate_without_gene.max()",
                "full=float(g.estimate.iloc[0]);lo=float(g.omission_min.iloc[0]);hi=float(g.omission_max.iloc[0])")
    s=s.replace("gene_omissions=len(g)","gene_omissions=int(g.members.iloc[0])")
    s=s.replace("rank_xlim=json.loads((F/'FigureS7_component_focus_r2_layout.json').read_text())['artists']['S7C']['xlim']",
                "rank_xlim=(min(-.06,min(i['lower'] for i in rr)-.004),max(.033,max(i['upper'] for i in rr)+.004))")
    s=s.replace("4 experimental replicates per group","4 published culture replicates per group")
    return s
stage(host,"Result6_analysis/scripts/17_plot_component_focus_r3.py","plot.py",perturb)

