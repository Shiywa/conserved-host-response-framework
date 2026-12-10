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
