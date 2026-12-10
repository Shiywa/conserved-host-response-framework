# Shared workflow source

These scripts stage the recorded inputs, check the gene definition, run scoring, reproduce figures, assemble supplementary tables, and compare result tables.

## workflows/build_manuscript_tables.py

<!-- source-file {"path":"workflows/build_manuscript_tables.py","bytes":29226,"sha256":"166c440ad1ce83ed9e429bde1e9a9cafff213dc1b85c4c6f3be52af9036dee87"} -->
~~~~~~~~python
from pathlib import Path
import math
import re
import sys

import numpy as np
import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


replay, target = map(Path, sys.argv[1:])
stage = Path.cwd()
source = replay / "reanalysis/panel_impact/452"
plot = stage / "plots/discovery/tables"
dest = stage / "delivery/补充表"
dest.mkdir(parents=True, exist_ok=True)
common = (
    "Analysis", "Study", "Target or contrast", "Model or metric", "Analysis units",
    "Measured members", "Estimate", "Lower bound", "Upper bound", "Interval meaning",
    "Model P", "Adjusted P", "Correction family", "Sensitivity P", "Sensitivity adjusted P", "Notes",
)


def read(rel):
    return pd.read_csv(source / rel)


def analysis(result, name):
    return pd.read_csv(target / f"分析/Result{result}/{name}.csv")


def label(value):
    if not isinstance(value, str):
        return value
    return (value.replace("CRRM388", "CRRM total").replace("CRRM25", "Full granule score")
            .replace("CRRM24", "Granule score without LCN2").replace("Neutrophil degranulation", "Granule annotation")
            .replace("BH388", "BH452").replace("degranulation", "granule annotation"))


def clean(value):
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return label(value) if value != "" else None


def add(wb, name, title, headers, records, widths=None):
    sh = wb.create_sheet(name)
    widths = widths or [min(48, max(15, len(h) + 2)) for h in headers]
    sh.sheet_view.showGridLines = False
    sh.append([title])
    sh.merge_cells(start_row=1, start_column=1, end_row=1, end_column=len(headers))
    sh["A1"].font = Font(name="Arial", size=12, color="173F59", bold=True)
    sh["A1"].alignment = Alignment(vertical="center", wrap_text=True)
    sh.row_dimensions[1].height = 31
    sh.append(list(headers))
    sh.row_dimensions[2].height = 31
    for c in sh[2]:
        c.font = Font(name="Arial", size=10, color="FFFFFF", bold=True)
        c.fill = PatternFill("solid", fgColor="28556C")
        c.alignment = Alignment(vertical="center", wrap_text=True)
    font = Font(name="Arial", size=10, color="253342")
    fill = PatternFill("solid", fgColor="F1F6F7")
    align = Alignment(vertical="center", wrap_text=True)
    for i, row in enumerate(records, 3):
        assert len(row) == len(headers)
        row = [clean(v) for v in row]
        sh.append(row)
        height = 20
        for c, v, width, h in zip(sh[i], row, widths, headers):
            c.font, c.alignment = font, align
            if i % 2:
                c.fill = fill
            if isinstance(v, float):
                c.number_format = "0.000E+00" if 0 < abs(v) < 0.001 else "0.0000"
            if isinstance(v, str):
                height = max(height, min(96, 13 * (1 + len(v) // max(8, width - 3))))
        sh.row_dimensions[i].height = height
    for i, w in enumerate(widths, 1):
        sh.column_dimensions[get_column_letter(i)].width = w
    sh.freeze_panes = "A3"
    sh.auto_filter.ref = f"A2:{get_column_letter(len(headers))}{sh.max_row}"
    sh.print_title_rows = "1:2"
    sh.sheet_properties.pageSetUpPr.fitToPage = True
    sh.page_setup.orientation = "landscape"
    sh.page_setup.fitToWidth = 1
    sh.page_setup.fitToHeight = 0
    return sh


def book():
    wb = Workbook()
    wb.remove(wb.active)
    return wb


def save(wb, name):
    file = dest / name
    wb.save(file)
    reread = load_workbook(file, read_only=False, data_only=True)
    assert reread.sheetnames == wb.sheetnames
    for x, y in zip(wb, reread):
        assert x.max_row == y.max_row and x.max_column == y.max_column and y.freeze_panes == "A3"
        for row, copy in zip(x.values, y.values):
            for original, installed in zip(row, copy):
                if isinstance(original, float):
                    assert math.isclose(original, installed, rel_tol=1e-13, abs_tol=1e-16)
                else:
                    assert original == installed
    print(name, [(x.title, x.max_row - 2) for x in reread], flush=True)


members = pd.read_csv(plot / "member_evidence.csv")
codes = {
    "UP": "Qualifying increase", "DOWN": "Qualifying decrease", "EFFECT": "Below effect-size threshold",
    "FDR": "FDR threshold not met", "FILTER": "Not tested after filtering", "MAP": "No eligible one-to-one mapping",
    "NO_ANNOT": "Not represented in reference",
}
models = ("A549", "mouse", "cotton_rat")
model_headers = ("A549", "Mouse lung", "Cotton-rat lung")

wb = book()
add(wb, "S1A_CRRM_genes", "Table S1A. The 452-gene cross-model RSV response module and discovery-model evidence",
    ["Gene symbol", "Ensembl gene ID", "CRRM direction", "Hallmark IFN-list overlap"] +
    [f"{m} {x}" for m in model_headers for x in ("log₂ fold change", "BH FDR")],
    ((r.display_symbol, r.human_ensembl, r.frozen_direction, r.Hallmark_IFN_union,
      *(getattr(r, f"{m}_{f}") for m in models for f in ("log2FC", "FDR")))
     for r in members.itertuples(index=False)))

terms = []
for fig in ("Fig1C", "Fig1D", "FigS1C"):
    terms.append(pd.read_csv(plot / f"{fig}_terms.csv").assign(panel=fig))
ora = pd.read_csv(source.parent / "discovery/tables/04_functional_ORA_all_terms.csv")
focus = ora.loc[(ora.direction.eq("down") & ora.term_id.isin([
    "GO:0007169", "GO:0005874", "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"
])) | (ora.direction.eq("down") & ora.term.str.contains("dynein intermediate chain binding"))]
terms.append(focus.assign(panel="Section 3.1"))
add(wb, "S1B_Functions", "Table S1B. Displayed and discussed functional enrichments in CRRM452",
    ("Figure panel / text", "Resource", "CRRM direction", "Term ID", "Function or pathway",
     "Background genes", "Annotated CRRM genes", "Genes in term", "CRRM overlap", "Fold enrichment",
     "Hypergeometric P", "Global BH FDR"),
    pd.concat(terms).loc[:, ["panel", "library", "direction", "term_id", "term", "N_background",
                              "n_query", "K_term", "k_overlap", "fold_enrichment", "p_value",
                              "FDR_global_BH"]].itertuples(index=False, name=None))
wang = pd.read_csv(plot / "Fig1E_Wang_gene_comparison.csv")
add(wb, "S1C_Wang_comparison", "Table S1C. Gene-level comparisons with Wang et al. [6]",
    ["Gene symbol", "Ensembl gene ID", "CRRM member"] + [
        f"{m} {field}" for m in model_headers for field in ("native gene", "log₂ fold change", "BH FDR", "status")],
    ((r.gene, r.human_ensembl, r.CRRM_member,
      *(value for m in models for value in (getattr(r, f"{m}_native_gene"), getattr(r, f"{m}_native_log2FC"),
          getattr(r, f"{m}_native_FDR"), codes[getattr(r, f"{m}_evidence_code")])))
     for r in wang.itertuples(index=False)))
responses = pd.read_csv(plot / "Fig1G_epithelial_estimates.csv")
broad = pd.read_csv(plot / "FigS1E_core_and_expanded.csv")
rows = []
for r in responses.itertuples():
    p, method = (r.primary_Holm_P, "Holm across two contrasts") if r.component == "CRRM total" else (r.FDR_secondary_BH, "BH across 12 contrasts")
    rows.append((r.cohort, r.stratum, r.component, r.n_measured, r.n_units, r.n_positive,
                 r.mean_delta, r.CI95_low, r.CI95_high, r.exact_signflip_p, p, method))
for r in broad[broad["set"].eq("expanded")].itertuples():
    method = "BH across four age-stratum comparisons" if r.cohort == "GSE231666" else "BH across two studies"
    rows.append((r.cohort, r.stratum, "Expanded pool (2,153)", r.n_measured, r.n_pairs, r.n_positive,
                 r.mean_delta, r.CI95_low, r.CI95_high, r.exact_signflip_p, r.BH_adjusted_P, method))
add(wb, "S1D_Human_response", "Table S1D. Paired RNA score changes in published primary human airway cultures",
    ("Dataset", "Stratum", "Score component", "Measured genes", "Pairs", "Positive pairs", "Mean paired change",
     "95% CI lower", "95% CI upper", "Exact sign-flip P", "Adjusted P", "Correction"), rows)
save(wb, "TableS1_452基因与功能.xlsx")


def effect_rows(frame, question, dataset, target_cols, *, interval="Pointwise 95% CI", method=None,
                n=(), measured=None, adjusted=None, family=None, sens=None, sens_adj=None, note=None):
    def fmt(r, cols):
        return " / ".join(str(v) for k in cols if (v := clean(r.get(k))) is not None)
    for r in frame.to_dict("records"):
        yield (question, r.get(dataset), fmt(r, target_cols), r.get(method, method),
               fmt(r, n), r.get(measured), r.get("effect", r.get("estimate")),
               r.get("CI95_low", r.get("lower", r.get("welch_lower"))),
               r.get("CI95_high", r.get("upper", r.get("welch_upper"))), interval,
               r.get("p_value", r.get("P")), r.get(adjusted), r.get(family, family),
               r.get(sens), r.get(sens_adj), r.get(note, note))


def pivot(frame, column, value, order=None):
    d = frame.pivot(index="human_ensembl", columns=column, values=value)
    if order is not None:
        d = d.reindex(columns=order)
    return members[["human_ensembl", "display_symbol", "frozen_direction"]].join(d, on="human_ensembl")


wb = book()
external = read("external/tables/07_primary_response_effects.csv")
ext_order = external.contrast_key.tolist()
ext_rows = list(effect_rows(external, "Primary total score", "dataset", ("label",), method="design",
                 n=("n_units", "n_RSV", "n_control"), measured="n_measured", adjusted="primary_Holm_P",
                 family="Holm across 7 comparisons", sens="permutation_p", sens_adj="permutation_Holm_P"))
for file, name, axes, ncols, measure, q, family in (
    ("08_primary_functional_effects.csv", "Fixed annotation subset", ("label", "branch"),
     ("n_units", "n_RSV", "n_control"), "n_measured", "FDR_BH49", "BH across 49 tests"),
    ("09_directional_component_effects.csv", "Directional contribution", ("label", "component"),
     ("n_units", "n_RSV", "n_control"), "n_measured", "FDR_BH14", "BH across 14 tests"),
    ("13_common_member_sensitivity.csv", "Common-member sensitivity", ("contrast_key",),
     (), "n_common", None, None),
    ("15_airway_time_effects.csv", "Airway time course", ("background", "time_h"),
     ("n_donors",), None, "FDR_BH_within_background", "BH within donor background"),
    ("18_mouse_strain_time_effects.csv", "Mouse strain by day", ("strain", "time_d"),
     ("n_RSV", "n_control"), None, "FDR_BH10", "BH across 10 comparisons"),
    ("19_human_challenge_effects.csv", "Adult challenge paired changes", ("time_d", "target"),
     ("n_infected", "n_uninfected"), None, "secondary_BH", "BH across secondary contrasts"),
    ("21_additional_context_effects.csv", "Additional mouse and hamster contexts", ("contrast_key",),
     (), None, None, None),
):
    frame = read(f"external/tables/{file}")
    if "dataset" not in frame:
        frame["dataset"] = {"15": "GSE247298", "18": "GSE112956", "19": "GSE155237 / GSE166161"}[file[:2]]
    ext_rows.extend(effect_rows(frame, name, "dataset", axes, n=ncols, measured=measure, adjusted=q,
                                family=family, sens="exact_signflip_p"))
ext_coverage = read("external/tables/04_coverage_summary.csv")
for r in ext_coverage.itertuples():
    ext_rows.append(("Measurement coverage", r.dataset, "Total CRRM", "Variable and mapped",
                     None, r.n_scored, None, None, None, None, None, None, None, None, None,
                     f"{r.n_up} up-directed / {r.n_down} down-directed members"))
add(wb, "S2A_Summary", "Table S2A. External CRRM score effects, annotation subsets and sensitivity analyses",
    common, ext_rows)
native = pivot(read("external/tables/10_external_gene_effects.csv"), "contrast_key",
               "log_expression_effect", ext_order)
add(wb, "S2B_Gene_directions", "Table S2B. Native log-expression effects for the 452 CRRM members",
    ("Human Ensembl ID", "Gene symbol", "Discovery direction", *ext_order), native.itertuples(index=False, name=None))
save(wb, "TableS2_外部验证.xlsx")

wb = book()
c = "clinical/tables/"
main = read(c+"09_total_clinical_effects.csv")
clinical = list(effect_rows(analysis(3,"临床总分_协变量模型"), "Total score covariate models", "dataset",
                            ("model",), method="covariates", n=("n",), adjusted="adjusted_model_BH2_P",
                            family="BH across 2 adjusted total-score comparisons"))
clinical += list(effect_rows(main, "Prespecified total-score comparison", "dataset", ("positive", "reference"),
                             method="Welch / label resampling", n=("n_positive", "n_reference"),
                             measured="n_measured", adjusted="primary_Holm_P", family="Holm across 2 severity contrasts",
                             sens="resampling_P", sens_adj="resampling_Holm_P"))
clinical += list(effect_rows(analysis(3, "三队列_七功能子集"), "Fixed annotation subset", "dataset",
                             ("positive", "reference", "branch"), n=("n_positive", "n_reference"),
                             measured="n_measured_branch", adjusted="BH_adjusted_P", family="adjustment_family"))
for file, question, cols, q, note in (
    ("11_directional_contributions.csv", "Directional contribution", ("component",), "BH_adjusted_P", None),
    ("30_covariate_adjusted_branch_sensitivity.csv", "Covariate-adjusted annotation subset", ("contrast", "branch", "model"),
     "BH14_adjusted_branch_sensitivity_P", "Uses study-specific age and sex covariates."),
    ("21_common_member_sensitivity.csv", "Common-member sensitivity", ("positive", "reference"), None, None),
    ("23_RMA_source_sensitivity.csv", "Whole-blood RMA sensitivity", ("score", "contrast", "branch"), None, None),
    ("24_hospitalization_study_strata.csv", "Hospitalization by source stratum", ("stratum",), None, None),
):
    frame = read(c+file)
    if "dataset" not in frame:
        frame["dataset"] = "GSE105450" if file.startswith("24") else "GSE246622"
    clinical += list(effect_rows(frame, question, "dataset", cols, n=("n_positive","n_reference"),
                                 measured="n_common", adjusted=q, note=note))
recovery = analysis(3, "配对恢复_总分与功能子集").assign(dataset="GSE69606")
clinical += list(effect_rows(recovery, "Paired recovery", "dataset", ("metric", "contrast"),
                             n=("n_pairs",), adjusted="branch_BH7_P", family="BH across 7 fixed subsets",
                             sens="exact_signflip_P", sens_adj="branch_signflip_BH7_P"))
add(wb, "S3A_Summary", "Table S3A. Pediatric clinical score differences, covariates and recovery", common, clinical)
raw = pivot(read(c + "12_clinical_gene_effects.csv"), "dataset", "log_expression_effect",
            ["GSE105450", "GSE246622", "GSE69606"])
adj = read(c + "27_infection_severity_gene_map.csv")
raw = raw.merge(adj.drop(columns=["display_symbol", "frozen_direction"]), on="human_ensembl", how="left",
                validate="one_to_one")
add(wb, "S3B_Gene_effects", "Table S3B. Native clinical log-expression effects for all 452 CRRM members",
    ("Human Ensembl ID", "Gene symbol", "Discovery direction", "GSE105450 inpatient minus outpatient",
     "GSE246622 severe minus mild", "GSE69606 severe minus mild", "GSE246622 adjusted mild minus healthy",
     "GSE246622 adjusted severe minus mild"), raw.itertuples(index=False, name=None))
save(wb, "TableS3_临床关联与恢复.xlsx")

wb = book()
h = "clinical_incremental/tables/"
supp = []
for file, block, cols, model, n, measured, q, corr, sens in (
    ("07_LCN2_ablation_effects.csv", "Member omission", ("target", "role"), "Welch",
     ("n_positive","n_reference"), "n_measured", "ablation_Holm2_P", "Holm across severity contrasts", None),
    ("08_conditional_clinical_models.csv", "LCN2-omitted score", ("target","role"), "model",
     ("n_positive","n_reference"), None, "strict_Holm2_P", "Holm for the designated severity models", None),
    ("10_every_gene_omission_influence.csv", "One additional member omitted", ("omitted_symbol",), "model",
     ("n",), "n_remaining", None, None, None),
    ("14_paired_recovery_ablation.csv", "Paired recovery with comparator scores", ("metric",), "Paired change",
     ("n_pairs",), None, None, None, "exact_signflip_P"),
    ("17_measured_composition_models.csv", "Measured CyTOF composition", ("target",), "model",
     ("n",), None, "composition_Holm2_P", "Holm across 2 composition models", None),
):
    frame = read(h + file)
    if "dataset" not in frame:
        frame["dataset"] = "GSE69606"
    if file.startswith("08"):
        frame = frame[frame.target.eq("CRRM24") & frame.dataset.isin(["GSE246622","GSE69606"])
                      & frame.model.isin(["Clinical","Clinical+IFNUnion","Clinical+Zhang10","Clinical+Zhang10+IFNUnion"])]
    if file.startswith("10"):
        frame = frame[frame.model.eq("Clinical")]
        for dataset, group in frame.groupby("dataset"):
            effects = group.effect.dropna()
            supp.append(("One additional member omitted", dataset, "LCN2-omitted granule score",
                         "Clinical model", str(group.n.iloc[0]), group.n_remaining.iloc[0],
                         None, effects.min(), effects.max(), "Range across member omissions",
                         None, None, None, None, None, f"{len(effects)} member omissions"))
        continue
    supp.extend(effect_rows(frame, block, "dataset", cols, method=model, n=n, measured=measured,
                            adjusted=q, family=corr, sens=sens))
full = analysis(3,"完整24基因子集_编辑所需条件模型")
supp += list(effect_rows(full, "Full 24-gene score", "dataset", ("subset", "role"), method="model",
                         n=("n",), measured="measured_members", adjusted="joint_model_Holm2_P",
                         family="Holm across 2 severity contrasts in the joint model"))
prediction = analysis(3, "完整与去LCN2评分_留一预测")
for r in prediction.itertuples():
    for metric in ("logloss","Brier","AUC"):
        base, aug = getattr(r,"Baseline_"+metric), getattr(r,"Augmented_"+metric)
        description = (f"{r.n_positive} / {r.n_reference}", r.n_measured_subset)
        tail = (None,) * 8 + ("Descriptive comparison.",)
        supp.append(("Within-cohort leave-one-profile-out evaluation", r.dataset, r.augmented_score,
                     {"logloss": "Log loss", "Brier": "Brier loss", "AUC": "AUC"}[metric],
                     *description,
                     (base-aug if metric != "AUC" else aug-base), *tail))
        for result, value in (("Reference", base), ("Augmented", aug)):
            supp.append(("Within-cohort leave-one-profile-out absolute performance", r.dataset,
                         r.augmented_score, f"{result} {metric}", *description, value, *tail))
add(wb, "S4_Key_results", "Table S4. Granule score conditional associations, composition and within-cohort evaluation", common, supp)
save(wb, "TableS4_稳健性与增量.xlsx")

wb = book()
cell = []
for name, block, targets, n, method, p, q, interval in (
    ("细胞定位_主要效应","Primary cellular score",("cell_identity","score"),("case_units","control_units"),
     "design","resampling_P","adjusted_P","Pointwise 95% CI"),
    ("细胞评分_测量敏感性","Measurement sensitivity",("cell_identity","score"),("case_units","control_units"),
     "measurement_method","resampling_P","descriptive_BH8_P","Pointwise 95% CI"),
    ("气道上皮_三状态配对效应","Matched airway exposure states",("comparison","score"),("paired_donors","matched_donor_times"),
     "scope","resampling_P","adjusted_P","Pointwise 95% CI"),
    ("PBMC_组成标准化","Four-lineage composition",("endpoint","score"),("case_units","control_units"),
     "model",None,None,"95% participant-bootstrap CI"),
):
    frame = analysis(4,name)
    if name == "细胞定位_主要效应":
        frame = frame[~frame.score.isin(["Up","Down","Degranulation without LCN2"])]
    if name == "细胞评分_测量敏感性":
        frame = frame[frame.score.isin(["CRRM388","CRRM total","Outside IFN lists","Neutrophil degranulation"])]
    if "source_label" not in frame:
        frame["source_label"] = "Infant PBMC" if name.startswith("PBMC") else "Berg airway ALI"
    cell += list(effect_rows(frame, block, "source_label", targets, interval=interval,
                             method=method, n=n, adjusted=q, sens=p, family="correction_family"))
cell += list(effect_rows(read("Result4_analysis/results/minimum_cell_sensitivities.csv").query("score == 'CRRM388'"),
                         "Minimum cells per profile", "source_label", ("cell_identity","score","minimum_cells"),
                         n=("case_units","control_units"), sens="resampling_P", adjusted="adjusted_P"))
for file, block in (
    (source / "Result4_analysis/results/PBMC_covariate_adjusted_effects.csv", "Age- and sex-adjusted PBMC"),
    (stage / "plots/Result4_analysis/results/PBMC_author_scope_effects.csv", "Source-defined PBMC cell subset"),
):
    frame = pd.read_csv(file).assign(study="GSE283746")
    frame = frame[frame.score.isin(["CRRM388","Outside IFN lists","Neutrophil degranulation"])]
    if "endpoint" in frame:
        frame = frame[frame.endpoint.eq("RSV_vs_Healthy")]
    cell += list(effect_rows(frame, block, "study", ("cell_identity","score"), n=("case_units","control_units"),
                             adjusted="adjusted_P", family="correction_family"))
for r in analysis(4,"人源图谱_评分覆盖").query("score in ['CRRM388','CRRM total']").itertuples():
    cell.append(("Descriptive atlas coverage", r.study_id, r.source_label, "Total score",
                 str(r.reference_units), r.scored_variable_members, None, None, None, None,
                 None, None, None, None, None, "Source-specific scores are standardized within each source."))
add(wb,"S5_Key_results","Table S5. Cellular source scope, RNA score effects and sensitivity analyses",common,cell)
save(wb,"TableS5_细胞定位.xlsx")

wb = book()
cross = []
for name, block, cols, n, method, q, sens, interval in (
    ("跨病毒_评分效应","Virus score comparison",("comparison","cell","score"),("n_case","n_control"),
     "family","adjusted_P","resampling_P","Pointwise 95% CI"),
    ("跨病毒_敏感性模型","Virus score sensitivity",("key","score"),("n_case","n_control"),
     "method","adjusted_P_BH7",None,"Pointwise 95% CI"),
    ("跨病毒_PBMC组成标准化","PBMC composition",("score",),("n_RSV","n_COVID","n_healthy_reference"),
     "method",None,None,"95% participant-bootstrap CI"),
    ("跨病毒_DC时间匹配","Matched DC sampling",("cell","time","comparison","score"),("n_donors",),
     "Donor-paired", "adjusted_P_BH3","exact_signflip_P","Pointwise 95% CI"),
):
    frame = analysis(5,name)
    if name == "跨病毒_评分效应":
        direct = frame.key.isin(["Dallas_RSV_Influenza","UK_RSV_Influenza","Dallas_RSV_Rhinovirus"])
        subsets = frame.score.isin(["IFN-alpha","IFN-gamma","TNF / NF-kB","TLR signaling",
                                   "Neutrophil degranulation","RTK signaling","Microtubule",
                                   "IFN-list overlap","Outside IFN lists","Up contribution","Down contribution"])
        pbmc = frame.key.str.contains("PBMC_") & frame.key.str.endswith("_RSV_COVID")
        frame = frame[frame.score.isin(["CRRM388","CRRM total"]) | (direct & subsets) | (pbmc & frame.score.isin(
            ["IFN-list overlap","Outside IFN lists","Neutrophil degranulation"]))]
    if name == "跨病毒_敏感性模型":
        frame = frame[frame.method.ne("Leave one biological unit out") &
                      (frame.score.isin(["CRRM388","CRRM total"]) | (frame.key.str.endswith("_RSV_COVID") &
                       frame.method.eq("Signed transcriptome rank") &
                       frame.score.isin(["Outside IFN lists","Neutrophil degranulation"])))]
    if name == "跨病毒_DC时间匹配":
        frame = frame[frame.score.isin(["CRRM388","CRRM total","IFN-list overlap","Outside IFN lists"])]
    if "source" not in frame:
        frame["source"] = "Infant PBMC" if "PBMC" in name else "CD1c+ DC" if "DC" in name else None
    cross += list(effect_rows(frame, block, "source", cols, n=n, method=method, interval=interval,
                              adjusted=q, family="correction_family", sens=sens))
replicas = read("Result5_analysis/results/replicated_genes_age_sex_sensitivity.csv")
discovery = read("Result5_analysis/results/discovery_gene_differences.csv")
for r in replicas.itertuples():
    d = discovery[discovery.key.eq("Dallas_RSV_Influenza") & discovery.human_ensembl.eq(r.human_ensembl)].iloc[0]
    cross.append(("Dallas gene-level discovery", "GSE38900", r.display_symbol, "RSV minus influenza",
                  "91 / 16", 1, d.aligned_gene_effect, d.lower, d.upper, "Pointwise 95% Welch CI", d.P,
                  d.adjusted_P, "BH across 904 planned Dallas tests", None, None, "Direction-aligned log-expression effect"))
    cross.append(("UK gene-level replication", "GSE42026", r.display_symbol, "RSV minus influenza",
                  "22 / 19", 1, r.aligned_gene_effect_replication, r.lower_x, r.upper_x, "Pointwise 95% Welch CI",
                  r.P_x, r.adjusted_P_replication, "BH across 452 hypotheses", None, None, "Direction-aligned log-expression effect"))
    cross.append(("Dallas age- and sex-adjusted gene effect", "GSE38900", r.display_symbol, "HC3",
                  "91 / 16", 1, r.estimate, r.lower_y, r.upper_y, "Pointwise 95% CI", r.P_y,
                  r.adjusted_P_BH388, "BH across 452 hypotheses", None, None, None))
add(wb,"S6_Key_results","Table S6. Cross-virus host RNA score comparisons and gene-level replication",common,cross)
save(wb,"TableS6_跨病毒比较.xlsx")

wb = book()
host = []
for name, block, target_cols, method, n, adj, family, sens, sens_adj in (
    ("宿主扰动_评分效应","Published host perturbation contrasts",("key","celltype","score"),"method",
     ("n_case","n_control"),"adjusted_P","family","exact_P","exact_adjusted_P"),
    ("RelA_上皮身份与组成","Epithelial identity and composition",("score",),"method",
     ("n_case","n_control"),"adjusted_P_BH9","BH across 9 sensitivity estimates",None,None),
    ("宿主扰动_细胞数阈值敏感性","Minimum cells per profile",("celltype","score","minimum_cells"),"method",
     ("n_case","n_control"),"adjusted_P","family","exact_P",None),
):
    frame = analysis(6,name)
    if name == "宿主扰动_评分效应":
        intervention = frame.scope.eq("Intervention")
        total = frame.score.isin(["CRRM388","CRRM total"])
        main = (frame.key.eq("BRD4_Airway") | frame.score.isin(["CRRM388","CRRM total","IFN-list overlap","Outside IFN lists"]))
        relative = frame.score.str.contains("minus IFN-list overlap",regex=False)
        frame = frame[(intervention & ((frame.method.eq("Primary") & main)
                     | total | (frame.method.eq("Rank") & frame.key.eq("BRD4_Airway") & relative)))
                     | (~intervention & frame.key.eq("BRD4_Airway") & total & frame.method.eq("Primary"))]
    if name == "宿主扰动_细胞数阈值敏感性":
        frame = frame[frame.score.isin(["CRRM388","CRRM total"]) & frame.family.str.startswith("Intervention")]
    if "source" not in frame:
        frame["source"] = "GSE291797"
    host += list(effect_rows(frame,block,"source",target_cols,method=method,n=n,adjusted=adj,
                             family=family,sens=sens,sens_adj=sens_adj))
for r in analysis(6,"宿主扰动_成员遗漏范围").query("key in ['BRD4_Airway','RelA_Epithelial_cell']").itertuples():
    host.append(("Single-gene omission", None, f"{r.key} / {r.score}", None, None, r.members,
                 r.estimate, r.omission_min, r.omission_max, "Minimum and maximum after omission",
                 None, None, None, None, None, None))
for r in analysis(6,"宿主扰动_临床基因层面对应").itertuples():
    host.append(("RNA effect correspondence", "GSE179353 and clinical data", r.clinical_contrast,
                 "Spearman correlation; permutation", None, r.members, r.rho, None, None, None,
                 r.permutation_P,r.adjusted_P_BH3,"BH across 3 contrasts",None,None,
                 f"{r.directionally_aligned} of {r.nonzero_pairs} nonzero pairs in expected direction"))
add(wb,"S7_Key_results","Table S7. Host perturbation score differences, composition and clinical correspondence",common,host)
save(wb,"TableS7_宿主干预.xlsx")

archive_wording = {
    "Broader-pool comparison and archived positions": "Expanded-pool comparison",
    "The age-family denominator retains two historical 70-gene comparator positions. The revised CRRM contains 452 genes.":
    "The age-stratum adjustment family includes two comparisons for the earlier 70-gene comparator.",
}
wb=load_workbook(target/"补充表/TableS8_统计设计.xlsx")
for sh in wb:
    for row in sh:
        for c in row:
            if isinstance(c.value,str) and c.value in archive_wording:
                c.value=archive_wording[c.value]
save(wb,"TableS8_统计设计.xlsx")
~~~~~~~~

## workflows/editorial_checks.py

<!-- source-file {"path":"workflows/editorial_checks.py","bytes":4098,"sha256":"52f75a00e1b80da7db121b22a8bf1089e7fc255e0eaf00f5c36cffed2e6df5e3"} -->
~~~~~~~~python
"""Export editor-requested full-subset estimates and Fig. S7 plot values."""

import ast
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def clinical_models(panel):
    root = panel / "clinical_incremental"
    script = root / "scripts/clinical_incremental.py"
    module = ast.parse(script.read_text())
    functions = [node for node in module.body if isinstance(node, ast.FunctionDef)
                 and node.name in {"hc3", "welch", "adjust"}]
    assert len(functions) == 3
    env = {"np": np, "stats": stats}
    exec(compile(ast.Module(body=functions, type_ignores=[]), str(script), "exec"), env)
    hc3, welch, adjust = (env[name] for name in ("hc3", "welch", "adjust"))
    samples = pd.read_csv(root / "tables/05_exploratory_sample_scores.csv")
    available = pd.read_csv(root / "tables/06_score_eligibility.csv")
    declared = pd.read_csv(root / "tables/08_conditional_clinical_models.csv")
    models = ["Clinical", "Clinical+Zhang10", "Clinical+IFNUnion", "Clinical+Zhang10+IFNUnion"]
    rows = []
    for dataset in ("GSE246622", "GSE69606"):
        c = samples.loc[samples.dataset.eq(dataset)].set_index("sample_id")
        prior = declared.loc[declared.dataset.eq(dataset) & declared.target.eq("CRRM24")].set_index("model")
        covered = available.loc[available.dataset.eq(dataset) & available.set_name.eq("CRRM25")].iloc[0]
        assert covered.n_nominal == 24 and covered.eligible
        base_fields = dict(dataset=dataset, subset="Full Reactome R-HSA-6798695",
                           member_count=24, measured_members=int(covered.n_measured))
        for model in models:
            record = prior.loc[model]
            design = pd.read_csv(root / record.design_file)
            cols = design.columns[1:-1].tolist()
            matrix = design[cols].to_numpy()
            score = c.loc[design.sample_id, "score_CRRM25"].to_numpy()
            replayed = hc3(design.outcome_score, matrix, cols)
            for field in ("effect", "CI95_low", "CI95_high", "p_value"):
                np.testing.assert_allclose(replayed[field], record[field], atol=1e-11, rtol=1e-8)
            if model == "Clinical":
                high = design.high.astype(bool)
                rows.append(dict(**base_fields, model="Unadjusted Welch", n=len(score),
                                 n_positive=int(high.sum()), n_reference=int((~high).sum()),
                                 **welch(score, high)))
            rows.append(dict(**base_fields, model=model, **hc3(score, matrix, cols)))
    table = pd.DataFrame(rows)
    joint = table.model.eq("Clinical+Zhang10+IFNUnion")
    assert joint.sum() == 2 and len(table) == 10
    table["joint_model_Holm2_P"] = np.nan
    table.loc[joint, "joint_model_Holm2_P"] = adjust(table.loc[joint, "p_value"], n=2)
    table["role"] = "Editorial sensitivity requested after first decision"
    table.to_csv(root / "tables/editorial_full_branch_models.csv", index=False)
    print(table.loc[joint, ["dataset", "effect", "CI95_low", "CI95_high", "joint_model_Holm2_P"]].to_string(index=False))


def host_plot_values(panel):
    root = panel / "Result6_analysis"
    source = (root / "scripts/host_clinical_correspondence.py").read_text()
    marker = "al.to_csv(OUT/'results/clinical_gene_alignment.csv',index=False)"
    assert source.count(marker) == 1
    code = source.replace(marker, """
previous=pd.read_csv(OUT/'results/clinical_gene_alignment.csv')
pd.testing.assert_frame_equal(al,previous,check_exact=False,rtol=1e-10,atol=1e-12)
pd.DataFrame(points).to_csv(OUT/'results/clinical_gene_alignment_points.csv',index=False)
pd.DataFrame(dict(human_ensembl=cx.index,recovery_minus_acute_log_effect=recovery,n_pairs=15)).to_csv(OUT/'results/frozen_recovery_gene_vector.csv',index=False)
""")
    script = root / "scripts/export_host_plot_values.py"
    script.write_text(code)
    subprocess.run([sys.executable, "-B", str(script)], check=True)


if __name__ == "__main__":
    panel = Path(sys.argv[1])
    clinical_models(panel)
    host_plot_values(panel)
~~~~~~~~

## workflows/export_crrm452_review.R

<!-- source-file {"path":"workflows/export_crrm452_review.R","bytes":5111,"sha256":"2fb418cd0118da970375ba2c2f51c5e864992a4621f183cf2b68a62f3575d547"} -->
~~~~~~~~r
#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(openxlsx))
args <- commandArgs(trailingOnly=TRUE)
audit <- args[1]
output <- args[2]
read_table <- function(name) {
  read.delim(file.path(audit,'comparison_tables',paste0(name,'.tsv')), check.names=FALSE,
             stringsAsFactors=FALSE, na.strings=c('','NA'), quote='"')
}

overview <- read_table('Overview')

wb <- createWorkbook(creator='CRRM revision')
title <- createStyle(fontName='Arial', fontSize=13, textDecoration='bold',
                     fgFill='#143047', fontColour='#FFFFFF', valign='center')
header <- createStyle(fontName='Arial', fontSize=10, textDecoration='bold',
                      fgFill='#D9E8F0', fontColour='#143047', wrapText=TRUE, valign='center')
body <- createStyle(fontName='Arial', fontSize=10, valign='top')
wrap <- createStyle(fontName='Arial', fontSize=10, valign='center', wrapText=TRUE)
numbers <- createStyle(numFmt='0.000000')
p_small <- createStyle(numFmt='0.000E+00')
loss <- createStyle(fgFill='#FCE3DF', fontColour='#842C24')
gain <- createStyle(fgFill='#DFF2E7', fontColour='#1A5337')

sheet <- function(name, heading, data, widths=NULL) {
  addWorksheet(wb,name,gridLines=FALSE)
  nc <- ncol(data)
  visible <- seq_len(nc)
  rows <- seq_len(nrow(data))+2
  mergeCells(wb,name,cols=visible,rows=1)
  writeData(wb,name,heading,startRow=1,colNames=FALSE)
  addStyle(wb,name,title,rows=1,cols=visible,gridExpand=TRUE)
  setRowHeights(wb,name,1,25)
  writeData(wb,name,data,startRow=2,headerStyle=header,withFilter=TRUE,keepNA=FALSE)
  setRowHeights(wb,name,2,30)
  freezePane(wb,name,firstActiveRow=3,firstActiveCol=2)
  if (length(rows)) addStyle(wb,name,body,rows=rows,cols=visible,gridExpand=TRUE,stack=TRUE)
  suggested <- rep(17,nc)
  for (col in visible) {
    nm <- names(data)[col]
    if (nm %in% c('contrast','analysis','term','archived_source','replay_source','Wang2026_context')) {
      suggested[col] <- if (nm %in% c('analysis','replay_source')) 37 else 60
    }
  }
  if (is.null(widths)) widths <- suggested
  setColWidths(wb,name,cols=visible,widths=widths)
  if (!length(rows)) return(invisible(NULL))
  for (col in which(grepl('^effect_|^CI95_|^estimate_|^omission_',names(data)))) {
    addStyle(wb,name,numbers,rows=rows,cols=col,gridExpand=TRUE,stack=TRUE)
  }
  for (col in which(grepl('^P_|^adjusted_P_|^p_value_|^FDR_global_BH_',names(data)))) {
    addStyle(wb,name,p_small,rows=rows,cols=col,gridExpand=TRUE,stack=TRUE)
  }
  if ('change' %in% names(data)) {
    col <- which(names(data)=='change')
    conditionalFormatting(wb,name,cols=col,rows=rows,type='contains',rule='Lost support',style=loss)
    conditionalFormatting(wb,name,cols=col,rows=rows,type='contains',rule='Gained support',style=gain)
  }
}

sheet('结论速览','CRRM452 | 与初投稿 388 基因版的全稿结果对照',overview,c(25,106))
addStyle(wb,'结论速览',wrap,rows=3:(nrow(overview)+2),cols=1:2,gridExpand=TRUE,stack=TRUE)
setRowHeights(wb,'结论速览',3:(nrow(overview)+2),46)
tables <- list(
  c('临床关键终点','Key_clinical_effects','三个临床队列的总分和完整 Reactome 注释子集'),
  c('完整子集条件模型','Editorial_full_branch_models','两个儿童队列及编辑所需的单独和联合调整结果'),
  c('IFN背景分母','IFN_union_enrichment','原版和统一定量版本的干扰素名单重叠'),
  c('变化明细','Score_changes','方向翻转、显著性变化或可估计性变化'),
  c('各检验族计数','Count_by_analysis','按分析和原校正范围汇总'),
  c('全集合比较','All_score_tests','所有重算评分比较及对应置信区间、P 值和校正 P 值'),
  c('功能基因数','Gene_set_sizes','完整基因集及固定功能定义的成员数'),
  c('原图富集','Enrichment_displayed','原 Fig. 1 与 Fig. S1 显示条目的全局 BH 结果'),
  c('全富集结果','Enrichment_all','完整 GO、Hallmark 与 Reactome 富集审计'),
  c('Fig1 文献对照','Fig1_reference_examples','文献代表基因在两版发现集合中的保留情况'),
  c('跨队列基因复制','Dallas_UK_genes','Dallas 筛查与英国队列复制，分别使用两版的完整 BH 检验族'),
  c('临床基因效应相关','Clinical_gene_map','全血年龄和性别调整的感染效应与严重度效应相关'),
  c('临床留一预测','Clinical_OOF','相同留一折的描述性预测性能'),
  c('成员遗漏范围','Member_omission_ranges','原宿主对比的逐一遗漏汇总范围'),
  c('原 388 重放校验','Verification_388','原 388 重算与归档数值的一致性检查')
)
for (item in tables) {
  data <- read_table(item[2])
  if ('contrast' %in% names(data)) data$contrast <- sub('CRRM388','CRRM total',data$contrast,fixed=TRUE)
  sheet(item[1],item[3],data)
}
saveWorkbook(wb,output,overwrite=TRUE)

stopifnot(length(getSheetNames(output))==length(tables)+1)
for (item in tables[c(1,2,3,4,6,8,11)]) {
  expected <- read_table(item[2])
  result <- read.xlsx(output,sheet=item[1],startRow=2)
  stopifnot(nrow(result)==nrow(expected),ncol(result)==ncol(expected))
}
print(file.info(output)[,c('size','mtime')])
~~~~~~~~

## workflows/prepare_inputs.py

<!-- source-file {"path":"workflows/prepare_inputs.py","bytes":2194,"sha256":"8962210ea8a309d1fd4b3fab536340f79217ef93c9196fc3bf3555b4c3fdd935"} -->
~~~~~~~~python
"""Link the existing prepared inputs into the archive's expected layout."""

import argparse
import csv
from pathlib import Path

from run_scoring import INPUTS, SCRIPTS, file_hash, stages


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", action="append", default=[], metavar="NAME=PATH",
                     help="Named root in docs/inputs/prepared_inputs.tsv")
    cli.add_argument("--output", required=True, type=Path)
    cli.add_argument("--section", choices=("all", *SCRIPTS),
                     help="Link inputs for this section and its dependencies. Omit to verify the entire input inventory.")
    args = cli.parse_args()
    roots = {}
    for value in args.root:
        name, delimiter, path = value.partition("=")
        if not delimiter or not name or not path:
            cli.error(f"Expected NAME=PATH, received {value}")
        roots[name]=Path(path).resolve()
    output = args.output.resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        cli.error(f"Use an empty output directory: {output}")
    with (INPUTS / "prepared_inputs.tsv").open(newline="") as f:
        expected = list(csv.DictReader(f, delimiter="\t"))
    if args.section:
        selected = set(stages(args.section))
        expected = [row for row in expected if row["analysis_role"] in selected]
    plan = []
    missing = []
    for entry in expected:
        rel = entry["analysis_path"]
        root = roots.get(entry["root_name"])
        path = root / entry["source_relative_path"] if root else None
        if path and path.is_file() and file_hash(path)==entry["sha256"]:
            plan.append((rel,path.resolve()))
        else:
            missing.append(f'{rel} from {entry["root_name"]}/{entry["source_relative_path"]}')
    if missing:
        cli.error("Supply the verified files for:\n" + "\n".join(missing))
    output.mkdir(parents=True,exist_ok=True)
    for rel, source in plan:
        link=output/rel
        link.parent.mkdir(parents=True,exist_ok=True)
        link.symlink_to(source)
    print(f"Linked and verified {len(plan)} prepared inputs.")


if __name__ == "__main__":
    main()
~~~~~~~~

## workflows/refit_discovery.py

<!-- source-file {"path":"workflows/refit_discovery.py","bytes":2968,"sha256":"b2b856e13bd2e03ecc03201becf1a27604b841d3275607381f8e695774112375"} -->
~~~~~~~~python
"""Refit the three discovery contrasts from preserved host count matrices."""

import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

from verify_definition import DISCOVERY, ROOT, verify


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--counts-root", required=True, type=Path)
    cli.add_argument("--human-gtf", required=True, type=Path)
    cli.add_argument("--workspace", required=True, type=Path)
    cli.add_argument("--rscript", default="Rscript")
    args = cli.parse_args()
    output = args.workspace.resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        cli.error(f"Use an empty refit workspace: {output}")
    with (ROOT / "docs" / "inputs" / "discovery_count_matrices.tsv").open() as handle:
        rows = list(csv.DictReader(handle,delimiter="\t"))
    files = {}
    for row in rows:
        relative = Path(row["path"])
        path = args.counts_root / relative
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
            cli.error(f"Missing or different count matrix: {relative}")
        files[row["model"]] = path.resolve()
    original_gtf = args.human_gtf
    if not original_gtf.is_file():
        cli.error(f"Missing Ensembl gene annotation: {original_gtf}")

    sample_folder = output / "inputs"
    sample_folder.mkdir(parents=True)
    shutil.copyfile(ROOT / "data" / "discovery_libraries.tsv",
                    sample_folder/"discovery_libraries.tsv")
    index = output / "reference"
    index.mkdir()
    records = index / "human_gene_records.gtf"
    reader = gzip.open if original_gtf.suffix == ".gz" else open
    with reader(original_gtf,"rt") as inp, records.open("w") as out:
        for line in inp:
            if line.startswith("#"):
                continue
            fields = line.split("\t",3)
            if len(fields)>2 and fields[2]=="gene":
                out.write(line)
    (index/"complete.json").write_text(json.dumps({"gtf":str(records)}))
    for model, expected in (("A549",6),("mouse",6),("cotton_rat",24)):
        root = output/"counts"/model
        root.mkdir(parents=True)
        info = {"complete_discovery_cohort":True, "libraries_quantified":expected,
                "strand_mode":"reverse", "matrix":str(files[model]), "index":str(index)}
        (root/"matrix_metadata.json").write_text(json.dumps(info))
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    subprocess.run([args.rscript,"--vanilla",str(DISCOVERY / "scripts" / "refit_major2_integer_counts.R"),
                    str(output),str(ROOT / "data" / "discovery_thresholds.json")],env=env,check=True)
    result = json.dumps(verify(output/"reanalysis/de"),indent=2)+"\n"
    (output/"definition_verification.json").write_text(result)
    print(result,end="")


if __name__ == "__main__":
    main()
~~~~~~~~

## workflows/render_figures.py

<!-- source-file {"path":"workflows/render_figures.py","bytes":3408,"sha256":"ebaca69e38cd77f6f8994659eddf565314dd7396d5e6b9e8aedb41fa38b74425"} -->
~~~~~~~~python
"""Render CRRM452 figures from frozen definitions or checksummed figure inputs."""

import argparse
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys

from run_scoring import DATA, INPUTS, RESULT_DIRECTORIES, ROOT, file_hash


FAMILIES = ("discovery", "external", "clinical", "clinical_incremental",
            "Result4_analysis", "Result5_analysis", "Result6_analysis")


PLOTS = {
    "discovery": "figure_01_and_s01.py",
    "external": "figure_02_and_s02.py",
    "clinical": "figure_03_and_s03.py",
    "clinical_incremental": "figure_s04.py",
    "Result4_analysis": "figure_04_and_s05.py",
    "Result5_analysis": "figure_05_and_s06.py",
    "Result6_analysis": "figure_06_and_s07.py",
}


def figure_script(family):
    return ROOT / "results" / RESULT_DIRECTORIES[family] / "figures" / PLOTS[family]


def render(section, inputs, output):
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError("Use an empty figure output directory")
    selected = FAMILIES if section=="all" else () if section=="S8" else (section,)
    if selected and inputs is None:
        raise ValueError("Provide --inputs for the prepared figure input files")
    with (INPUTS / "figure_inputs.tsv").open(newline="") as stream:
        selected_rows = [r for r in csv.DictReader(stream,delimiter="\t") if r["family"] in selected]
    copies, problems = [], []
    for row in selected_rows:
        rel = Path(row["family"])/row["relative_path"]
        src = ROOT/row["bundled_path"] if row["bundled_path"] else inputs/rel
        if not src.is_file() or src.stat().st_size!=int(row["bytes"]) or file_hash(src)!=row["sha256"]:
            problems.append(str(rel))
        else:
            copies.append((src,output/rel))
    if problems:
        raise ValueError("Missing or different figure inputs:\n" + "\n".join(problems))
    env = dict(os.environ)
    env.setdefault("MPLCONFIGDIR",str(output/"matplotlib-cache"))
    env.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    for src, dest in copies:
        dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(src,dest)
    if "Result5_analysis" in selected and "Result4_analysis" not in selected:
        helper = output/"Result4_analysis/scripts/plot.py"
        helper.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(figure_script("Result4_analysis"), helper)
    for family in selected:
        stage = output/family
        for folder in ("scripts","figures","logs","audit","tables"):
            (stage/folder).mkdir(parents=True,exist_ok=True)
        script = stage/"scripts/plot.py"
        shutil.copyfile(figure_script(family), script)
        subprocess.run([sys.executable,str(script)],cwd=stage,env=env,check=True)
    if section in ("all","S8"):
        subprocess.run([sys.executable,str(figure_script("discovery").with_name("figure_s08.py")),
                        "--frozen",str(DATA),"--output",str(output/"S8")],env=env,check=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("section",choices=("all","S8",*FAMILIES))
    cli.add_argument("--inputs",type=Path)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    render(args.section,args.inputs.resolve() if args.inputs else None,args.output.resolve())


if __name__=="__main__":
    main()
~~~~~~~~

## workflows/run_scoring.py

<!-- source-file {"path":"workflows/run_scoring.py","bytes":6049,"sha256":"2c0a6b94124a2ae8a370960ef83aec9e70a3af3ee3db254b36d0c1c81b8e6bb2"} -->
~~~~~~~~python
"""Execute the preserved CRRM452 scoring scripts with a prepared input bundle."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
INPUTS = ROOT / "docs" / "inputs"
RESULT_DIRECTORIES = {
    "discovery": "01_discovery",
    "external": "02_external_evaluation",
    "clinical": "03_clinical_associations",
    "clinical_incremental": "03_clinical_associations",
    "Result4_analysis": "04_cellular_localization",
    "Result4_descriptive_analysis": "04_cellular_localization",
    "Result5_analysis": "05_cross_virus",
    "Result6_analysis": "06_host_perturbations",
}
SCRIPTS = {
    "external": ("external_models.py",),
    "clinical": ("clinical_models.py",),
    "clinical_incremental": ("clinical_incremental.py",),
    "Result4_analysis": ("04_score_and_test_profiles.py", "05_cellular_interpretation.py",
                         "07_measurement_robustness.py", "08_finalize_cellular_evidence.py"),
    "Result4_descriptive_analysis": ("score_source_profiles.py", "summarize_atlas.py"),
    "Result5_analysis": ("02_score_and_compare.py", "03_supplementary_checks.py",
                         "06_extended_measurement_checks.py"),
    "Result6_analysis": ("host_score_models.py", "host_composition.py",
                         "host_clinical_correspondence.py", "export_host_plot_values.py"),
}
DEPENDENCIES = {
    "clinical_incremental": ("clinical",),
    "Result4_descriptive_analysis": ("Result4_analysis",),
    "Result5_analysis": ("Result4_analysis",),
    "Result6_analysis": ("clinical",),
}
CELL_RESOURCE_STAGES = {"Result4_analysis", "Result5_analysis", "Result6_analysis"}


def file_hash(file):
    h = hashlib.sha256()
    with file.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def stages(section):
    if section == "all":
        return tuple(SCRIPTS)
    return (*DEPENDENCIES.get(section, ()), section)


def verified_inputs(input_bundle, selected):
    with (INPUTS / "prepared_inputs.tsv").open(newline="") as stream:
        rows = [row for row in csv.DictReader(stream, delimiter="\t")
                if row["analysis_role"] in selected]
    files = []
    issues = []
    for row in rows:
        rel = Path(row["analysis_path"])
        if rel.is_absolute() or ".." in rel.parts:
            raise ValueError(f"Unexpected input path {rel}")
        path = input_bundle / rel
        if not path.is_file():
            issues.append(f"missing {rel}")
        elif path.stat().st_size != int(row["bytes"]) or file_hash(path) != row["sha256"]:
            issues.append(f"size or checksum differs {rel}")
        else:
            files.append((rel, path))
    if issues:
        raise ValueError("\n".join(issues))
    return files


def restore_shared_parameters(section, target):
    parameters = target / "parameters"
    parameters.mkdir(exist_ok=True)
    shutil.copyfile(DATA / "CRRM452_directional_members.csv", parameters / "frozen_CRRM388.csv")
    if section != "clinical_incremental":
        shutil.copyfile(DATA / "CRRM452_functional_branches.csv", parameters / "frozen_functional_branches.csv")
        encoded = (DATA / "CRRM452_score_sets.json").read_bytes()
        # Recreate the original runtime key without changing the gene membership.
        (parameters / "score_gene_sets.json").write_bytes(encoded.replace(b'"CRRM452":', b'"CRRM388":', 1))
    if section in ("Result4_analysis", "Result4_descriptive_analysis"):
        for name in ("analysis_plan_v1.json", "declaration_receipt.json"):
            shutil.copyfile(DATA / "cellular_parameters" / name, parameters / name)


def execute(input_bundle, workspace, resource_root, section):
    planned = stages(section)
    if CELL_RESOURCE_STAGES.intersection(planned) and resource_root is None:
        raise ValueError("Provide --resource-root for cellular or perturbation stages")
    if workspace.exists() and (not workspace.is_dir() or any(workspace.iterdir())):
        raise ValueError(f"Use an empty replay workspace: {workspace}")
    files = verified_inputs(input_bundle, planned)
    workspace.mkdir(parents=True, exist_ok=True)
    for key in planned:
        target = workspace / key
        source = ROOT / "results" / RESULT_DIRECTORIES[key] / "analysis" / key
        shutil.copytree(source, target)
        restore_shared_parameters(key, target)
        for directory in ("data", "tables", "results", "audit", "logs", "models"):
            (target / directory).mkdir(exist_ok=True)
    for rel, source in files:
        target = workspace / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        if rel.parts[0] == "declared_inputs":
            target.symlink_to(source.resolve())
        else:
            shutil.copyfile(source, target)

    env = dict(os.environ)
    env["OPENBLAS_NUM_THREADS"] = env["OMP_NUM_THREADS"] = "1"
    if resource_root is not None:
        env["CRRM_RESOURCE_ROOT"] = str(resource_root)
    for key in planned:
        for script in SCRIPTS[key]:
            stage = workspace / key
            with (stage / "logs" / (Path(script).stem + ".log")).open("w") as out:
                subprocess.run([sys.executable, str(stage / "scripts" / script)],
                               cwd=stage, env=env, stdout=out, stderr=subprocess.STDOUT, check=True)
        print(f"Completed {key}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("section", choices=("all", *SCRIPTS))
    parser.add_argument("--input-bundle", type=Path, required=True)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--resource-root", type=Path)
    args = parser.parse_args()
    execute(args.input_bundle.resolve(), args.workspace.resolve(),
            args.resource_root.resolve() if args.resource_root else None, args.section)


if __name__ == "__main__":
    main()
~~~~~~~~

## workflows/setup_plots.py

<!-- source-file {"path":"workflows/setup_plots.py","bytes":8988,"sha256":"f5ab37d1dbbaf70f0442a43fdc4c0ccbda7fa447208944449d719055ff63595b"} -->
~~~~~~~~python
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

~~~~~~~~

## workflows/verify_definition.py

<!-- source-file {"path":"workflows/verify_definition.py","bytes":2627,"sha256":"9b9e140908ed00a1801c03d0a72b7d3bc1744844750d8b8718b7e37cad58bc87"} -->
~~~~~~~~python
"""Check the frozen CRRM452 definition using the original membership rules."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
DISCOVERY = ROOT / "results" / "01_discovery" / "discovery"
sys.path.insert(0, str(DISCOVERY / "scripts"))
from compare_major2_crrm_membership import native_evidence, new_membership, project_models, read_table


def verify(de):
    frozen = ROOT / "data"
    config = json.loads((frozen / "discovery_thresholds.json").read_text())
    stats, admitted = native_evidence(
        de, {"fdr": config["per_family_q_lt"], "abs_logFC": config["per_family_abs_log2FC_gt"]}
    )
    graph = read_table(frozen / "mouse_human_babelgene22.9_one_to_one.csv")
    bridge = read_table(frozen / "cotton_rat_mouse_gene_bridge.tsv")
    background, _, selected = new_membership(project_models(graph, bridge, admitted, primary=True), stats)
    reported_background = {x["human_ensembl"] for x in read_table(frozen / "joint_tested_background.csv")}
    members = read_table(frozen / "CRRM452_members_and_evidence.tsv")
    reported = {x["human_ensembl"]: x["rebuilt_direction"] for x in members}
    sets = json.loads((frozen / "CRRM452_score_sets.json").read_text())
    if not len(background) == 9394 or background != reported_background:
        raise ValueError("The common tested background differs from the frozen background")
    if len(members) != 452 or selected != reported:
        raise ValueError("The gene identities or directions differ from the frozen module")
    if set(sets["CRRM452"]) != set(reported):
        raise ValueError("The score definition and evidence table disagree")
    if any(set(sets[key]) != {g for g, sign in reported.items() if sign == key.lower()}
           for key in ("Up", "Down")):
        raise ValueError("The directions encoded in the scoring sets differ")
    sizes = Counter(selected.values())
    if sizes != {"up":328, "down":124}:
        raise ValueError("Unexpected member direction counts")
    return {"tested_background":len(background), "members":len(selected), "directions":dict(sizes),
            "identities_and_directions_match":True}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--de-directory", type=Path, default=ROOT / "data" / "discovery_evidence")
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    result = json.dumps(verify(args.de_directory), indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    print(result, end="")


if __name__ == "__main__":
    main()
~~~~~~~~

## workflows/verify_replay.py

<!-- source-file {"path":"workflows/verify_replay.py","bytes":2300,"sha256":"ac7dc5edef837a251f402150f8c6ae95078e003de91754d0e0d7d8102ee689cb"} -->
~~~~~~~~python
"""Compare independent replay outputs with the reference CRRM452 result tables."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]


def compare(reference, observed):
    specification = json.loads((ROOT / "docs" / "verification" / "replay_checks.json").read_text())
    tolerance = specification["comparison_tolerances"]
    comparisons = []
    for result in specification["outputs_in_agreement"]:
        path = Path(result["result"])
        if path.name == "primary_epithelium":
            path = path.with_suffix(".csv")
        delimiter = "\t" if path.suffix == ".tsv" else ","
        expected, actual = (
            pd.read_csv(folder / path, sep=delimiter) for folder in (reference, observed)
        )
        if actual.shape != expected.shape or list(actual) != list(expected):
            raise ValueError(f"Schema mismatch for {path}")
        if len(actual) != result["rows"]:
            raise ValueError(f"Unexpected row count for {path}")
        for column in expected:
            left, right = expected[column], actual[column]
            if pd.api.types.is_numeric_dtype(left) and pd.api.types.is_numeric_dtype(right):
                np.testing.assert_allclose(
                    left.to_numpy(dtype=float), right.to_numpy(dtype=float),
                    equal_nan=True, err_msg=f"{path}: {column}", **tolerance
                )
            elif not left.fillna("").astype(str).equals(right.fillna("").astype(str)):
                raise ValueError(f"Different nonnumeric values in {path}: {column}")
        comparisons.append({"table":path.as_posix(), "rows":len(actual), "columns":len(actual.columns)})
    return {"tables_matched":len(comparisons), "tolerance":tolerance, "results":comparisons}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference",type=Path)
    parser.add_argument("observed",type=Path)
    parser.add_argument("--report",type=Path)
    args = parser.parse_args()
    receipt = json.dumps(compare(args.reference,args.observed),indent=2) + "\n"
    if args.report:
        args.report.write_text(receipt,encoding="utf-8")
    else:
        print(receipt,end="")


if __name__ == "__main__":
    main()
~~~~~~~~

