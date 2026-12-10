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
