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
