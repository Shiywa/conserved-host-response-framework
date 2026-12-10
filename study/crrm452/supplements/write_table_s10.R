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
