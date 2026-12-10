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
