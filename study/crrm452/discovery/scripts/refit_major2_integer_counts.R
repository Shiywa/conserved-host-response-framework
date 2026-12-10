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
