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
