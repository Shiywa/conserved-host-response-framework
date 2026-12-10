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
