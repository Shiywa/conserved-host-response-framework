args <- commandArgs(trailingOnly=TRUE)
revision <- args[1]
replay <- args[2]
paper <- args[3]
out <- args[4]
dir.create(out, recursive=TRUE, showWarnings=FALSE)

source_lines <- readLines(file.path(replay,"execution/compare_primary_epithelium.R"))
end <- grep("^old <- read.csv",source_lines)
stopifnot(length(end)==1)
eval(parse(text=source_lines[seq_len(end-1)][-c(3,4,5)]))

sets <- list(
  core=read.csv(file.path(replay,"reanalysis/panel_impact/452/core.csv")),
  expanded=read.csv(file.path(paper,"CRRM452_扩展池成员.csv")))
pair_scores <- list()
for (set in names(sets)) {
  core <- sets[[set]]
  for (study in names(objects)) {
    methods <- list(primary=objects[[study]])
    if (study=="GSE309353") methods$culture_profile_mean <- alternate[[study]]
    for (method in names(methods)) {
      x <- methods[[method]]
      md <- x$metadata
      genes <- intersect(core$human_ensembl,rownames(x$z))
      signs <- core$direction_multiplier[match(genes,core$human_ensembl)]
      score <- colMeans(sweep(x$z[genes,,drop=FALSE],1,signs,"*"))
      scores <- aggregate(score,list(stratum=md$stratum,unit_id=md$unit,
         condition=md$condition),mean)
      names(scores)[4] <- "score"
      scores$cohort <- study
      scores$panel <- paste(study,scores$stratum,sep=" ")
      scores$set <- set
      scores$method <- method
      scores$n_measured <- length(genes)
      pair_scores[[length(pair_scores)+1]] <- scores
    }
  }
}
all <- do.call(rbind,pair_scores)
stopifnot(nrow(all)==2*(2*28+6),all$condition %in% c("mock","RSV"))
write.csv(all,file.path(out,"paired_epithelial_scores.csv"),row.names=FALSE)
paired <- reshape(all,idvar=c("set","cohort","stratum","unit_id","method","panel","n_measured"),
                  timevar="condition",direction="wide")
stopifnot(all(is.finite(paired$score.RSV)),all(is.finite(paired$score.mock)))
paired$delta <- paired$score.RSV-paired$score.mock
paired$donor_id <- paired$unit_id
write.csv(paired,file.path(out,"epithelial_paired_changes.csv"),row.names=FALSE)
