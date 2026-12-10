args <- commandArgs(trailingOnly=TRUE)
terms <- c("HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE")
expected <- data.frame(members=c(388,451,452), background=c(8607,9392,9394), hits=c(79,88,89))
rows <- lapply(seq_len(nrow(expected)), function(i) {
  atlas <- readRDS(args[i])
  annotated <- unique(unlist(atlas$sets[["Hallmark2026.1.Hs"]][terms], use.names=FALSE))
  tested <- atlas$universe$human_ensembl
  panel <- atlas$members$human_ensembl
  N <- length(tested)
  K <- length(intersect(annotated, tested))
  n <- length(panel)
  k <- length(intersect(annotated, panel))
  stopifnot(N==expected$background[i],n==expected$members[i],k==expected$hits[i],all(panel %in% tested))
  data.frame(panel=n, common_tested_genes=N, hallmark_IFN_background=K, hallmark_IFN_members=k,
             background_fraction=K/N, panel_fraction=k/n, fold_enrichment=(k/n)/(K/N),
             P_one_sided_hypergeometric=phyper(k-1,K,N-K,n,lower.tail=FALSE))
})
out <- do.call(rbind,rows)
write.table(out,args[4],sep="\t",quote=FALSE,row.names=FALSE)
print(out)
