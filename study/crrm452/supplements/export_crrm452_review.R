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
