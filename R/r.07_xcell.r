rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "07_xcell")
if(!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

if(T){
  library(tidyverse)

  library(xCell)
  library(ggplot2)
  library(ggpubr)
  library(ggthemes)
  library(pheatmap)
  library(rstatix)
  library(corrplot)
  library(RColorBrewer)
  library(ggcorrplot)
  library(ggExtra)
  library(WGCNA)
}

dat <- read.csv("../00_rawdata/TCGA-CESC/01_TCGA_CESC_fpkm_log.csv",header=TRUE, row.names=1, check.names=FALSE)
group<-read.csv('../04_riskScore1/03.riskScore_train_data_riskScore.csv')
group <- group[, c(1, ncol(group))] %>%
  setNames(c("sample", "group")) %>%
  arrange(group)
group$group <- factor(group$group,levels = c('Low risk','High risk'))
levels(group$group)
# Archive used the full expression cohort for raw scores. Subset only in revision_statistics.r.
train_data <- dat[,colnames(dat) %in% c(group$sample,rownames(read.csv("../04_riskScore1/03.riskScore_test_riskScore.csv",row.names=1)))]
stopifnot(ncol(train_data)==283)
xCell.data$signatures
xCell.data$genes

scores <-  rawEnrichmentAnalysis(train_data,
                                 signatures = xCell.data$signatures,
                                 genes = xCell.data$genes,
                                 parallel.sz = 4,
                                 parallel.type = "SOCK")
rownames(scores)

rownames(scores)[rownames(scores) == "Macrophages M1"] <- "M1 Macrophages"
rownames(scores)[rownames(scores) == "Macrophages M2"] <- "M2 Macrophages"

write.csv(scores,"00.XCELL_score.csv")
