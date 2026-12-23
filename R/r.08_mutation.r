rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "08_mutation")
if(!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

library(tidyverse)
library(maftools)

data <- read.delim("../00_rawdata/TCGA-CESC/02_TCGA-CESC.maf", stringsAsFactors = FALSE, comment.char = "#")

group <- read.csv('../04_riskScore1/03.riskScore_train_data_riskScore.csv')
colnames(group)[1] <- 'id'
sample <- group[,c('id','risk_group')] %>%
  dplyr::filter(risk_group == 'High risk') %>%
  pull(1)

maf_df <- data
maf_df <- maf_df %>%
  dplyr::mutate(T_barcode = stringr::str_sub(Tumor_Sample_Barcode,0,16)) %>%
  dplyr::filter(T_barcode %in% sample)

group <- group[,c('id','risk_group')]
colnames(group) <- c('Tumor_Sample_Barcode','Risk')

laml <- read.maf(
  maf = maf_df,
  clinicalData = group,
  verbose = TRUE
)
head(getClinicalData(laml))

ann_colors=list()
col=c("#008B45FF", "#EE0000FF")
names(col)=c("Low risk", "High risk")
ann_colors[["Risk"]]=col

pdf("01.mutation_high_risk_waterfall.pdf",width = 8,height = 5)
p <- oncoplot(maf = laml,top = 15, clinicalFeatures="Risk",
              annotationColor = ann_colors)
print(p)
dev.off()

png("01.mutation_high_risk_waterfall.png",width = 8,height = 5,units = "in",res = 600)
p <- oncoplot(maf = laml,top = 15, clinicalFeatures="Risk",
              annotationColor = ann_colors)
print(p)
dev.off()

group <- read.csv('../04_riskScore1/03.riskScore_train_data_riskScore.csv')
colnames(group)[1] <- 'id'
sample <- group[,c('id','risk_group')] %>%
  dplyr::filter(risk_group == 'Low risk') %>%
  pull(1)

maf_df <- data
maf_df <- maf_df %>%
  dplyr::mutate(T_barcode = stringr::str_sub(Tumor_Sample_Barcode,0,16)) %>%
  dplyr::filter(T_barcode %in% sample)

group <- group[,c('id','risk_group')]
colnames(group) <- c('Tumor_Sample_Barcode','Risk')

laml <- read.maf(
  maf = maf_df,
  clinicalData = group,
  verbose = TRUE
)
head(getClinicalData(laml))

ann_colors=list()
col=c("#008B45FF", "#EE0000FF")
names(col)=c("Low risk", "High risk")
ann_colors[["Risk"]]=col

pdf("01.mutation_low_risk_waterfall.pdf",width = 8,height = 5)
p <- oncoplot(maf = laml,top = 15, clinicalFeatures="Risk",
              annotationColor = ann_colors)
print(p)
dev.off()

png("01.mutation_low_risk_waterfall.png",width = 8,height = 5,units = "in",res = 600)
p <- oncoplot(maf = laml,top = 15, clinicalFeatures="Risk",
              annotationColor = ann_colors)
print(p)
dev.off()

rm(list = ls());gc()
library(limma)
library(ggpubr)

tmb <- read.csv('../00_rawdata/TCGA-CESC/02_CESC_TMB.csv',check.names = F,row.names = 1)
colnames(tmb)[2] <- 'TMB'
tmb <- tmb[,'TMB',drop = F]
tmb=as.matrix(tmb)
tmb=log2(tmb+1)

risk <- read.csv('../04_riskScore1/03.riskScore_train_data_riskScore.csv',
                 row.names = 1,check.names = F)

sameSample=intersect(row.names(tmb), row.names(risk))
tmb=tmb[sameSample,,drop=F]
risk=risk[sameSample,,drop=F]
data=cbind(tmb, risk)
data$TMB[data$TMB>quantile(data$TMB,0.99)]=quantile(data$TMB,0.99)

data$risk_group=ifelse(data$risk_group=="High risk", "High risk", "Low risk")
group=levels(factor(data$risk_group))
data$risk_group=factor(data$risk_group, levels=c("Low risk", "High risk"))
comp=combn(group,2)
my_comparisons=list()
for(i in 1:ncol(comp)){my_comparisons[[i]]<-comp[,i]}

boxplot=ggboxplot(data, x="risk_group", y="TMB", color="risk_group",
                  xlab="",
                  ylab="TMB",
                  legend.title="",
                  palette = c("#3C5488", "#E64B35"),
                  add = "jitter")+

  stat_compare_means(aes(group=risk_group),
                     comparisons = my_comparisons,
                     method="wilcox.test",
                     symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1), symbols = c("***", "**", "*", " ")),
                     label = "p.signif")

pdf(file="02.mutation_riskTMB.pdf", width=5, height=4.5)
print(boxplot)
dev.off()

png(file="02.mutation_riskTMB.png", width=5, height=4.5,units = 'in',res = 600)
print(boxplot)
dev.off()
