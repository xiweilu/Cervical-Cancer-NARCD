rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "06_GSEArisk")
if(!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

if (T){
  library(limma)
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(enrichplot)
  library(DESeq2)
}
set.seed(12345)

data <- read.csv('../00_rawdata/TCGA-CESC/01_TCGA_CESC_count.csv',row.names = 1,header = T,check.names = F)
table(substr(colnames(data),14,16))

data <- data[,substring(colnames(data),14,16) == c("01A")]

Risk <- read.csv('../04_riskScore1/03.riskScore_train_data_riskScore.csv',header = T)
colnames(Risk)[1] <- "ID"
Risk <- Risk[,c("ID","risk_group")]

data <- data[,Risk$ID]
data <- data[rowMeans(data) > 1,]

sample_order <- colnames(data)
Risk <- Risk[match(sample_order, Risk$ID), ]

Risk$risk_group <- factor(Risk$risk_group,
                          levels = c('Low risk','High risk'))
class(Risk$risk_group)
levels(Risk$risk_group)

colnames(data) == Risk$ID

dds <- DESeqDataSetFromMatrix(countData = data,
                              colData = Risk,
                              design = ~ risk_group)
dds <- DESeq(dds)
resultsNames(dds)

res <- results(dds)
res_1 <- data.frame(res)
res_1 <- na.omit(res_1)
res_1 <- res_1[,'log2FoldChange',drop = F]
colnames(res_1)[1] <- 'logFC'

logFC <- setNames(res_1[, 1], rownames(res_1))
logFC=sort(logFC,decreasing=T)

genes=names(logFC)

gmt=read.gmt('c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt')

kk=GSEA(logFC, TERM2GENE=gmt, pvalueCutoff = 1)
kkTab=as.data.frame(kk)
kkTab=kkTab[kkTab$p.adjust<0.05 & abs(kkTab$NES) > 1,]
cat('GSEA得到了 ',length(unique(kkTab$Description)), ' 条通路')

write.csv(kkTab,file="01.GSEA_result.csv",quote=F,row.names = F)

termNum=5
kkUp=kkTab[kkTab$NES>0,]
cat('高风险组得到了 ',length(unique(kkUp$Description)), ' 条通路')

kkUp <- kkUp[order(kkUp$p.adjust,decreasing = F),]
if(nrow(kkUp)>=termNum){
  showTerm=row.names(kkUp)[1:termNum]
  gseaplot=gseaplot2(kk, showTerm, base_size=14, title="Enriched in high risk group")
  pdf(file="02.GSEA_highRisk.pdf", width=13.5, height=7.5)
  print(gseaplot)
  dev.off()

  png(file="02.GSEA_highRisk.png", width=13.5, height=7.5, units = "in", res = 600)
  print(gseaplot)
  dev.off()
}

termNum=5
kkDown=kkTab[kkTab$NES<0,]
cat('低风险组得到了 ',length(unique(kkDown$Description)), ' 条通路')

kkDown <- kkDown[order(kkDown$p.adjust,decreasing = F),]
if(nrow(kkDown)>=termNum){
  showTerm=row.names(kkDown)[1:termNum]
  gseaplot=gseaplot2(kk, showTerm, base_size=14, title="Enriched in low risk group")
  pdf(file="03.GSEA.lowRisk.pdf", width=13.5, height=7.5)
  print(gseaplot)
  dev.off()

  png(file="03.GSEA.lowRisk.png", width=13.5, height=7.5, units = "in", res = 600)
  print(gseaplot)
  dev.off()
}

save.image('GSEA.rda')
