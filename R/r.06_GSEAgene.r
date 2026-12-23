rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, '06_GSEAgene')
if (!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

set.seed(123)

if (T){
  library(limma)
  library(clusterProfiler)
  library(fgsea)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(data.table)
  library(ggplot2)
  library(GseaVis)
  library(dplyr)
}

expFile <- "../00_rawdata/TCGA-CESC/01_TCGA_CESC_fpkm_log.csv"
rt <- read.csv(expFile, header = TRUE, row.names = 1, check.names = F)
mat <- as.data.frame(rt)

group <- read.csv('../04_riskScore1/03.riskScore_ALL_riskScore.csv')
mat <- mat[,group$X]

gene_symbols_in_mat <- rownames(mat)

Gene <- read.csv('../04_riskScore1/03.riskScore_Lasso_gene_coef.csv')
genes_of_interest <- c(Gene$Gene)

batch_cor <- function(gene, mat) {
  y <- as.numeric(mat[gene,])
  rownames <- setdiff(rownames(mat), gene)


  correlation_data <- do.call(rbind, lapply(rownames, function(x) {
    dd  <- cor.test(as.numeric(mat[x,]), y, type = "spearman", use = "complete.obs")
    data.frame(gene = gene, mRNAs = x, cor = dd$estimate, p.value = dd$p.value)
  }))

  return(correlation_data)
}

for (gene in genes_of_interest) {

  output_file <- paste0("00.GSEA_correlation_results_", gene, ".csv")

  if (file.exists(output_file)) {
    cat("文件已存在，跳过计算:", output_file, "\n")
    next
  } else {
    cat("文件不存在，开始计算:", gene, "\n")

    system.time(correlation_results <- batch_cor(gene, mat))

    print(head(correlation_results))

    write.csv(correlation_results, file = output_file, row.names = FALSE)
    cat("计算完成，结果已保存:", output_file, "\n")
  }
}

rm(list = ls());gc()

gmtFile <- "c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt"
gmt <- read.gmt(gmtFile)

dd<-read.csv("00.GSEA_correlation_results_SIAH2.csv")
gene_df <- data.frame(cor=dd$cor,SYMBOL = dd$mRNAs)

gene_df <- gene_df[order(abs(gene_df$cor), decreasing = TRUE), ]
geneList <- gene_df$cor
names(geneList) = gene_df$SYMBOL
geneList = sort(geneList, decreasing = TRUE)
head(geneList)

set.seed(1234567)
KEGG<-GSEA(geneList,TERM2GENE = gmt,pvalueCutoff = 0.05)
kkTab <- as.data.frame(KEGG)

kkTab <- kkTab[(abs(kkTab$NES) > 1) & (kkTab$p.adjust < 0.05),]
cat("总共富集到", nrow(kkTab), "条通路\n")

write.csv(kkTab, file = "01.GSEA_SIAH2_GSEA_KEGG_results.csv", row.names = FALSE)

top5_up <- kkTab %>%
  arrange(desc(NES)) %>%
  slice_head(n = 5)

top5_down <- kkTab %>%
  arrange(NES) %>%
  slice_head(n = 5)

top10 <- bind_rows(top5_up, top5_down) %>%
  arrange(desc(NES))

pdf(file="01.GSEA_SIAH2_GSEA_top10.pdf", width=18.5, height=9,family = 'Times')
gseaNb(object = KEGG,
       geneSetID = top10$ID,
       subPlot=3,
       newGsea = F,
       base_size = 20.5,
       curveCol = c("#76BA99", "#EB4747", "#996699", "#5C88DA", "#FFCD00",
                    "#A65628", "#F781BF", "#999999", "#E41A1C", "#377EB8"),
       rmHt = F,
       addPval = F,
       pvalX = 0.9,
       pvalY = 0.9,
       legend.position = "top",
       termWidth = 30)
dev.off()

output_png <- "01.GSEA_SIAH2_GSEA_top10.png"

png(file = output_png, width = 18.5, height = 9, units = "in", res = 600,family = 'Times')

gseaNb(
  object = KEGG,
  geneSetID = top10$ID,
  subPlot = 3,
  newGsea = F,
  curveCol = c("#76BA99", "#EB4747", "#996699", "#5C88DA", "#FFCD00",
               "#A65628", "#F781BF", "#999999", "#E41A1C", "#377EB8"),
  rmHt = F,
  addPval = F,
  pvalX = 0.9,
  pvalY = 0.9,
  legend.position = "top",
  base_size = 20.5,
  termWidth = 30
)
dev.off()
cat("PNG文件已保存:", output_png, "\n")
save.image('01.GSEA_SIAH2.rda')

rm(list = ls());gc()

gmtFile <- "c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt"
gmt <- read.gmt(gmtFile)
dd<-read.csv("00.GSEA_correlation_results_CDO1.csv")

gene_df <- data.frame(cor=dd$cor,SYMBOL = dd$mRNAs)
gene_df <- gene_df[order(abs(gene_df$cor), decreasing = TRUE), ]
geneList <- gene_df$cor
names(geneList) = gene_df$SYMBOL
geneList = sort(geneList, decreasing = TRUE)
head(geneList)

set.seed(1234567)
KEGG<-GSEA(geneList,TERM2GENE = gmt,pvalueCutoff = 0.05)
kkTab <- as.data.frame(KEGG)
kkTab <- kkTab[(abs(kkTab$NES) > 1) & (kkTab$p.adjust < 0.05),]
cat("总共富集到", nrow(kkTab), "条通路\n")

write.csv(kkTab, file = "02.GSEA_CDO1_GSEA_KEGG_results.csv", row.names = FALSE)

top5_up <- kkTab %>%
  arrange(desc(NES)) %>%
  slice_head(n = 5)

top5_down <- kkTab %>%
  arrange(NES) %>%
  slice_head(n = 5)

top10 <- bind_rows(top5_up, top5_down) %>%
  arrange(desc(NES))

pdf(file="02.GSEA_CDO1_GSEA_top10.pdf", width=17, height=9,family = 'Times')
gseaNb(object = KEGG,
       geneSetID = top10$ID,
       subPlot=3,
       newGsea = F,
       curveCol = c("#76BA99", "#EB4747", "#996699", "#5C88DA", "#FFCD00",
                    "#A65628", "#F781BF", "#999999", "#E41A1C", "#377EB8"),
       rmHt = F,
       addPval = F,
       pvalX = 0.01,
       pvalY = 0.01,
       legend.position = "top",
       base_size = 18,
       termWidth = 30)
dev.off()

png(file="02.GSEA_CDO1_GSEA_top10.png", width=17,height=9, units = "in",res=600,family = 'Times')
gseaNb(object = KEGG,
       geneSetID = top10$ID,
       subPlot=3,
       newGsea = F,
       curveCol = c("#76BA99", "#EB4747", "#996699", "#5C88DA", "#FFCD00",
                    "#A65628", "#F781BF", "#999999", "#E41A1C", "#377EB8"),
       rmHt = F,
       addPval = F,
       pvalX = 0.01,
       pvalY = 0.01,
       legend.position = "top",
       base_size = 18,
       termWidth = 30)
dev.off()
save.image('02.GSEA_CDO1.rda')

rm(list = ls());gc()

gmtFile <- "c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt"
gmt <- read.gmt(gmtFile)
dd<-read.csv("00.GSEA_correlation_results_CIRBP.csv")

gene_df <- data.frame(cor=dd$cor,SYMBOL = dd$mRNAs)
gene_df <- gene_df[order(abs(gene_df$cor), decreasing = TRUE), ]
geneList <- gene_df$cor
names(geneList) = gene_df$SYMBOL
geneList = sort(geneList, decreasing = TRUE)
head(geneList)

set.seed(1234567)
KEGG<-GSEA(geneList,TERM2GENE = gmt,pvalueCutoff = 0.05)
kkTab <- as.data.frame(KEGG)
kkTab <- kkTab[(abs(kkTab$NES) > 1) & (kkTab$p.adjust < 0.05),]
cat("总共富集到", nrow(kkTab), "条通路\n")

write.csv(kkTab, file = "03.GSEA_CIRBP_GSEA_KEGG_results.csv", row.names = FALSE)

top5_up <- kkTab %>%
  arrange(desc(NES)) %>%
  slice_head(n = 5)

top5_down <- kkTab %>%
  arrange(NES) %>%
  slice_head(n = 5)

top10 <- bind_rows(top5_up, top5_down) %>%
  arrange(desc(NES))

pdf(file="03.GSEA_CIRBP_GSEA_top10.pdf", width=17, height=8,family = 'Times')
gseaNb(object = KEGG,
       geneSetID = top10$ID,
       subPlot=3,
       newGsea = F,
       curveCol = c("#76BA99", "#EB4747", "#996699", "#5C88DA", "#FFCD00",
                    "#A65628", "#F781BF", "#999999", "#E41A1C", "#377EB8"),
       rmHt = F,
       addPval = F,
       pvalX = 0.01,
       pvalY = 0.01,
       legend.position = "top",
       base_size = 18,
       termWidth = 30)
dev.off()

png(file="03.GSEA_CIRBP_GSEA_top10.png", width=17,height=8, units = "in",res=600,family = 'Times')
gseaNb(object = KEGG,
       geneSetID = top10$ID,
       subPlot=3,
       newGsea = F,
       curveCol = c("#76BA99", "#EB4747", "#996699", "#5C88DA", "#FFCD00",
                    "#A65628", "#F781BF", "#999999", "#E41A1C", "#377EB8"),
       rmHt = F,
       addPval = F,
       pvalX = 0.01,
       pvalY = 0.01,
       legend.position = "top",
       base_size = 18,
       termWidth = 30)
dev.off()
save.image('03.GSEA_CIRBP.rda')

rm(list = ls());gc()

gmtFile <- "c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt"
gmt <- read.gmt(gmtFile)
dd<-read.csv("00.GSEA_correlation_results_UBA52.csv")

gene_df <- data.frame(cor=dd$cor,SYMBOL = dd$mRNAs)
gene_df <- gene_df[order(abs(gene_df$cor), decreasing = TRUE), ]
geneList <- gene_df$cor
names(geneList) = gene_df$SYMBOL
geneList = sort(geneList, decreasing = TRUE)
head(geneList)

set.seed(1234567)
KEGG<-GSEA(geneList,TERM2GENE = gmt,pvalueCutoff = 0.05)
kkTab <- as.data.frame(KEGG)
kkTab <- kkTab[(abs(kkTab$NES) > 1) & (kkTab$p.adjust < 0.05),]
cat("总共富集到", nrow(kkTab), "条通路\n")

write.csv(kkTab, file = "04.GSEA_UBA52_GSEA_KEGG_results.csv", row.names = FALSE)

top5_up <- kkTab %>%
  arrange(desc(NES)) %>%
  slice_head(n = 5)

top5_down <- kkTab %>%
  arrange(NES) %>%
  slice_head(n = 5)

top10 <- bind_rows(top5_up, top5_down) %>%
  arrange(desc(NES))

pdf(file="04.GSEA_UBA52_GSEA_top10.pdf", width=17, height=8,family = 'Times')
gseaNb(object = KEGG,
       geneSetID = top10$ID,
       subPlot=3,
       newGsea = F,
       curveCol = c("#76BA99", "#EB4747", "#996699", "#5C88DA", "#FFCD00",
                    "#A65628", "#F781BF", "#999999", "#E41A1C", "#377EB8"),
       rmHt = F,
       addPval = F,
       pvalX = 0.01,
       pvalY = 0.01,
       legend.position = "top",
       base_size = 18,
       termWidth = 30)
dev.off()

png(file="04.GSEA_UBA52_GSEA_top10.png", width=17,height=8, units = "in",res=600,family = 'Times')
gseaNb(object = KEGG,
       geneSetID = top10$ID,
       subPlot=3,
       newGsea = F,
       curveCol = c("#76BA99", "#EB4747", "#996699", "#5C88DA", "#FFCD00",
                    "#A65628", "#F781BF", "#999999", "#E41A1C", "#377EB8"),
       rmHt = F,
       addPval = F,
       pvalX = 0.01,
       pvalY = 0.01,
       legend.position = "top",
       base_size = 18,
       termWidth = 30)
dev.off()
save.image('04.GSEA_UBA52.rda')
