rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "11_Exp")
if(!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

if (T){
  library(limma)
  library(reshape2)
  library(ggpubr)
  library(corrplot)
  library(tibble)
}

data <- read.csv('../00_rawdata/GSE9750/GSE9750_exp.csv', check.names = F, row.names = 1)

geneRT <- read.csv('../04_riskScore1/03.riskScore_Lasso_gene_coef.csv',header = T)
sameGene <- intersect(geneRT$Gene, row.names(data))
data <- t(data[sameGene,])
data <- as.data.frame(data)
data <- rownames_to_column(data,var = 'sample')

group <- read.csv('../00_rawdata/GSE9750/GSE9750_group.csv')
colnames(group)[2] <- 'Type'
rt <- merge(data,group,by = 'sample')
rt <- column_to_rownames(rt,var = 'sample')
table(rt$Type)

rt$Type <- factor(rt$Type, levels = c("Control", "CC"))
levels(rt$Type)

data=melt(rt, id.vars=c("Type"))
colnames(data)=c("Type", "Gene", "Expression")

pval_list <- list()
for (g in unique(data$Gene)) {
  sub <- data[data$Gene == g, ]
  test <- wilcox.test(Expression ~ Type, data = sub)
  pval_list[[g]] <- test$p.value
}
pval_df <- data.frame(Gene = names(pval_list), raw_p = unlist(pval_list))
pval_df$adj_p <- p.adjust(pval_df$raw_p, method = "BH")
pval_df$signif <- ifelse(pval_df$adj_p < 0.001, "***",
                         ifelse(pval_df$adj_p < 0.01, "**",
                                ifelse(pval_df$adj_p < 0.05, "*", "ns")))

p=ggboxplot(data, x="Gene", y="Expression", fill = "Type",
            xlab="",
            ylab="Gene expression",
            legend.title="GSE9750",
            palette = c("#0088FF", "#FF5555"), width=0.75)
p=p+rotate_x_text(45)

p1 <- p + geom_text(data = pval_df,
                    aes(x = Gene, y = max(data$Expression)*1.05, label = signif),
                    inherit.aes = FALSE, size = 4, vjust = 0)

pdf(file = "01_expression_tumor.pdf", width = 6, height = 4.5)
print(p1)
dev.off()

png(file = "01_expression_tumor.png", width = 6, height = 4.5,
    units = "in", res = 600)
print(p1)
dev.off()

rm(list = ls());gc()

data <- read.csv('../00_rawdata/GSE56363/GSE56363_exp.csv', check.names = F, row.names = 1)

geneRT <- read.csv('../04_riskScore1/03.riskScore_Lasso_gene_coef.csv',header = T)
sameGene <- intersect(geneRT$Gene, row.names(data))
data <- t(data[sameGene,])
data <- as.data.frame(data)
data <- rownames_to_column(data,var = 'sample')

group <- read.csv('../00_rawdata/GSE56363/GSE56363_group.csv')
colnames(group)[2] <- 'Type'
rt <- merge(data,group,by = 'sample')
rt <- column_to_rownames(rt,var = 'sample')
table(rt$Type)

data=melt(rt, id.vars=c("Type"))
colnames(data)=c("Type", "Gene", "Expression")

pval_list <- list()
for (g in unique(data$Gene)) {
  sub <- data[data$Gene == g, ]
  test <- wilcox.test(Expression ~ Type, data = sub)
  pval_list[[g]] <- test$p.value
}
pval_df <- data.frame(Gene = names(pval_list), raw_p = unlist(pval_list))
pval_df$adj_p <- p.adjust(pval_df$raw_p, method = "BH")
pval_df$signif <- ifelse(pval_df$adj_p < 0.001, "***",
                         ifelse(pval_df$adj_p < 0.01, "**",
                                ifelse(pval_df$adj_p < 0.05, "*", "ns")))

p=ggboxplot(data, x="Gene", y="Expression", fill = "Type",
            xlab="",
            ylab="Gene expression",
            legend.title="GSE56363",
            palette = c("#0088FF", "#FF5555"), width=0.75)
p=p+rotate_x_text(45)

p1 <- p + geom_text(data = pval_df,
                    aes(x = Gene, y = max(data$Expression)*1.05, label = signif),
                    inherit.aes = FALSE, size = 4, vjust = 0)

pdf(file = "01_expression_radiotherapy.pdf", width = 6, height = 4.5)
print(p1)
dev.off()

png(file = "01_expression_radiotherapy.png", width = 6, height = 4.5,
    units = "in", res = 600)
print(p1)
dev.off()
