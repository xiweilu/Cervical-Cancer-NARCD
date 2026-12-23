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
train_data <- dat[,group$sample]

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

library(pheatmap)

annotation_col <- group %>% column_to_rownames(var = 'sample')
scores2 <- scores[, rownames(annotation_col)]

p <- pheatmap(scores2,
              annotation_col = annotation_col,
              show_colnames = F,
              fontsize_row = 12,
              fontsize_col=12,
              cluster_cols = F,
              scale = "row")

png('01.Heatmap.png',w=8,h=12,units = "in",res = 600)
print(p)
dev.off()
pdf("01.Heatmap.pdf",w=8,h=12)
print(p)
dev.off()

CIBERSORT <- as.data.frame(t(scores)) %>% rownames_to_column(var = 'sample')
violin_dat <- merge(CIBERSORT, group, by = 'sample')
violin_dat <- violin_dat %>%
  pivot_longer(
    cols = -c("sample", "group"),
    names_to = "ImmuneCell",
    values_to = "Score"
  )
colnames(violin_dat)

library(rstatix)
stat_cibersort <- violin_dat %>%
  group_by(ImmuneCell) %>%
  wilcox_test(Score ~ group) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj")

DE.cibersort <- stat_cibersort[which(stat_cibersort$p.adj < 0.05), ]
cat('得到DECs ：',DE.cibersort$ImmuneCell, sep = '\n')

write.csv(stat_cibersort, file = '02.wilcox_test.csv')
write.csv(DE.cibersort, file = '02.wilcox_sig.csv')
colnames(violin_dat)

violin.sig <- violin_dat[violin_dat$ImmuneCell %in% DE.cibersort$ImmuneCell,]
class(violin.sig$group)
violin.sig$group <- as.factor(violin.sig$group)

library(ggpubr)
p <- ggplot(violin.sig, aes(x = ImmuneCell, y = Score, fill = group)) +


  stat_boxplot(geom = "errorbar",
               width = 0.1,
               position = position_dodge(0.9)) +
  geom_boxplot(aes(x = ImmuneCell, y = Score, fill = group),
               width = 0.2,
               position = position_dodge(0.9),
               outlier.shape = NA,
               outlier.colour = NA)+
  scale_fill_manual(values = c("#4DBBD5FF","#DC0000FF"), name = "Group")+
  labs(title = "", x = "", y = "Score", size = 20) +
  stat_compare_means(data = violin.sig,
                     mapping = aes(group = group),
                     label = "p.signif",
                     method = 'wilcox.test',
                     paired = F) +
  theme_bw()+
  theme(plot.title = element_text(hjust = 0.5, colour = "black", face = "bold", size = 18),
        axis.text.x = element_text(angle = 45, hjust=1, colour = "black", face = "bold", size = 10),
        axis.text.y = element_text(hjust = 0.5, colour ="black", face="bold", size=12),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        legend.text = element_text(face = "bold", hjust = 0.5, colour = "black", size = 12),
        legend.title = element_text(face = "bold", size = 12),
        legend.position = "top",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
ggsave(filename = '02.sigcell_violin.pdf',p,w=12,h=8)
ggsave(filename = '02.sigcell_violin.png',p,w=12,h=8,dpi = 600)

library(corrplot)
ssgsea_score <- scores[DE.cibersort$ImmuneCell, ]
cor_res <- round(cor(t(ssgsea_score), method = 'spearman'), 3)

p.mat_raw <- ggcorrplot::cor_pmat(t(ssgsea_score))

p_vec <- p.mat_raw[lower.tri(p.mat_raw)]
p_adj_vec <- p.adjust(p_vec, method = "BH")
p.mat <- p.mat_raw
p.mat[lower.tri(p.mat)] <- p_adj_vec
p.mat[upper.tri(p.mat)] <- t(p.mat)[upper.tri(p.mat)]

sig_mask <- (abs(cor_res) > 0.3) & (p.mat < 0.05)
p.mat_plot <- matrix(1, nrow = nrow(p.mat), ncol = ncol(p.mat), dimnames = dimnames(p.mat))
p.mat_plot[sig_mask] <- p.mat[sig_mask]

col2 <- colorRampPalette(c("#33A02C","white" ,"#7876B1"),alpha = TRUE)
cor <- cor_res
p <- p.mat
write.csv(cor, "03.sigcell_cor.csv")
write.csv(p, "03.sigcell_pvalue_adj.csv")

col1 = colorRampPalette(colors =c("#0072B5","gray","#BC3C29"),space="Lab")
pdf(file = "03.cor_heatmap.pdf",width = 10,height = 8,family="Times")
corrplot(corr = cor_res,
         p.mat = p.mat_plot,
         method = "circle",
         type = "upper",
         tl.pos = "lt", tl.cex = 1, tl.col = "black", tl.srt = 45, tl.offset=0.5,
         insig = "label_sig", sig.level = c(.001, .01, .05), pch.cex = 1.1,
         col = col1(10))
corrplot(corr = cor_res,
         type="lower",
         add=TRUE,
         method="number",
         tl.pos = "n",
         cl.pos = "n",
         diag=FALSE,
         number.cex = 1.1,
         col = col1(13))
dev.off()

png(file = "03.cor_heatmap.png",width = 10,height = 8,family="Times", res = 600,units = 'in')
corrplot(corr = cor_res,
         p.mat = p.mat_plot,
         method = "circle",
         type = "upper",
         tl.pos = "lt", tl.cex = 1, tl.col = "black", tl.srt = 45, tl.offset=0.5,
         insig = "label_sig", sig.level = c(.001, .01, .05), pch.cex = 1.1,
         col = col1(10))
corrplot(corr = cor_res,
         type="lower",
         add=TRUE,
         method="number",
         tl.pos = "n",
         cl.pos = "n",
         diag=FALSE,
         number.cex = 1.1,
         col = col1(10))
dev.off()

hubgene <- read.csv("../04_riskScore1/03.riskScore_Lasso_gene_coef.csv")
dat_hubgene <- dat[hubgene$Gene,] %>% t %>% as.data.frame
dat_hubgene <- dat_hubgene[group$sample,]
dat_diffcell <- t(ssgsea_score)

cor_r <- cor(dat_diffcell, dat_hubgene, method = "spearman")
cor_p_raw <- WGCNA::corPvalueStudent(cor_r, length(rownames(dat_hubgene)))

cor_p_vec <- as.vector(cor_p_raw)
cor_p_adj_vec <- p.adjust(cor_p_vec, method = "BH")
cor_p_adj <- matrix(cor_p_adj_vec, nrow = nrow(cor_p_raw), ncol = ncol(cor_p_raw),
                    dimnames = dimnames(cor_p_raw))

cor_r2 <- cor_r %>% as.data.frame %>% tibble::rownames_to_column(var = "gene1") %>%
  tidyr::gather(., gene2, Correlation, -gene1)
cor_p2 <- cor_p_adj %>% as.data.frame %>% tibble::rownames_to_column(var = "gene1") %>%
  tidyr::gather(., gene2, Pvalue, -gene1)
cor_dat <- cbind(cor_r2, cor_p2)[, c("gene1", "gene2", "Correlation", "Pvalue")]
colnames(cor_dat) <- c('cell', 'Type', 'correlation', 'p.adj')
cor_dat$cell <- gsub('.', ' ', cor_dat$cell, fix = TRUE)
write.csv(cor_dat, "04.gene_sigcell_cor_adj.csv")
dim(cor_dat)

cor_dat2 <- subset(cor_dat, abs(cor_dat$correlation) > 0.3 & cor_dat$p.adj < 0.05)
dim(cor_dat2)

cor <- cor_dat
cor$correlation1 <- cut(abs(cor$correlation),
                        breaks = c(0, 0.3, 0.5, 0.7, 0.9, 1),
                        labels = c("< 0.3", "0.3 - 0.5", "0.5 - 0.7", "0.7 - 0.9", "> 0.9"),
                        right = FALSE)
cor$Pvalue <- cut(cor$p.adj,
                  breaks = c(0, 0.001, 0.01, 0.05, 1),
                  labels = c("< 0.001", "< 0.01", "< 0.05", "> 0.05"),
                  right = FALSE)
cor <- cor[order(cor$correlation), ]
cor$cell <- factor(cor$cell)

p <- ggplot(cor, aes(x = correlation, y = cell, color = Pvalue)) +
  scale_color_manual(name = "p.adj",
                     values = c("#E18727", "#0072B5", "#20854E", "gray")) +
  geom_segment(aes(x = 0, y = cell, xend = correlation, yend = cell), linewidth = 1) +
  geom_point(aes(size = correlation1)) +
  theme_bw() +
  labs(size = "Correlation") +
  xlab("Correlation coefficient") + ylab("") +
  theme(axis.title.x = element_text(size = 20, family = "Times", face = "bold", color = 'black'),
        axis.text.x = element_text(size = 16, family = "Times", face = "plain", color = 'black'),
        axis.title.y = element_text(size = 20, family = "Times", face = "bold", color = 'black'),
        axis.text.y = element_text(size = 16, family = "Times", face = "plain", color = 'black'),
        strip.text = element_text(size = 16, family = "Times", face = "plain", color = 'black'),
        plot.title = element_text(size = 22, family = "Times", face = "bold", color = 'black'),
        legend.title = element_text(size = 16, family = "Times", face = "bold", color = 'black'),
        legend.text = element_text(size = 14, family = "Times", face = "bold", color = 'black'),
        legend.position = "right") +
  facet_grid(. ~ Type)
ggsave("04.gene_sigcell_cor.pdf", width = 12, height = 6)
ggsave("04.gene_sigcell_cor.png", width = 12, height = 6, dpi = 600)
