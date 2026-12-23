rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "01_DEGs(radiotherapy)")
if(!dir.exists(output)){
  dir.create(output, recursive = T)
}
setwd(output)

if (T) {
  library(limma)
  library(ggplot2)
  library(pheatmap)
  library(dplyr)
  library(ggrepel)
  library(DESeq2)
  library(ComplexHeatmap)
  library(circlize)
  library(RColorBrewer)
}

group_file <- "../00_rawdata/GSE56363/GSE56363_group.csv"
group_info <- read.csv(group_file)
colnames(group_info)[2] <- 'group'
table(group_info$group)

expr_data <- read.csv('../00_rawdata/GSE56363/GSE56363_exp.csv', row.names = 1)
group_info <- group_info[match(colnames(expr_data), group_info$sample), ]

group <- factor(group_info$group)

design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

print(paste("Design matrix columns for:", colnames(design)))

if (nrow(design) != ncol(expr_data)) {
  stop(paste("设计矩阵的行数与表达数据的列数不匹配，跳过数据集：GSE56363"))
}

fit <- lmFit(expr_data, design)

contrast_matrix <- makeContrasts(disease_vs_control = NCR - CR, levels = design)

fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

DEGs <- topTable(fit2, coef = "disease_vs_control", number = Inf, adjust.method = "BH")

DEGs <- na.omit(DEGs)
DEGs <- DEGs %>%
  mutate(
    group = case_when(
      P.Value < 0.05 & logFC > 0.5 ~ "Up",
      P.Value < 0.05 & logFC < -0.5 ~ "Down",
      TRUE ~ "None"
    )
  )
table(DEGs$group)

write.csv(DEGs,'01.DEGs_all.csv')

DEGs_filtered <- DEGs[DEGs$P.Value < 0.05 & abs(DEGs$logFC) > 0.5, ]
cat("得到DEGs ",nrow(DEGs_filtered),' 个')

write.csv(DEGs_filtered, file.path(getwd(), '02.DEGs_diff.csv'))

sig_genes <- data.frame(gene = rownames(DEGs_filtered))
write.table(sig_genes, file = "03.DEGs_Genes.csv", row.names = FALSE,col.names = F,sep = ',')

nrow(DEGs_filtered)
DEGs_df <- data.frame(DEGs)

DEGs_df$Significance <- ifelse(
  DEGs_df$P.Value < 0.05 & DEGs_df$logFC > 0.5,
  "Up",
  ifelse(
    DEGs_df$P.Value < 0.05 & DEGs_df$logFC < -0.5,
    "Down",
    "Not"
  )
)

DEGs_df$Label <- ifelse(
  DEGs_df$P.Value < 0.05 & abs(DEGs_df$logFC) > 0.5,
  rownames(DEGs_df),
  NA
)

upregulated_genes <- DEGs_df[DEGs_df$logFC > 0.5, ]
upregulated_genes <- upregulated_genes[upregulated_genes$P.Value < 0.05 & abs(upregulated_genes$logFC) > 0.5, ]
downregulated_genes <- DEGs_df[DEGs_df$logFC < -0.5, ]
downregulated_genes <- downregulated_genes[downregulated_genes$P.Value < 0.05 & abs(downregulated_genes$logFC) > 0.5, ]

top10_upregulated <- upregulated_genes[order(upregulated_genes$P.Value), ][1:10, ]
top10_downregulated <- downregulated_genes[order(downregulated_genes$P.Value), ][1:10, ]

top20_genes <- rbind(top10_upregulated, top10_downregulated)

DEGs_df$Label[rownames(DEGs_df) %in% rownames(top20_genes)] <- rownames(top20_genes)

set.seed(123456)

p <- ggplot(DEGs_df, aes(x = logFC, y = -log10(P.Value))) +
  geom_point(aes(color = Significance)) +
  xlab("Log2 Fold Change") +
  ylab("-log10(P.Value)") +
  scale_color_manual(values = c("#2E5AAC", "#E6E6E6", "#D62728")) +

  theme(plot.title = element_text(size = 14, hjust = 0.5, face = "bold"))

p <- p +

  geom_vline(xintercept = c(-1, 1),
             linetype = "dashed",
             color = "grey40",
             linewidth = 0.5) +

  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed",
             color = "grey40",
             linewidth = 0.5)

p <- p + geom_label_repel(
  data = top20_genes,

  aes(label = Label),
  box.padding = 0.5,
  point.padding = 0.6,
  min.segment.length = 0.2,
  size = 3,
  force = 20,
  max.overlaps = Inf,
  na.rm = TRUE
) +
  theme_bw()+
  labs(title = "GSE56363 NCR vs CR")+
  theme(plot.title = element_text(hjust = 0.5))

ggsave('04.DEGs_volcano.pdf', plot = p,width = 6, height = 6,dpi = 600)
ggsave('04.DEGs_volcano.png', plot = p,width = 6, height = 6,dpi = 600)

top10_up <- DEGs_df %>% filter(Significance == "Up") %>% top_n(-10, P.Value)
top10_down <- DEGs_df %>% filter(Significance == "Down") %>% top_n(-10, P.Value)
top20 <- c(rownames(top10_up), rownames(top10_down))

de_expr <- expr_data[top20, ]
madt <- as.matrix(de_expr)
madt2 <- t(scale(t(madt)))
range(madt2)

col_fun <- colorRamp2(c(min(madt2), 0, max(madt2)), c("#2166AC", "#F7F7F7", "#B2182B"))

ha1 = HeatmapAnnotation(
  group = group_info$group,
  col = list(group = c("CR" = "#4393C3", "NCR" = "#D6604D"))
)

pdf_file <- paste0("05.DEGs_heatmap.pdf")
pdf(file.path(getwd(), pdf_file), width = 10, height = 8)
p2 <- densityHeatmap(madt2,
                     col = colorRampPalette(c("#4F94CD", "white", "#8B1A1A"))(50),
                     quantile_gp = gpar(fontsize = 9),
                     title = paste("Heatmap Plot: GSE56363 NCR vs CR"),
                     ylab = "Expression",
                     top_annotation = ha1) %v%
  Heatmap(madt2,
          name = "expression",
          col = col_fun,
          show_row_names = TRUE,
          show_column_names = FALSE,
          cluster_rows = FALSE,
          height = unit(15, "cm"))
print(p2)
dev.off()

png_file <- paste0("05.DEGs_heatmap.png")
png(file.path(getwd(), png_file), width = 10, height = 8, res = 600,units = 'in')
p2 <- densityHeatmap(madt2,
                     col = colorRampPalette(c("#4F94CD", "white", "#8B1A1A"))(50),
                     quantile_gp = gpar(fontsize = 9),
                     title = paste("Heatmap Plot: GSE56363 NCR vs CR"),
                     ylab = "Expression",
                     top_annotation = ha1) %v%
  Heatmap(madt2,
          name = "expression",
          col = col_fun,
          show_row_names = TRUE,
          show_column_names = FALSE,
          cluster_rows = FALSE,
          height = unit(15, "cm"))
print(p2)
dev.off()

cat(paste("热图已保存为：", pdf_file, "和", png_file, "\n"))
