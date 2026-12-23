rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, '10_drugSensitivity')
if (!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

if (T){
  library(oncoPredict)
  library(readxl)
  library(tidyverse)
  library(data.table)
  library(ggplot2)
  library(ggpubr)
  library(cowplot)
  library(limma)
  library(parallel)
}

set.seed(12345)
unzip('DataFiles.zip')

data <- read.csv('../00_rawdata/TCGA-CESC/01_TCGA_CESC_fpkm_log.csv',check.names = F,row.names = 1)
Group <- read.csv('../04_riskScore1/03.riskScore_train_data_riskScore.csv',check.names = F)
Group <- Group[,c(1,ncol(Group))]
colnames(Group)[1] <- 'sample'

data <- data[,colnames(data) %in% Group$sample]
data <- as.matrix(data)

GDSC2_Expr=readRDS(file='DataFiles/DataFiles/Training Data/GDSC2_Expr (RMA Normalized and Log Transformed).rds')
GDSC2_Res=readRDS(file = 'DataFiles/DataFiles/Training Data/GDSC2_Res.rds')

library(readxl)

group <- read_excel("DataFiles/DataFiles/GLDS/GDSCv2/Cell_Lines_Details.xlsx", sheet = 'COSMIC tissue classification')

table(group$Site)
group <- group[group$Site == 'cervix',]
group$COSMIC_ID <- paste0("COSMIC_", group$COSMIC_ID)

GDSC2_Expr <- GDSC2_Expr[,intersect(colnames(GDSC2_Expr), group$COSMIC_ID)]
GDSC2_Res <- GDSC2_Res[intersect(rownames(GDSC2_Res),group$COSMIC_ID), , drop = F]

na_cols <- which(apply(GDSC2_Res, 2, function(x) all(is.na(x))))
if (length(na_cols) > 0) GDSC2_Res <- GDSC2_Res[, -na_cols, drop = F]

common_samples <- intersect(colnames(GDSC2_Expr), rownames(GDSC2_Res))
GDSC2_Expr <- GDSC2_Expr[, common_samples, drop = F]
GDSC2_Res <- GDSC2_Res[common_samples, , drop = F]

calcPhenotype(trainingExprData = GDSC2_Expr,
              trainingPtype = GDSC2_Res,
              testExprData = data,
              batchCorrect = 'eb',
              powerTransformPhenotype = TRUE,
              removeLowVaryingGenes = 0.2,
              minNumSamples = 20,
              printOutput = TRUE,
              removeLowVaringGenesFrom = 'homogenizeData')

save.image('drugSensitivity.RData')

stopifnot(nrow(Group) == 170L)
GDSC2 = read.table(
  "./calcPhenotype_Output/DrugPredictions.csv", header = TRUE, row.names = 1, sep = ","
)  %>%
  rownames_to_column("sample") %>%
  pivot_longer(cols = -sample, names_to = "drug", values_to = "IC50") %>%
  merge(Group, ., by = "sample")

GDSC2$drug = sub("_.*", "", GDSC2$drug)

num_drug<- length(unique(GDSC2$drug))
cat('药物共有 ', num_drug, '个')

wilcox_results = data.frame()
for (drug in unique(GDSC2$drug)) {
  data_subset = GDSC2[GDSC2$drug == drug, ]
  test_result = wilcox.test(IC50 ~ risk_group, data = data_subset)
  wilcox_results = rbind(wilcox_results, data.frame(
    drug = drug,
    p_value = test_result$p.value
  ))
}

wilcox_results$adj_p_value <- p.adjust(wilcox_results$p_value, method = "BH")

write.csv(wilcox_results, '01.drugSensitivity_drug_all.csv', quote = F, row.names = F)

wilcox_results1 <- wilcox_results[wilcox_results$adj_p_value < 0.05, ]
cat("校正后 P<0.05 的药物有", nrow(wilcox_results1), ' 个')

write.csv(wilcox_results1, '01.drugSensitivity_DEdrug.csv', quote = F, row.names = F)

top10_drug <- wilcox_results1[order(wilcox_results1$adj_p_value), ][1:10, ]
significant_drugs = top10_drug$drug

p = base::list()
for (drug in significant_drugs) {
  plot_data = GDSC2[GDSC2$drug == drug, ]


  adj_p <- wilcox_results1$adj_p_value[wilcox_results1$drug == drug]


  symnum.args <- list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),
                      symbols = c("***", "**", "*", "ns"))
  symbol <- symnum.args$symbols[findInterval(adj_p, symnum.args$cutpoints, rightmost.closed = TRUE)]


  y_max <- max(plot_data$IC50, na.rm = TRUE)

  p[[drug]] = ggplot(plot_data, aes(x = risk_group, y = IC50, fill = risk_group)) +
    geom_boxplot() +
    geom_jitter(shape = 16, position = position_jitter(0.2), alpha = 0.5) +
    labs(title = paste("IC50 Difference for", drug), x = "", y = "IC50") +
    theme_minimal() +
    theme(legend.position = "none") +

    annotate("text", x = 1.5, y = y_max * 1.1, label = symbol, size = 5, fontface = "bold")
}
length(p)
P = plot_grid(plotlist = p, nrow = 2)
ggsave("01.drugSensitivity_risk_box&points.pdf", P, width = 16, height = 6)
ggsave("01.drugSensitivity_risk_box&points.png", P, width = 16, height = 6, dpi = 600)
