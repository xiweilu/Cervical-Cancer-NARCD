rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, '04_riskScore1')
if (!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

library(tibble)
library(tidyverse)
library(caret)

CC <- read.csv('../00_rawdata/TCGA-CESC/01_TCGA_CESC_fpkm_log.csv',
               check.names = F,row.names = 1)
CC <- as.data.frame(t(CC))

CC_sur <- read.csv('../00_rawdata/TCGA-CESC/00_TCGA_CESC_sur.csv',row.names = 1)

set.seed(1446)
inTrain <- createDataPartition(
  y = CC_sur$OS,
  p = 0.6,
  list = FALSE
)

train_data_sur <- CC_sur[inTrain, ]
test_data_sur <- CC_sur[-inTrain, ]

train_data_exp <- as.data.frame(t(CC[rownames(train_data_sur),]))
test_data_exp <- as.data.frame(t(CC[rownames(test_data_sur),]))

write.csv(train_data_exp, '00.riskScore_train_exp.csv')
write.csv(test_data_exp, '00.riskScore_test_exp.csv')

train_data_sur <- rownames_to_column(train_data_sur, var = 'sample')
test_data_sur <- rownames_to_column(test_data_sur, var = 'sample')

write.csv(train_data_sur, '00.riskScore_train_sur.csv', quote = F,row.names = F)
write.csv(test_data_sur, '00.riskScore_test_sur.csv', quote = F,row.names = F)

rm(list = ls());gc()
library(tibble)
library(dplyr)

if (T){

  gene_veen <- read.csv("../02_venn/02.venn_interGenes.csv",header = F)
  intersectGenes<-gene_veen$V1


  train_exp <- read.csv('./00.riskScore_train_exp.csv',
                       row.names = 1,check.names = F)

  train_exp <- as.data.frame(t(train_exp))
  train_exp$sample <- rownames(train_exp)

  train_sur <- read.csv('./00.riskScore_train_sur.csv')
  train <- merge(train_sur,train_exp,by = 'sample')
  train <- column_to_rownames(train,var = 'sample')

  train_data <- train[, c("OS", "OS.time", intersectGenes)]
  train_data <- subset(train_data, train_data$OS.time > 0)
  for(i in 3:ncol(train_data)) {
    train_data[,i] <- as.numeric(as.character(train_data[,i]))
  }


  test_data <- read.csv('./00.riskScore_test_exp.csv',
                            row.names = 1,check.names = F)
  test_data <- as.data.frame(t(test_data))
  test_data$sample <- rownames(test_data)
  test_sur <- read.csv('./00.riskScore_test_sur.csv')
  test <- merge(test_sur,test_data,by = 'sample')
  test <- column_to_rownames(test,var = 'sample')
}

if (T){
  library(survminer)
  library(tidyverse)
  library(survival)
  library(grid)
  library(forestploter)
  library(ggplot2)
  library(gridExtra)
}

if (T){
  Coxoutput <- data.frame(gene = character(),
                          HR = numeric(),
                          z = numeric(),
                          pvalue = numeric(),
                          lower = numeric(),
                          upper = numeric(),
                          stringsAsFactors = FALSE)

  for(i in 3:ncol(train_data)){
    g <- colnames(train_data)[i]
    cox <- coxph(Surv(OS.time, OS) ~ train_data[,i],
                 data = train_data)
    coxSummary = summary(cox)

    Coxoutput <- rbind.data.frame(Coxoutput,
                                  data.frame(gene = g,
                                             HR = as.numeric(coxSummary$coefficients[,"exp(coef)"])[1],
                                             z = as.numeric(coxSummary$coefficients[,"z"])[1],
                                             pvalue = as.numeric(coxSummary$coefficients[,"Pr(>|z|)"])[1],
                                             lower = as.numeric(coxSummary$conf.int[,3][1]),
                                             upper = as.numeric(coxSummary$conf.int[,4][1]),
                                             stringsAsFactors = FALSE),
                                  stringsAsFactors = FALSE)
  }

  Coxoutput1 <- Coxoutput[which(Coxoutput$pvalue < 0.05),]
  significant_genes<-Coxoutput1$gene

  dat3<-Coxoutput1
  dat3$HR_CI <- sprintf("%.3f (%.3f-%.3f)",
                        dat3$HR,
                        dat3$lower,
                        dat3$upper)
}

all_plot_list <- list()
PH_significant_genes <- c()

ph_test_results <- data.frame(
  gene = character(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)

cat("开始处理所有基因的残差图...\n")
for (i in 1:length(significant_genes)) {
  gene_name <- significant_genes[i]

  formula <- as.formula(paste("Surv(OS.time, OS) ~ `", gene_name, "`", sep=""))
  tryCatch({
    cox_model <- coxph(formula, data = train_data)

    ph_test <- cox.zph(cox_model)

    p_value <- ph_test$table[1, 3]
    p_value_text <- sprintf("P = %.4f", p_value)


    ph_test_results <- rbind(ph_test_results,
                             data.frame(gene = gene_name, p_value = p_value))

    if (p_value > 0.05) {
      PH_significant_genes <- c(PH_significant_genes, gene_name)
    }

    plot_obj <- ggcoxzph(ph_test)

    if (is.list(plot_obj) && !inherits(plot_obj, "ggplot")) {
      plot <- plot_obj[[1]]
    } else {
      plot <- plot_obj
    }

    plot <- plot + ggtitle(paste0(gene_name, " (", p_value_text, ")"))+
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

    all_plot_list[[i]] <- plot

    cat(paste("处理基因:", gene_name, "(", i, "/", length(significant_genes), "), P值 =", p_value_text, "\n"))

  }, error = function(e) {

    ph_test_results <- rbind(ph_test_results,
                             data.frame(gene = gene_name, p_value = NA))

    cat(paste("处理基因", gene_name, "时出错:", conditionMessage(e), "\n"))

    all_plot_list[[i]] <- ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = paste("错误:", gene_name)) +
      theme_void() +
      ggtitle(gene_name)
  })
}

valid_plots <- list()
for (i in 1:length(all_plot_list)) {
  if (inherits(all_plot_list[[i]], "ggplot")) {
    valid_plots[[length(valid_plots) + 1]] <- all_plot_list[[i]]
  } else {
    cat(paste("警告: 第", i, "个图形不是有效的ggplot对象，将被跳过\n"))
  }
}

total_valid_plots <- length(valid_plots)
cat(paste("共有", total_valid_plots, "个有效图形需要分页输出\n"))

output_dir <- "uniCox_PH"
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
  cat("创建输出文件夹:", output_dir, "\n")
}

per_page <- 4
n_pages <- ceiling(total_valid_plots / per_page)
cat(paste("共需要输出", n_pages, "页，每页", per_page, "个基因\n"))

for (page in 1:n_pages) {
  start_idx <- (page - 1) * per_page + 1
  end_idx <- min(page * per_page, total_valid_plots)
  current_plots <- valid_plots[start_idx:end_idx]


  ncols <- 4
  nrows <- ceiling(length(current_plots) / ncols)

  cat(paste("保存第", page, "页 (基因", start_idx, "-", end_idx, ")\n"))


  pdf_filename <- file.path(output_dir, paste0("01.riskScore_uniCox_PH_test_page", page, ".pdf"))
  pdf(pdf_filename, width = 16, height = nrows * 4)
  print(paste("保存到", pdf_filename))
  grid.arrange(grobs = current_plots, ncol = ncols)
  dev.off()


  png_filename <- file.path(output_dir, paste0("01.riskScore_uniCox_PH_test_page", page, ".png"))
  png(png_filename, width = 16, height = nrows * 4, res = 600, units = 'in')
  print(paste("保存到", png_filename))
  grid.arrange(grobs = current_plots, ncol = ncols)
  dev.off()
}

cat(paste("共有", length(PH_significant_genes), "个基因的 p 值 > 0.05:"))
cat(PH_significant_genes, sep = "\n")
write.csv(data.frame(Gene = PH_significant_genes),
          file.path(output_dir, "01.riskScore_PH_significant_genes.csv"),
          row.names = FALSE)

cat("所有图形已保存完成！输出目录:", output_dir, "\n")

dat3 <- merge(dat3, ph_test_results)
colnames(dat3)[8] <- 'PH_test_pvalue'

empty_row <- data.frame(
  gene = "",
  HR = "",
  z = "",
  pvalue = "",
  lower = "",
  upper = "",
  HR_CI = "",
  PH_test_pvalue = '',
  stringsAsFactors = FALSE
)

dat3_new <- rbind(
  dat3,
  empty_row
)

dat3_new$` ` <- paste(rep(" ", 20), collapse = " ")

library(grid)
library(forestploter)

theme_custom <- forest_theme(
  base_size = 9,
  ci_pch = 18,
  ci_col = "red",
  ci_lty = 1,
  ci_lwd = 1.5,
  ci_Theight = 0.2,
  refline_gp = gpar(lwd = 1.5, lty = "dashed", col = "black"),
  vertline_lwd = 1.2,
  vertline_col = "grey50",
  summary_fill = "darkgreen",
  summary_col = "darkgreen",
  footnote_gp = gpar(cex = 0.7, fontface = "italic", col = "darkred"),
  row_height = 0.8,
  lineheight = 1,
  col_width = c(2, 1, 1)
)

p <- forest(dat3_new[, c(1, 2, 4, 9, 7, 8)],
            est = dat3$HR,
            lower = dat3$lower,
            upper = dat3$upper,
            sizes = 0.8,
            ci_column = 4,
            ref_line = 1,
            arrow_lab = c("Protective", "Risk"),
            xlim = c(0.5, 3),
            ticks_at = c(0.5, 1, 1.5,2,2.5,3),
            mar = c(4, 4, 2, 2),
            footnote = "Forest plot of hazard ratios\nwith 95% confidence intervals",
            theme = theme_custom,
            align = c("left", "right", "right")
)

g <- add_border(p, part = "header", row = 1, where = "top")
g <- add_border(g, part = "header", row = 1, where = "bottom")
g <- add_border(g, part = "header", row = 5, where = "bottom")
pdf("01.riskScore_uniCox_forestplot.pdf", width = 8, height = 4)
print(g)
dev.off()

png("01.riskScore_uniCox_forestplot.png", width = 8,height = 4, res = 600,units = 'in')
print(g)
dev.off()

write.csv(Coxoutput,"01.riskScore_uniCox_all_gene.csv", row.names = FALSE,quote = FALSE)
write.csv(Coxoutput1, "01.riskScore_uniCox_significant_gene.csv",row.names = FALSE, quote = FALSE)

train_data <- train_data %>%
  dplyr::select(1, 2, all_of(PH_significant_genes))
train_data <- subset(train_data, train_data$OS.time > 0)

for(i in 3:ncol(train_data)) {
  train_data[,i] <- as.numeric(as.character(train_data[,i]))
}

if (T){
  library(glmnet)
  library(survival)
  library(survminer)
  library(dplyr)
  library(pROC)
  library(survivalROC)
  library(ggsci)
  library(ggrepel)
}

set.seed(1446)

x_train <- as.matrix(train_data[, -c(1, 2)])
y_train <- Surv(train_data$OS.time, train_data$OS)

fit <- glmnet(x_train, y_train, family = "cox", maxit = 1000000)
cvfit <- cv.glmnet(x_train, y_train, family = "cox", nfolds = 10, maxit = 1000000)

if (T){
  pdf("02.riskScore_lasso_cv_fit.pdf", width = 5, height = 5)
  plot(cvfit)

  lambda_min_log <- log(cvfit$lambda.min)
  lambda_min_val <- round(cvfit$lambda.min, 4)
  usr <- par("usr")

  abline(v = lambda_min_log, lty = "dashed", col = "red")


  text(x = lambda_min_log+0.8,
       y = 11.1,
       labels = paste0("lambda.min = ", lambda_min_val),
       col = "red",
       pos = 3,
       cex = 0.8,
       offset = 1)
  dev.off()

  png("02.riskScore_lasso_cv_fit.png", width = 5, height = 5, units = 'in', res = 600)
  plot(cvfit)

  lambda_min_log <- log(cvfit$lambda.min)
  lambda_min_val <- round(cvfit$lambda.min, 4)


  usr <- par("usr")

  abline(v = lambda_min_log, lty = "dashed", col = "red")


  text(x = lambda_min_log+0.8,
       y = 11.1,
       labels = paste0("lambda.min = ", lambda_min_val),
       col = "red",
       pos = 3,
       cex = 0.8,
       offset = 1)
  dev.off()
}

x <- coef(fit)
tmp <- as.data.frame(as.matrix(x))
tmp$coef <- row.names(tmp)
tmp <- reshape::melt(tmp, id = "coef")
tmp$variable <- as.numeric(gsub("s", "", tmp$variable))
tmp$coef <- gsub('_','-',tmp$coef)
tmp$lambda <- fit$lambda[tmp$variable+1]
tmp$norm <- apply(abs(x[-1,]), 2, sum)[tmp$variable+1]

library(ggplot2)
library(ggrepel)
library(ggsci)

min_lambda <- min(tmp$lambda)
endpoints <- tmp[tmp$lambda == min_lambda,]

generate_101_colors <- function() {

  base_colors <- pal_npg()(10)
  all_colors <- colorRampPalette(base_colors)(11)
  return(all_colors)
}

color_palette <- generate_101_colors()

gene_names <- unique(tmp$coef)
named_colors <- setNames(color_palette[1:length(gene_names)], gene_names)

if (T){

  p <- ggplot(tmp, aes(log(lambda), value, color = coef)) +
    geom_vline(xintercept = log(cvfit$lambda.min), linewidth = 0.8,
               color = 'grey60', alpha = 0.8, linetype = 2) +
    geom_line(linewidth = 0.7) +
    xlab("Log Lambda") +
    ylab("Coefficients") +
    theme_bw(base_rect_size = 1.5) +
    scale_color_manual(values = named_colors) +
    scale_x_continuous(expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(expand = c(0.01, 0.01)) +
    theme(panel.grid = element_blank(),
          axis.title = element_text(size = 12, color = 'black'),
          axis.text = element_text(size = 10, color = 'black'),
          legend.title = element_blank(),
          legend.text = element_text(size = 8, color = 'black'),
          legend.position = 'right',
          legend.key.size = unit(0.4, "cm")) +
    annotate('text',
             x = log(cvfit$lambda.min)+0.8,
             y = 0.3,
             label = paste0('lambda.min = ', round(cvfit$lambda.min, 4)),
             color = 'black', size = 4)


  p <- p +
    geom_point(data = endpoints, aes(log(lambda), value, fill = coef),
               size = 1.5, shape = 21, color = "black", alpha = 0.8, show.legend = FALSE)


  p <- p + guides(color = guide_legend(override.aes = list(size = 2),
                                       ncol = 1))


  pdf("02.riskScore_lasso_enhanced_plot.pdf", width = 6, height = 4)
  print(p)
  dev.off()

  png("02.riskScore_lasso_enhanced_plot.png", width = 6, height = 4, res = 600, units = 'in')
  print(p)
  dev.off()
}

optimal_lambda <- cvfit$lambda.min
lasso_coef <- coef(cvfit, s = optimal_lambda)
selected_genes <- rownames(lasso_coef)[lasso_coef[, 1] != 0]
print(selected_genes)

train_data <- train_data[,c('OS','OS.time',selected_genes)]
test <- test[,c('OS','OS.time',selected_genes)]

lasso_coef_values <- as.vector(lasso_coef[selected_genes, 1])

train_data$riskScore <- apply(train_data[, selected_genes, drop=FALSE], 1,
                              function(x) sum(x * lasso_coef_values))

test$riskScore <- apply(test[, selected_genes, drop=FALSE], 1,
                            function(x) sum(x * lasso_coef_values))

train_data$riskScore <- as.numeric(train_data$riskScore)
test$riskScore <- as.numeric(test$riskScore)

train_data$OS <- as.numeric(train_data$OS)
test$OS <- as.numeric(test$OS)

train_data$OS.time <- as.numeric(train_data$OS.time)
test$OS.time <- as.numeric(test$OS.time)

library(survminer)
library(survival)

train_cutpoint <- surv_cutpoint(
  data = train_data,
  time = "OS.time",
  event = "OS",
  variables = "riskScore",
  minprop = 0.3 )

estimated_cutoff <- train_cutpoint$cutpoint$cutpoint
if (!isTRUE(all.equal(estimated_cutoff, -7.39560973925627, tolerance=1e-8)))
  stop("Training fit differs from the reported fit. Check sample order and package versions.")
train_optimal_cutoff <- estimated_cutoff
writeLines(sprintf("%.17g", estimated_cutoff), "training_cutoff.txt")
cat('训练集的最佳截断值是：',train_optimal_cutoff)

train_data$risk_group <- ifelse(train_data$riskScore <= train_optimal_cutoff,
                                "Low risk",
                                "High risk")
train_data$risk_group <- factor(train_data$risk_group,
                                levels = c("Low risk", "High risk"))
table(train_data$risk_group)

# Apply the training threshold unchanged to the held-out set.
test$risk_group <- ifelse(test$riskScore <= train_optimal_cutoff,
                              "Low risk",
                              "High risk")
test$risk_group <- factor(test$risk_group,
                              levels = c("Low risk", "High risk"))
table(test$risk_group)

gene_coef_df <- data.frame(
  Gene = selected_genes,
  Coefficient = lasso_coef_values
)

gene_coef_df <- gene_coef_df[order(abs(gene_coef_df$Coefficient), decreasing = TRUE), ]
print(gene_coef_df)

write.csv(gene_coef_df,  "03.riskScore_Lasso_gene_coef.csv", row.names = FALSE, quote = FALSE)

train_data <- train_data %>%
  dplyr::select(OS, OS.time, all_of(selected_genes), riskScore, risk_group)

test <- test %>%
  dplyr::select(OS, OS.time, all_of(selected_genes), riskScore, risk_group)

write.csv(train_data,
          "03.riskScore_train_data_riskScore.csv",
          row.names = T, quote = FALSE)

write.csv(test,
          "03.riskScore_test_riskScore.csv",
          row.names = T,quote = FALSE)

risk_all <- rbind(train_data, test)
write.csv(risk_all,
          "03.riskScore_ALL_riskScore.csv",
          row.names = T,quote = FALSE)

library(survival)
library(survminer)
library(timeROC)

bioROC = function(inputFile, rocFile, plotTitle = 'TCGA-CC') {
  rt = read.csv(inputFile, header = TRUE, check.names = FALSE)
  rt$OS.time = rt$OS.time/365
  ROC_rt = timeROC(T = rt$OS.time, delta = rt$OS,
                   marker = rt$riskScore, cause = 1,
                   weighting = 'marginal',
                   times = c(1, 3, 5), ROC = TRUE,
                   iid = TRUE)


  ci_obj <- confint(ROC_rt, level = 0.95)
  ci_mat <- ci_obj$CI_AUC
  auc_values <- round(ROC_rt$AUC, 3)
  ci_lower <- round(ci_mat[,1] / 100, 3)
  ci_upper <- round(ci_mat[,2] / 100, 3)

  drawROC <- function() {
    par(mar = c(5, 4, 4, 2) + 0.1)
    plot(ROC_rt, time = 1, col = '#DC0000FF', title = FALSE, lwd = 2)
    plot(ROC_rt, time = 3, col = '#00A087FF', add = TRUE, title = FALSE, lwd = 2)
    plot(ROC_rt, time = 5, col = '#3C5488FF', add = TRUE, title = FALSE, lwd = 2)
    title(main = plotTitle, line = 0.5, cex.main = 1.2, font.main = 2)
    legend_labels <- c(
      paste0('AUC at 1 year: ', sprintf("%.3f", auc_values[1]),
             ' (95%CI: ', sprintf("%.3f", ci_lower[1]), '-', sprintf("%.3f", ci_upper[1]), ')'),
      paste0('AUC at 3 years: ', sprintf("%.3f", auc_values[2]),
             ' (95%CI: ', sprintf("%.3f", ci_lower[2]), '-', sprintf("%.3f", ci_upper[2]), ')'),
      paste0('AUC at 5 years: ', sprintf("%.3f", auc_values[3]),
             ' (95%CI: ', sprintf("%.3f", ci_lower[3]), '-', sprintf("%.3f", ci_upper[3]), ')')
    )
    legend('bottomright', legend_labels,
           col = c("#DC0000FF", '#00A087FF', '#3C5488FF'),
           lwd = 2, bty = 'n', cex = 0.8)
  }

  pdfFile <- paste0(tools::file_path_sans_ext(rocFile), ".pdf")
  pdf(file = pdfFile, width = 5, height = 5)
  drawROC()
  dev.off()

  pngFile <- paste0(tools::file_path_sans_ext(rocFile), ".png")
  png(filename = pngFile, width = 5, height = 5, units = "in", res = 600)
  drawROC()
  dev.off()

  message("ROC curves saved successfully with title '", plotTitle, "':")
  message("PDF: ", pdfFile)
  message("PNG: ", pngFile)
}

bioROC(inputFile = "03.riskScore_train_data_riskScore.csv",
       rocFile = "04.riskScore_train_data_roc",
       plotTitle = "TCGA-Train")

bioROC(inputFile = "03.riskScore_test_riskScore.csv",
       rocFile = "04.riskScore_test_roc",
       plotTitle = "TCGA-Test")

if (T){
  library(survival)
  library(survminer)
  library(pROC)
  library(survival)
  library(survminer)
  library(ggplot2)
}

fit_train <- survfit(Surv(OS.time, OS) ~ risk_group, data = train_data)

km_plot_train <- ggsurvplot(
  fit_train,
  data = train_data,
  pval = TRUE,
  conf.int = TRUE,
  risk.table = TRUE,
  risk.table.col = "strata",
  linetype = "strata",
  palette = c("#0072B5FF", "#BC3C29FF"),
  title = "TCGA-Train",
  legend.title = "Risk",
  legend.labs = c("Low", "High"),
  xlab = "Time (Days)",
  ylab = "Survival probability",
  font.title = 14,
  font.legend = 12,
  font.x = 12,
  font.y = 12,

  font.tickslab = 12,
  risk.table.height = 0.25
)

km_plot_train$plot <- km_plot_train$plot +
  theme(plot.title = element_text(hjust = 0.5))

train_pval <- surv_pvalue(fit_train)$pval

pdf("05.riskScore_train_data_KM.pdf", width = 6,     height = 6)
print(km_plot_train, newpage = FALSE)
dev.off()

png("05.riskScore_train_data_KM.png", width = 6, height = 6, units = 'in',   res = 600)
print(km_plot_train, newpage = FALSE)
dev.off()

fit_test <- survfit(Surv(OS.time, OS) ~ risk_group, data = test)

km_plot_test <- ggsurvplot(
  fit_test,
  data = test,
  pval = TRUE,
  conf.int = TRUE,
  risk.table = TRUE,
  risk.table.col = "strata",
  linetype = "strata",
  palette = c("#0072B5FF", "#BC3C29FF"),
  title = "TCGA-Test",
  legend.title = "Risk",
  legend.labs = c("Low", "High"),
  xlab = "Time (Days)",
  ylab = "Survival probability",
  font.title = 14,
  font.legend = 12,
  font.x = 12,
  font.y = 12,

  font.tickslab = 12,
  risk.table.height = 0.25
)

km_plot_test$plot <- km_plot_test$plot +
  theme(plot.title = element_text(hjust = 0.5))

test_pval <- surv_pvalue(fit_test)$pval

pdf("05.riskScore_test_KM.pdf", width = 6,height = 6)
print(km_plot_test, newpage = FALSE)
dev.off()

png("05.riskScore_test_KM.png",width = 6, height = 6, units = 'in',   res = 600)
print(km_plot_test, newpage = FALSE)
dev.off()

system.time(save.image('05_riskScore.rda'))

library(pheatmap)
library(gridExtra)
library(grid)

inputFile <- "03.riskScore_train_data_riskScore.csv"
rt <- read.csv(inputFile, header=T, row.names=1, check.names=F)
rt <- rt[order(rt$riskScore),]

rt$OS.time <- rt$OS.time / 365
colnames(rt)[which(colnames(rt) == "OS.time")] <- "futime"
colnames(rt)[which(colnames(rt) == "OS")] <- "fustat"

riskClass <- rt$risk_group
lowLength <- length(riskClass[riskClass=="Low risk"])
highLength <- length(riskClass[riskClass=="High risk"])

pdf_file <- "06.riskScore_train_data_risk_score_plot.pdf"
pdf(file=pdf_file, width=6, height=5)
par(mar=c(4,4,3,2))

line <- rt$riskScore
plot(line, type="p", pch=20,
     xlab="Patients (increasing risk score)",
     ylab="Risk score",
     col=c(rep("#0072B5FF",lowLength),rep("#BC3C29FF",highLength)),
     main="Risk Score Distribution")
abline(h=train_optimal_cutoff, v=lowLength, lty=2)
legend("topleft", c("High risk", "Low risk"), bty="n",
       pch=19, col=c("#BC3C29FF","#0072B5FF"), cex=0.8)
dev.off()

png_file <- "06.riskScore_train_data_risk_score_plot.png"
png(file=png_file, width = 6, height = 6, units = 'in',   res = 600)
par(mar=c(4,4,3,2))
line <- rt$riskScore
plot(line, type="p", pch=20,
     xlab="Patients (increasing risk score)",
     ylab="Risk score",
     col=c(rep("#0072B5FF",lowLength),rep("#BC3C29FF",highLength)),
     main="Risk Score Distribution")
abline(h=train_optimal_cutoff, v=lowLength, lty=2)
legend("topleft", c("High risk", "Low risk"), bty="n",
       pch=19, col=c("#BC3C29FF","#0072B5FF"), cex=0.8)
dev.off()

pdf_file <- "06.riskScore_train_data_survival_status_plot.pdf"
pdf(file=pdf_file, width=6, height=5)
par(mar=c(4,4,3,2))

color <- as.vector(rt$fustat)
color[color==1] <- "#BC3C29FF"
color[color==0] <- "#0072B5FF"
plot(rt$futime, pch=19,
     xlab="Patients (increasing risk score)",
     ylab="Survival time (years)",
     col=color,
     main="Patient Survival Status")
legend("topleft", c("Dead", "Alive"), bty="n",
       pch=19, col=c("#BC3C29FF","#0072B5FF"), cex=0.8)
abline(v=lowLength, lty=2)
dev.off()

png_file <- "06.riskScore_train_data_survival_status_plot.png"
png(file=png_file, width = 6, height = 6, units = 'in',   res = 600)
par(mar=c(4,4,3,2))

color <- as.vector(rt$fustat)
color[color==1] <- "#BC3C29FF"
color[color==0] <- "#0072B5FF"
plot(rt$futime, pch=19,
     xlab="Patients (increasing risk score)",
     ylab="Survival time (years)",
     col=color,
     main="Patient Survival Status")
legend("topleft", c("Dead", "Alive"), bty="n",
       pch=19, col=c("#BC3C29FF","#0072B5FF"), cex=0.8)
abline(v=lowLength, lty=2)
dev.off()

gene_cols <- which(!colnames(rt) %in% c("futime", "fustat", "riskScore", "risk_group"))
rt1 <- rt[,gene_cols]
rt1 <- t(rt1)

annotation <- data.frame(type=rt$risk_group)
rownames(annotation) <- rownames(rt)
ann_colors <- list(
  type = c("Low risk" = "#0072B5FF", "High risk" = "#BC3C29FF")
)

map_train <- pheatmap(rt1,
                      annotation_col=annotation,
                      annotation_colors = ann_colors,
                      cluster_cols = FALSE,
                      fontsize_row=8,
                      show_colnames = FALSE,
                      fontsize_col=3,
                      scale = 'row',
                      color = colorRampPalette(c("#4575b4", "#f1f1f1", "#d73027"))(100),
                      main="Gene Expression Heatmap")

pdf_file <- "06.riskScore_train_data_gene_heatmap_plot.pdf"
pdf(file=pdf_file, width=8, height=3)
print(map_train)
dev.off()

png_file <- "06.riskScore_train_data_gene_heatmap_plot.png"
png(file=png_file, width=8, height=3, res=600,units = 'in')
print(map_train)
dev.off()

inputFile <- "03.riskScore_test_riskScore.csv"
rt_test <- read.csv(inputFile, header=T, row.names=1, check.names=F)
rt_test <- rt_test[order(rt_test$riskScore),]

rt_test$OS.time <- rt_test$OS.time / 365
colnames(rt_test)[which(colnames(rt_test) == "OS.time")] <- "futime"
colnames(rt_test)[which(colnames(rt_test) == "OS")] <- "fustat"

riskClass <- rt_test$risk_group
lowLength <- length(riskClass[riskClass=="Low risk"])
highLength <- length(riskClass[riskClass=="High risk"])

pdf_file <- "07.riskScore_test_risk_score_plot.pdf"
pdf(file=pdf_file, width=6, height=5)
par(mar=c(4,4,3,2))

line <- rt_test$riskScore
plot(line, type="p", pch=20,
     xlab="Patients (increasing risk score)",
     ylab="Risk score",
     col=c(rep("#0072B5FF",lowLength),rep("#BC3C29FF",highLength)),
     main="Risk Score Distribution")
abline(h=train_optimal_cutoff, v=lowLength, lty=2)
legend("topleft", c("High risk", "Low risk"), bty="n",
       pch=19, col=c("#BC3C29FF","#0072B5FF"), cex=0.8)
dev.off()

png_file <- "07.riskScore_test_risk_score_plot.png"
png(file=png_file, width = 6, height = 6, units = 'in',   res = 600)
par(mar=c(4,4,3,2))

line <- rt_test$riskScore
plot(line, type="p", pch=20,
     xlab="Patients (increasing risk score)",
     ylab="Risk score",
     col=c(rep("#0072B5FF",lowLength),rep("#BC3C29FF",highLength)),
     main="Risk Score Distribution")
abline(h=train_optimal_cutoff, v=lowLength, lty=2)
legend("topleft", c("High risk", "Low risk"), bty="n",
       pch=19, col=c("#BC3C29FF","#0072B5FF"), cex=0.8)
dev.off()

pdf_file <- "07.riskScore_test_survival_status_plot.pdf"
pdf(file=pdf_file, width=6, height=5)
par(mar=c(4,4,3,2))

color <- as.vector(rt_test$fustat)
color[color==1] <- "#BC3C29FF"
color[color==0] <- "#0072B5FF"
plot(rt_test$futime, pch=19,
     xlab="Patients (increasing risk score)",
     ylab="Survival time (years)",
     col=color,
     main="Patient Survival Status")
legend("topleft", c("Dead", "Alive"), bty="n",
       pch=19, col=c("#BC3C29FF","#0072B5FF"), cex=0.8)
abline(v=lowLength, lty=2)
dev.off()

png_file <- "07.riskScore_test_survival_status_plot.png"
png(file=png_file, width = 6, height = 6, units = 'in',   res = 600)
par(mar=c(4,4,3,2))

color <- as.vector(rt_test$fustat)
color[color==1] <- "#BC3C29FF"
color[color==0] <- "#0072B5FF"
plot(rt_test$futime, pch=19,
     xlab="Patients (increasing risk score)",
     ylab="Survival time (years)",
     col=color,
     main="Patient Survival Status")
legend("topleft", c("Dead", "Alive"), bty="n",
       pch=19, col=c("#BC3C29FF","#0072B5FF"), cex=0.8)
abline(v=lowLength, lty=2)
dev.off()

gene_cols <- which(!colnames(rt_test) %in% c("futime", "fustat", "riskScore", "risk_group"))
rt_test1 <- rt_test[,gene_cols]
rt_test1 <- t(rt_test1)

annotation <- data.frame(type=rt_test$risk_group)
rownames(annotation) <- rownames(rt_test)
ann_colors <- list(
  type = c("Low risk" = "#0072B5FF", "High risk" = "#BC3C29FF")
)

map_test <- pheatmap(rt_test1,
                     annotation_col=annotation,
                     annotation_colors = ann_colors,
                     cluster_cols = FALSE,
                     fontsize_row=10,
                     show_colnames = FALSE,
                     fontsize_col=3,
                     scale = 'row',
                     color = colorRampPalette(c("#4575b4", "white", "#d73027"))(100),
                     main="Gene Expression Heatmap",
                     border_color = NA,
                     cellwidth = NA,
                     cellheight = NA,
                     treeheight_row = 30,
                     gaps_col = NULL)

pdf_file <- "07.riskScore_test4_gene_heatmap_plot.pdf"
pdf(file=pdf_file, width=8, height=3)
print(map_test)
dev.off()

png_file <- "07.riskScore_test4_gene_heatmap_plot.png"
png(file=png_file, width = 8, height = 3, units = 'in',   res = 600)
print(map_test)
dev.off()
