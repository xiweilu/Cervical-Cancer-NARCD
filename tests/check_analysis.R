# Rscript --vanilla tests/check_analysis.R [WORK_DIR]
files <- c("run.R", list.files("R", pattern="[.]r$", full.names=TRUE))
for (path in files) invisible(parse(path, encoding="UTF-8"))
cat("Parsed",length(files),"R files.\n")
args <- commandArgs(trailingOnly=TRUE)
if (!length(args)) quit(status=0)
setwd(args[1])
library(survival)
risk <- function(stem, sizes, expected) {
  path <- paste0("04_riskScore1/03.riskScore_",stem,"_riskScore.csv")
  tab <- read.csv(path, row.names=1)
  tab$high <- tab$riskScore > -7.39560973925627
  stopifnot(sum(tab$high)==sizes[1],sum(!tab$high)==sizes[2])
  fit <- survdiff(Surv(OS.time, OS) ~ high, data=tab)
  p <- pchisq(fit$chisq, df=1, lower.tail=FALSE)
  stopifnot(abs(p-expected)<1e-7)
  cat(stem, "log-rank P =", p, "\n")
  tab
}
train <- risk("train_data",c(52,118),0.00068190463)
test <- risk("test",c(48,65),0.01208092581)
stopifnot(!any(rownames(train) %in% rownames(test)))
check <- function(path, n) {
 if (file.exists(path)) {
  rows <- nrow(read.csv(path))
  cat(path,rows,"rows\n")
  stopifnot(rows==n)
 }
}
check("12_SC/08_scTenifoldKnk/01_genes0.05adj_UBA52.csv",215)
check("10_drugSensitivity/01.drugSensitivity_DEdrug.csv",61)
check("07_xcell/02.wilcox_sig.csv",4)
