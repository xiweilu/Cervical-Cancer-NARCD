suppressPackageStartupMessages(library(oncoPredict))
set.seed(12345)
x <- as.matrix(read.csv(file.path(root,"00_rawdata/TCGA-CESC/01_TCGA_CESC_fpkm_log.csv"),check.names=FALSE,row.names=1))
g <- read.csv(file.path(root,"04_riskScore1/03.riskScore_train_data_riskScore.csv"),row.names=1)
x <- x[,colnames(x) %in% rownames(g)]
stopifnot(ncol(x)==170)
base <- file.path(root,"10_drugSensitivity/DataFiles/DataFiles")
e <- readRDS(file.path(base,"Training Data/GDSC2_Expr (RMA Normalized and Log Transformed).rds"))
y <- readRDS(file.path(base,"Training Data/GDSC2_Res.rds"))
file.copy(file.path(base,"GLDS/GDSCv2/Cell_Lines_Details.xlsx"),file.path(out,"cells.xlsx"),overwrite=TRUE)
meta <- readxl::read_excel(file.path(out,"cells.xlsx"),sheet="COSMIC tissue classification")
ids <- intersect(intersect(colnames(e),paste0("COSMIC_",meta$COSMIC_ID[meta$Site=="cervix"])),rownames(y))
stopifnot(length(ids)==13)
y <- y[ids,,drop=FALSE];y <- y[,colSums(!is.na(y))==nrow(y),drop=FALSE]
print(dim(y));print(range(colSums(!is.na(y))))

hom <- oncoPredict:::homogenizeData(x,e[,ids,drop=FALSE],batchCorrect="eb",selection=1,printOutput=FALSE)
sel <- oncoPredict:::doVariableSelection(cbind(hom$test,hom$train),.2)
train <- t(hom$train[sel,ids])
test <- t(hom$test[sel,colnames(x)])
stopifnot(identical(rownames(train),rownames(y)),all(is.finite(train)),all(is.finite(test)))
# Standardize across cell lines. The dual form avoids building a gene-by-gene matrix.
ok <- apply(train,2,sd)>0
train <- scale(train[,ok])
test <- scale(test[,ok],center=attr(train,"scaled:center"),scale=attr(train,"scaled:scale"))
K <- tcrossprod(train)/ncol(train)
Knew <- tcrossprod(test,train)/ncol(train)
yc <- scale(y,center=TRUE,scale=FALSE)
grid <- 10^seq(-3,3,by=.25)
loo <- function(lambda){
 inv <- solve(K+diag(lambda,nrow(K)))
 H <- K%*%inv+1/nrow(K)
 colMeans(((y-H%*%y)/(1-diag(H)))^2)
}
cv <- sapply(grid,loo)
best <- apply(cv,1,which.min)
pred <- vapply(seq_len(ncol(y)),function(i){
 c(Knew%*%solve(K+diag(grid[best[i]],nrow(K)),yc[,i]))+mean(y[,i])
},numeric(nrow(test)))
dimnames(pred) <- list(rownames(test),colnames(y))
write.csv(pred,file.path(out,"ridge_predictions.csv"))
info <- data.frame(feature=colnames(y),lambda=grid[best],LOO_MSE=apply(cv,1,min),null_MSE=colMeans((yc*13/12)^2))
write.csv(info,file.path(out,"ridge_info.csv"),row.names=FALSE)
print(dim(pred));print(sum(info$LOO_MSE<info$null_MSE))
