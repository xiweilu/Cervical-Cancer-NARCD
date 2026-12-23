stopifnot(packageVersion("glmnet")=="4.1-8")
suppressPackageStartupMessages({library(survival);library(glmnet)})
path <- file.path(root,"04_riskScore1")
g <- read.csv(file.path(path,"03.riskScore_train_data_riskScore.csv"),row.names=1,check.names=FALSE)
test <- read.csv(file.path(path,"03.riskScore_test_riskScore.csv"),row.names=1,check.names=FALSE)
stopifnot(length(intersect(substr(rownames(g),1,12),substr(rownames(test),1,12)))==0)
genes <- read.csv(file.path(root,"02_venn/02.venn_interGenes.csv"),header=FALSE)[,1]
x <- t(as.matrix(read.csv(file.path(path,"00.riskScore_train_exp.csv"),row.names=1,check.names=FALSE)[genes,rownames(g)]))
univ <- do.call(rbind,lapply(genes,function(k){
 m <- coxph(Surv(OS.time,OS)~x[,k],data=g)
 data.frame(gene=k,HR=exp(coef(m)),p=summary(m)$coefficients[5],PH=cox.zph(m)$table[1,3])
}))
univ$BH <- p.adjust(univ$p,"BH")
write.csv(univ,file.path(out,"cox.csv"),row.names=FALSE)
keep <- subset(univ,p<.05 & HR!=1 & PH>.05)$gene
set.seed(1446)
fit <- cv.glmnet(x[,keep],Surv(g$OS.time,g$OS),family="cox",nfolds=10,maxit=1000000)
print(fit$lambda.min)
beta <- as.matrix(coef(fit,s=fit$lambda.min))
print(beta,digits=12)
ref <- read.csv(file.path(path,"03.riskScore_Lasso_gene_coef.csv"),row.names=1)
print(max(abs(beta[,1]-ref[rownames(beta),1])))
stopifnot(max(abs(beta[,1]-ref[rownames(beta),1]))<1e-10)
for(t in list(g,test)){
  hi <- t$riskScore > -7.39560973925627
  m <- coxph(Surv(OS.time,OS)~hi,data=t)
  print(exp(c(coef(m),confint(m))))
  print(survdiff(Surv(OS.time,OS)~hi,data=t))
}
# Standardized cumulative log-rank scores with the 30% minimum group size.
s <- g[order(g$riskScore),]
times <- sort(unique(s$OS.time))
cum <- cumsum(vapply(times,function(t) sum(s$OS.time==t & s$OS==1)/sum(s$OS.time>=t),numeric(1)))
scores <- s$OS-cum[match(s$OS.time,times)]
n <- nrow(s)
k <- ceiling(.3*n):floor(.7*n)
stat <- abs(cumsum(scores-mean(scores))[k])/sqrt(k*(n-k)*sum((scores-mean(scores))^2)/(n*(n-1)))
threshold <- s$riskScore[k[which.max(stat)]]
print(threshold,digits=16)
stopifnot(abs(threshold+7.39560973925627)<1e-10)
library(limma)
check_geo <- function(id,positive,counts){
 path <- file.path(root,"00_rawdata",id)
 x <- read.csv(file.path(path,paste0(id,"_exp.csv")),row.names=1,check.names=FALSE)
 m <- read.csv(file.path(path,paste0(id,"_group.csv")))
 stopifnot(setequal(m$sample,colnames(x)),!anyDuplicated(m$sample))
 high <- m$group[match(colnames(x),m$sample)]==positive
 design <- model.matrix(~high)
 fit <- eBayes(lmFit(x,design))
 z <- topTable(fit,coef=2,number=Inf)
 hit <- subset(z,abs(logFC)>.5 & P.Value<.05)
 print(c(id,nrow(hit),sum(hit$logFC>0),sum(hit$logFC<0)))
 stopifnot(all(c(sum(hit$logFC>0),sum(hit$logFC<0))==counts))
 genes <- c("SIAH2","CDO1","CIRBP","UBA52")
 tab <- do.call(rbind,lapply(genes,function(k){
   a <- as.numeric(x[k,high]); b <- as.numeric(x[k,!high])
   data.frame(cohort=id,gene=k,contrast_group=positive,median=median(a),reference_median=median(b),logFC=z[k,"logFC"],limma_P=z[k,"P.Value"],limma_BH=z[k,"adj.P.Val"],Wilcoxon_P=wilcox.test(a,b,exact=TRUE)$p.value)
 }))
 tab$Wilcoxon_BH4 <- p.adjust(tab$Wilcoxon_P,"BH")
 print(tab)
 write.csv(tab,file.path(out,paste0(id,".csv")),row.names=FALSE)
 rownames(hit)
}
tumor <- check_geo("GSE9750","CC",c(1112,3609))
response <- check_geo("GSE56363","NCR",c(1601,1768))
candidates <- read.csv(file.path(root,"02_venn/02.venn_interGenes.csv"),header=FALSE)[,1]
stopifnot(length(candidates)==32,all(candidates%in%intersect(tumor,response)))
