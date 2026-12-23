get <- function(path) read.csv(file.path(root,path),row.names=1,check.names=FALSE)
g <- get("04_riskScore1/03.riskScore_train_data_riskScore.csv")
h <- g$riskScore > -7.39560973925627
stopifnot(sum(h)==52,sum(!h)==118)
compare <- function(x) {
 stopifnot(all(rownames(g)%in%rownames(x)),!anyDuplicated(colnames(x)))
 x <- as.matrix(x[rownames(g),,drop=FALSE])
 stopifnot(all(is.finite(x)))
 p <- apply(x,2,function(y) wilcox.test(y[h],y[!h],exact=FALSE)$p.value)
 tab <- data.frame(feature=colnames(x),high=apply(x[h,],2,median),low=apply(x[!h,],2,median),p=p,BH=p.adjust(p,"BH"))
 tab[order(tab$BH,tab$p),]
}
scores <- t(as.matrix(get("07_xcell/00.XCELL_score.csv")))[rownames(g),]
xt <- compare(scores)
write.csv(xt,file.path(out,"cell_tests.csv"),row.names=FALSE)
u <- scores[,xt$feature[xt$BH<.05]]
print(head(xt))
cor_table <- function(u,v=NULL){
 pairs <- if(is.null(v)) t(combn(colnames(u),2)) else as.matrix(expand.grid(colnames(u),colnames(v),stringsAsFactors=FALSE))
 if(is.null(v)) v <- u
 results <- do.call(rbind,lapply(seq_len(nrow(pairs)),function(i){
  x <- pairs[i,1];y <- pairs[i,2]
  z <- cor.test(u[,x],v[,y],method="spearman",exact=FALSE)
  data.frame(a=x,b=y,rho=unname(z$estimate),p=z$p.value)
 }))
 results$BH <- p.adjust(results$p,"BH")
 results
}
pairs <- cor_table(u)
cross <- cor_table(u,g[,c("SIAH2","CDO1","CIRBP","UBA52")])
print(pairs);print(subset(cross,BH<.05 & abs(rho)>.3))
write.csv(pairs,file.path(out,"cell_pairs.csv"),row.names=FALSE)
write.csv(cross,file.path(out,"cell_gene.csv"),row.names=FALSE)
# Descriptive summaries at the tissue-sample level, without assuming independent donors.
sc <- read.csv(file.path(out,"sample_summary.csv"))
print(subset(sc,type=="Fibroblasts"))
pred <- read.csv(file.path(out,"ridge_predictions.csv"),check.names=FALSE,row.names=1)
stopifnot(nrow(pred)==170L)
ok <- vapply(pred,function(x) all(is.finite(x)) && sd(x)>0,logical(1))
print(dim(pred));print(sum(ok))
drug <- compare(pred[,ok])
info <- read.csv(file.path(out,"ridge_info.csv"))
stopifnot(nrow(drug)==177,identical(sort(info$feature),sort(drug$feature)))
drug <- cbind(drug,info[match(drug$feature,info$feature),-1])
write.csv(drug,file.path(out,"drug_tests.csv"),row.names=FALSE)
print(head(drug,8));print(sum(drug$BH<.05))
