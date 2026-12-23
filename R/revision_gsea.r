suppressPackageStartupMessages({library(DESeq2);library(fgsea)})
d <- file.path(root,"00_rawdata/TCGA-CESC")
g <- read.csv(file.path(root,"04_riskScore1/03.riskScore_train_data_riskScore.csv"),row.names=1)
w <- read.csv(file.path(root,"04_riskScore1/03.riskScore_test_riskScore.csv"),row.names=1)
stopifnot(nrow(g)==170,nrow(w)==113,!any(rownames(g)%in%rownames(w)))
readmat <- function(type) as.matrix(read.csv(file.path(d,paste0("01_TCGA_CESC_",type,".csv")),row.names=1,check.names=FALSE))
counts <- readmat("count")[,rownames(g)]
counts <- counts[rowMeans(counts)>1,]
groups <- data.frame(risk=factor(ifelse(g$riskScore > -7.39560973925627,"high","low"),levels=c("low","high")),row.names=rownames(g))
dds <- DESeqDataSetFromMatrix(counts,groups,design=~risk)
dds <- DESeq(dds,quiet=TRUE)
res <- as.data.frame(results(dds,contrast=c("risk","high","low")))
ranked <- setNames(res$log2FoldChange,rownames(res))
gmt <- fgsea::gmtPathways(file.path(root,"06_GSEArisk/c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt"))
run_set <- function(scores,id) {
 scores <- scores[is.finite(scores)]
 scores <- scores[order(-scores,names(scores))]
 stopifnot(!anyDuplicated(names(scores)))
 saveRDS(scores,file.path(out,paste0(id,"_ranks.rds")))
 set.seed(1446)
 tab <- as.data.frame(suppressMessages(fgsea::fgseaMultilevel(gmt,scores,minSize=10,maxSize=500,eps=1e-10,nproc=1,nPermSimple=100000)))
 tab <- tab[order(tab$padj,-abs(tab$NES)),]
 tab$leadingEdge <- vapply(tab$leadingEdge,paste,collapse="/",FUN.VALUE=character(1))
 write.csv(tab,file.path(out,paste0(id,".csv")),row.names=FALSE)
 sig <- subset(tab,padj<.05 & abs(NES)>1)
 print(c(id,nrow(tab),sum(sig$NES>0),sum(sig$NES<0)))
 print(sum(is.na(tab$padj)))
}
run_set(ranked,"Risk")
X <- readmat("fpkm_log")[,c(rownames(g),rownames(w))]
for (gene in c("SIAH2","CDO1","CIRBP","UBA52")) {
 rho <- as.vector(cor(t(X),X[gene,],method="spearman"))
 names(rho) <- rownames(X)
 run_set(rho[names(rho)!=gene],gene)
}
