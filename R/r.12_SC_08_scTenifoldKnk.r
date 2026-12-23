rm(list = ls()); gc()

ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "12_SC/08_scTenifoldKnk")
if (!dir.exists(output)) {dir.create(output, recursive = TRUE)}
setwd(output)

if(T){
  library(dplyr)
  library(Seurat)
  library(scTenifoldKnk)
  library(ggplot2)
  library(ggrepel)
  library(qs)
}

scRNA_harmony <- qread('../03_annotation/scRNA_anno.qs')

table(Idents(scRNA_harmony))

scRNA_harmony <- subset(scRNA_harmony, subset =
                          group == 'CC' &
                          cell_type == 'Fibroblasts')

countMatrix1 <- GetAssayData(
  scRNA_harmony,
  layer = "counts"
)

cat("总基因数:", nrow(countMatrix1), "\n")
cat("细胞数:", ncol(countMatrix1), "\n")

ko_gene1 <- "UBA52"
if(!ko_gene1 %in% rownames(countMatrix1)){
  stop("敲除基因不在表达矩阵中")
}
cat("UBA52在表达矩阵中:", ko_gene1 %in% rownames(countMatrix1), "\n")

result <- scTenifoldNet.lite::scTenifoldKnk(
  countMatrix1,
  gKO = 'UBA52',
  qc = FALSE,
  nCores = 8,
  fast = TRUE
)

saveRDS(result, file = "scTenifoldKnk_UBA52_Fibroblasts.rds")
system.time(save.image('scTenifoldKnk.rda'))

genes <- result$diffRegulation
genes0.05 <- genes[genes$p.value<0.05 & abs(genes$Z) > 1,]
cat('p.value<0.05基因有',length(unique(genes0.05$gene)),'个')

genes0.05adj <- genes[genes$p.adj<0.05 & abs(genes$Z) > 1,]
cat('p.adj<0.05基因有',length(unique(genes0.05adj$gene)),'个')

write.csv(data.frame(Gene = genes0.05$gene), '01_genes0.05_UBA52.csv', row.names = F, quote = F)
write.csv(data.frame(Gene = genes0.05adj$gene), '01_genes0.05adj_UBA52.csv', row.names = F, quote = F)

rm(list = ls());gc()
result <- readRDS("scTenifoldKnk_UBA52_Fibroblasts.rds")
genes <- result$diffRegulation
top_genes <- head(result$diffRegulation[order(-result$diffRegulation$FC), ], 21)[-1,]
top_genes <- top_genes[order(top_genes$FC,decreasing = T),]

p1 <- ggplot(top_genes, aes(x=FC, y=reorder(gene, FC))) +
  geom_segment(aes(x=0, xend=FC, y=reorder(gene, FC), yend=reorder(gene, FC)),
               color="grey", linewidth=1.5) +
  geom_point(aes(color=FC), size=3.5) +
  scale_colour_gradient(low="#5050FFFF", high="#BB0021FF") +
  labs(x="Fold Change (FC)", y="", title="Top 20 Differentially Regulated Genes") +
  theme_bw() +
  theme(
    axis.text.x = element_text(color="black", size=10),
    axis.text.y = element_text(color="black", size=10)
  )
pdf('01_scTenifoldKnk_UBA52__barplot.pdf',width = 6,height = 4,family = 'Times')
print(p1)
dev.off()
png('01_scTenifoldKnk_UBA52__barplot.png',width = 6,height = 4,units = 'in',res = 600,family = 'Times')
print(p1)
dev.off()

df <- result$diffRegulation
df$log_padj <- -log10(df$p.adj)
label_genes <- df[1:5,]

p2 <- ggplot(df, aes(x=Z, y=log_padj)) +
  geom_point(alpha=0.1) +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", color="red") +
  geom_vline(xintercept=c(2), linetype="dashed", color="blue") +
  geom_text_repel(data=label_genes, aes(label=gene),
                  size=3, max.overlaps=50) +
  labs(title="Z vs -log10(p.adj)",
       x="Z-score", y="-log10(p.adj)") +
  theme_classic()

pdf('01_scTenifoldKnk_UBA52__volcano.pdf',width = 6,height = 8,family = 'Times')
print(p2)
dev.off()
png('01_scTenifoldKnk_UBA52__volcano.png',width = 6,height = 8,units = 'in',res = 600,family = 'Times')
print(p2)
dev.off()

rm(list = ls());gc()

if (T){
  library("clusterProfiler")
  library("org.Hs.eg.db")
  library("enrichplot")
  library("ggplot2")
}
p.Filter=0.05

colorSel="p.adjust"
if(p.Filter>0.05){
  colorSel="p.adjust"
}

rt <- read.csv('./01_genes0.05adj_UBA52.csv',header = T)

genes=unique(as.vector(rt$Gene))
entrezIDs=mget(genes, org.Hs.egSYMBOL2EG, ifnotfound=NA)
entrezIDs=as.character(entrezIDs)
rt=data.frame(genes, entrezID=entrezIDs)
gene=entrezIDs[entrezIDs!="NA"]

options(timeout = 9999999999)
kk <- enrichKEGG(gene=gene, organism="hsa", pvalueCutoff = 1, qvalueCutoff=1)
KEGG=as.data.frame(kk)
KEGG$geneID=as.character(sapply(KEGG$geneID,function(x)paste(rt$genes[match(strsplit(x,"/")[[1]],as.character(rt$entrezID))],collapse="/")))
KEGG=KEGG[KEGG$p.adjust < p.Filter,]
KEGG <- KEGG[order(KEGG$Count, decreasing = TRUE), ]
cat('KEGG富集到 ',length(unique(KEGG$Description)),' 条通路')

write.csv(KEGG, file="02_ppiEnrich_KEGG.csv")

showNum=15
if(nrow(KEGG)<showNum){
  showNum=nrow(KEGG)
}
kk2 <- kk
kk2@result <- as.data.frame(KEGG)

pdf(file="02_ppiEnrich_bubbleKEGG.pdf", width = 8, height = 5)
dotplot(kk2, showCategory=showNum, orderBy="Count", label_format=50, color=colorSel)
dev.off()

png(file="02_ppiEnrich_bubbleKEGG.png", width = 8, height = 5, units='in',res = 600)
dotplot(kk2, showCategory=showNum, orderBy="Count", label_format=50, color=colorSel)
dev.off()
save.image('02_ppiEnrich_KEGG.rda')

rm(list = ls());gc()

p.Filter <- 0.05
colorSel="p.adjust"
if(p.Filter>0.05){
  colorSel="p.adjust"
}

rt <- read.csv('./01_genes0.05adj_UBA52.csv',header = T)

genes=unique(as.vector(rt$Gene))
entrezIDs=mget(genes, org.Hs.egSYMBOL2EG, ifnotfound=NA)
entrezIDs=as.character(entrezIDs)
rt=data.frame(genes, entrezID=entrezIDs)
gene=entrezIDs[entrezIDs!="NA"]

options(timeout = 999999)
kk=enrichGO(gene=gene, OrgDb=org.Hs.eg.db, pvalueCutoff = 1, qvalueCutoff=1, ont="all", readable=T)
GO=as.data.frame(kk)
GO=GO[GO$p.adjust < p.Filter,]
GO <- GO[order(GO$Count, decreasing = TRUE), ]
cat("GO富集到了 ",length(unique(GO$Description)),' 条通路')

table(GO$ONTOLOGY)

write.csv(GO, file="03_ppiEnrich_GO.csv")

showNum=5
if(nrow(GO)<30){
  showNum=nrow(GO)
}

kk2 <- kk
kk2@result <- as.data.frame(GO)

pdf(file="03_ppiEnrich_bubbleGO.pdf", width=8, height=5)
bub=dotplot(kk2, showCategory=showNum, orderBy="Count", label_format=60, split="ONTOLOGY", color=colorSel) + facet_grid(ONTOLOGY~., scale='free')
print(bub)
dev.off()

png(file="03_ppiEnrich_bubbleGO.png", width=8, height=5, units='in',res = 600)
bub=dotplot(kk2, showCategory=showNum, orderBy="Count", label_format=60, split="ONTOLOGY", color=colorSel) + facet_grid(ONTOLOGY~., scale='free')
print(bub)
dev.off()
save.image('03_ppiEnrich_GO.rda')
