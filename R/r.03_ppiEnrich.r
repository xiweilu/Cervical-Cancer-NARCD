rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "03_ppiEnrich")
if(!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

if (T){
  library("clusterProfiler")
  library("org.Hs.eg.db")
  library("enrichplot")
  library("ggplot2")
}

p.Filter=0.05

colorSel="p.adjust"
if(p.Filter>0.05){colorSel="p.adjust"}

rt <- read.csv('../02_venn/02.venn_interGenes.csv',header = F)

genes=unique(as.vector(rt$V1))
entrezIDs=mget(genes, org.Hs.egSYMBOL2EG, ifnotfound=NA)
entrezIDs=as.character(entrezIDs)
rt=data.frame(genes, entrezID=entrezIDs)
gene=entrezIDs[entrezIDs!="NA"]

options(timeout = 99999999999)
kk <- enrichKEGG(gene=gene, organism="hsa", pvalueCutoff=1, qvalueCutoff=1)
KEGG=as.data.frame(kk)
KEGG$geneID=as.character(sapply(KEGG$geneID,function(x)paste(rt$genes[match(strsplit(x,"/")[[1]],as.character(rt$entrezID))],collapse="/")))
KEGG=KEGG[KEGG$p.adjust < p.Filter,]
KEGG <- KEGG[order(KEGG$Count, decreasing = TRUE), ]
cat('KEGG富集到 ', length(unique(KEGG$Description)), ' 条通路')

write.csv(KEGG, file="01.ppiEnrich_KEGG.csv")

showNum=15
if(nrow(KEGG)<showNum){
  showNum=nrow(KEGG)
}
kk2 <- kk
kk2@result <- as.data.frame(KEGG)

pdf(file="01.ppiEnrich_bubbleKEGG.pdf", width = 8, height = 5)
dotplot(kk2, showCategory=showNum, orderBy="Count", label_format=50, color=colorSel)
dev.off()

png(file="01.ppiEnrich_bubbleKEGG.png", width = 8, height = 5, units='in',res = 600)
dotplot(kk2, showCategory=showNum, orderBy="Count", label_format=50, color=colorSel)
dev.off()
system.time(save.image('01.KEGG.rda'))

rm(list = ls());gc()

p.Filter=0.05
colorSel="p.adjust"
if(p.Filter>0.05){colorSel="p.adjust"}

rt <- read.csv('../02_venn/02.venn_interGenes.csv',header = F)

genes=unique(as.vector(rt[,1]))
entrezIDs=mget(genes, org.Hs.egSYMBOL2EG, ifnotfound=NA)
entrezIDs=as.character(entrezIDs)
gene=entrezIDs[entrezIDs!="NA"]
gene <- as.character(gene)

invalid_genes <- gene[!grepl("^\\d+$", gene)]
if(length(invalid_genes) > 0) {
  cat("发现无效基因ID:", paste(invalid_genes, collapse = ", "), "\n")

  gene <- gene[grepl("^\\d+$", gene)]
}

valid_genes <- keys(org.Hs.eg.db, keytype = "ENTREZID")
gene <- gene[gene %in% valid_genes]

kk=enrichGO(gene=gene, OrgDb=org.Hs.eg.db, pvalueCutoff=1, qvalueCutoff=1, ont="all", readable=T)
GO=as.data.frame(kk)
GO=GO[GO$p.adjust < p.Filter,]
GO <- GO[order(GO$Count, decreasing = TRUE), ]
cat('GO富集到 ', length(unique(GO$Description)), ' 条通路')

table(GO$ONTOLOGY)

write.csv(GO, file="02.ppiEnrich_GO.csv")

showNum=5
if(nrow(GO)<30){showNum=nrow(GO)}
kk2 <- kk
kk2@result <- as.data.frame(GO)

pdf(file="02.ppiEnrich_bubbleGO.pdf", width=8, height=5)
bub=dotplot(kk2, showCategory=showNum, orderBy="Count", label_format=60, split="ONTOLOGY", color=colorSel) + facet_grid(ONTOLOGY~., scale='free')
print(bub)
dev.off()

png(file="02.ppiEnrich_bubbleGO.png", width=8, height=5, units='in',res = 600)
bub=dotplot(kk2, showCategory=showNum, orderBy="Count", label_format=60, split="ONTOLOGY", color=colorSel) + facet_grid(ONTOLOGY~., scale='free')
print(bub)
dev.off()
system.time(save.image('02.ppiEnrich_GO.rda'))
