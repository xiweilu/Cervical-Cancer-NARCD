rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, '02_venn')
if (!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

if(T){
  library(ggvenn)
  library(ggplot2)
  library(readxl)
  library(openxlsx)
}

gene_list1 <- read.csv("../01_DEGs(radiotherapy)/03.DEGs_Genes.csv",
                       header = F, stringsAsFactors = FALSE)

gene_list2 <- read.csv("../01_DEGs(tumorVScontrol)/03.DEGs_Genes.csv",
                       header = F, stringsAsFactors = FALSE)

gene_list3 <- read.xlsx('../00_rawdata/Gene/NARCDs.xlsx')

gene_lists <- list('NARCDs' = gene_list3$Gene,
                   'DEGs CC vs Control' = gene_list2$V1,
                   'DEGs NCR vs CR' = gene_list1$V1
)

venn_plot <- ggvenn(gene_lists,
                    fill_color = c('#2CA02C','#D62728',"#1F77B4", "#FF7F0E"),
                    set_name_size = 6,
                    text_size = 6,
                    digits = 2,
                    show_percentage = F)
pdf('01.venn.pdf',width = 6, height = 6,family = 'Times')
print(venn_plot)
dev.off()

png('01.venn.png',width = 6, height = 6,family = 'Times',units = 'in',res = 600)
print(venn_plot)
dev.off()

intersection_genes <- Reduce(intersect, list(gene_list1$V1, gene_list2$V1,
                                             gene_list3$Gene))

interGenes <- as.data.frame(intersection_genes)
write.table(interGenes, file = "02.venn_interGenes.csv", row.names = FALSE,col.names = F,sep = ',',quote = F)
