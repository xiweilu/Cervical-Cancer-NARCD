rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "12_SC/05_scMetabolism")
if(!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

if (T){
  library(scMetabolism)
  library(tidyverse)
  library(rsvd)
  library(Seurat)
  library(pheatmap)
  library(ComplexHeatmap)
  library(ggsci)
  library(dplyr)

  library(qs)
}

scRNA.car <- qread('../03_annotation/scRNA_anno.qs')
scRNA.car <- subset(scRNA.car, subset = group == 'CC')

scRNA.car[["RNA"]] <- as(scRNA.car[["RNA"]], "Assay")
countexp.Seurat <- sc.metabolism.Seurat(obj = scRNA.car,
                                        method = "AUCell",
                                        imputation = F,
                                        ncores = 2,
                                        metabolism.type = "KEGG")
signatures_KEGG_metab <- system.file("data", "KEGG_metabolism_nc.gmt",
                                     package = "scMetabolism")
signatures_KEGG_metab
system.time(save.image('signatures_KEGG_metab.rda'))

score <- countexp.Seurat@assays$METABOLISM$score
colnames(score) <- gsub("^X", "", colnames(score))
score[1:4,1:4]

score_change <- score %>%
  select_all(~str_replace_all(., "\\.", "-"))

identical(colnames(score_change) , rownames(countexp.Seurat@meta.data))

countexp.Seurat@meta.data <- cbind(countexp.Seurat@meta.data,t(score_change) )

df <- countexp.Seurat@meta.data
write.csv(df,"01.pathwayscore.csv",row.names = F,quote = F)

avg_df = aggregate(df[,11:ncol(df)],
                   list(df$cell_type),
                   mean)
avg_df <- as.data.frame(avg_df)
avg_df <- avg_df %>%
  dplyr::select(1:21) %>%
  column_to_rownames("Group.1")
avg_df[1:4,1:4]
exp <- apply(avg_df, 2, scale)
rownames(exp) <- rownames(avg_df)

pdf("02.scMetabolism.pdf",width = 10,height = 8,onefile=FALSE,family = 'Times')
h_state <- Heatmap(t(exp),
                   column_title = "Metabolic pathway activity",
                   col = colorRampPalette(c('#1A5592','white',"#B83D3D"))(101),
                   name= "scaled value",
                   show_row_names = TRUE,
                   show_column_names = TRUE
)
draw(h_state,
     heatmap_legend_side = "left",
     padding = unit(c(1, 2, 1, 4), "cm"))
dev.off()

png("02.scMetabolism.png",width = 10,height = 8,units = "in",res = 600,family = 'Times')
h_state <- Heatmap(t(exp),
                   column_title = "Metabolic pathway activity",
                   col = colorRampPalette(c('#1A5592','white',"#B83D3D"))(101),
                   name= "scaled value",
                   show_row_names = TRUE,
                   show_column_names = TRUE)
draw(h_state,
     heatmap_legend_side = "left",
     padding = unit(c(1, 2, 1, 4), "cm"))
dev.off()
