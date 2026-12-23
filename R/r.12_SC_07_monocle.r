rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "12_SC/07_monocle")
if(!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

if (T) {
  library(tidyverse)
  library(dplyr)
  library(Seurat)
  library(ggplot2)
  library(ggrepel)
  library(gridExtra)
  library(ggplot2)
  library(lattice)
  library(RColorBrewer)
  library(paletteer)
  library(patchwork)
  library(monocle)
  library(clustree)
  library(qs)
}

if (T) {
  sce.all <- qread("../03_annotation/scRNA_anno.qs")
  print(Idents(sce.all)[1:5])



  types <- as.character(unique(sce.all$cell_type))
  types
  my_color <- paletteer_d("ggthemes::Green_Orange_Teal")[1:length(types)]
  names(my_color) <- sort(types)
}

print(types)
kc = 'Fibroblasts'

if (T) {
  sce.key = subset(sce.all, idents = kc)
  p0 <- DimPlot(sce.key, reduction = 'umap',
                group.by = "cell_type", cols = my_color,
                seed = 123,
                label = TRUE, label.box = T, label.size = 4.5, label.color = "white",
                pt.size = 0.9, alpha = 1) +
    labs(title = "")+
    xlab("UMAP 1")+
    ylab("UMAP 2")+
    NoLegend()
  print(p0)
  png(file.path(output, "01_keycell_UMAP.png"), width = 4, height = 4,
      family='Times', units='in', res=600)
  set.seed(123)
  print(p0)
  dev.off()
  pdf(file.path(output, "01_keycell_UMAP.pdf"), width = 4, height = 4, family='Times')
  set.seed(123)
  print(p0)
  dev.off()
  print(head(sce.key@meta.data)); print(colnames(sce.key@meta.data))
}

if (T) {
  sce_sc <- CreateSeuratObject(counts = sce.key@assays$RNA$counts,
                               meta.data = sce.key@meta.data[c(1:6,10)])
  sce_sc <- NormalizeData(sce_sc,normalization.method = "LogNormalize",
                          scale.factor = 1e4)
  GetAssay(sce_sc, assay = "RNA")
  sce_sc <- FindVariableFeatures(sce_sc,
                                 selection.method = "vst",nfeatures = 2000)
  sce_sc <- ScaleData(sce_sc)
  sce_sc <- RunPCA(object = sce_sc, pc.genes = VariableFeatures(sce_sc))
  library(harmony)
  sce_sc <- RunHarmony(sce_sc, "orig.ident")
  sce_sc@reductions$harmony
  saveRDS(sce_sc, file.path(output, "00_sce_sc_v1.rds"))


  p1 <- ElbowPlot(sce_sc, reduction = "harmony", ndims = 30)
  print(p1)
  png(file.path(output, "02_keycell_ElbowPlot.png"), width = 6.5, height = 4.5,
      family='Times', units='in', res=600)
  print(p1)
  dev.off()
  pdf(file.path(output, "02_keycell_ElbowPlot.pdf"), width = 6.5, height = 4.5, family='Times')
  print(p1)
  dev.off()
}

pc.num <- 1:20

if (T) {
  sce_sc <- FindNeighbors(sce_sc, dims = pc.num)
  for (res in c(0.01, 0.05, 0.1, 0.2 ,0.4, 0.6, 0.8, 1)) {
    sce_sc = FindClusters(sce_sc,
                          resolution = res, algorithm = 1)
  }
  p2 <- clustree(sce_sc@meta.data, prefix = "RNA_snn_res.")
  print(p2)
  png(file.path(output, "03_keycell_RNA_snn_res.png"), width = 8, height = 10,
      family='Times', units='in', res=600)
  print(p2)
  dev.off()
  pdf(file.path(output, "03_keycell_RNA_snn_res.pdf"), width = 8, height = 10, family='Times')
  print(p2)
  dev.off()
}

sce_sc$seurat_clusters <- sce_sc$RNA_snn_res.0.1

if (T) {


  Idents(sce_sc) = "seurat_clusters"
  sce_sc <- RunUMAP(sce_sc, dims = pc.num,
                    reduction = "harmony",
                    reduction.name = 'umap.sub')
  nn0 <- unique(sce_sc$seurat_clusters)
  p3 <- DimPlot(sce_sc, reduction = 'umap.sub',
                group.by = "seurat_clusters", alpha = 1,
                seed = 123,
                pt.size = 0.1,
                label = T, label.box = T,
                label.size = 4, label.color = "white",
                repel = T) +
    labs(title = kc)+
    xlab("UMAP 1")+
    ylab("UMAP 2")+
    scale_color_manual(values = c(paletteer_d("ggsci::nrc_npg")[1:length(nn0)]))+
    scale_fill_manual(values = c(paletteer_d("ggsci::nrc_npg")[1:length(nn0)]))
  set.seed(123)

  png(file.path(output, "04_keycell_recluster_umap.png"), width = 7, height = 6,
      family='Times', units='in', res=600)
  set.seed(123)
  print(p3)
  dev.off()
  pdf(file.path(output, "04_keycell_recluster_umap.pdf"), width = 7, height = 6, family='Times')
  set.seed(123)
  print(p3)
  dev.off()
}

qsave(sce_sc, file = '04_keycell_recluster_results.qs')

rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "12_SC/07_monocle")
if(!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

library(monocle)
sub_sc_data <- qread('04_keycell_recluster_results.qs')

table(sub_sc_data$sample)
table(sub_sc_data$RNA_snn_res.0.1)

object <- sub_sc_data
RunMonocle <- function(object){
  expr_matrix <- as(as.matrix(GetAssayData(object, slot = "counts")), 'sparseMatrix')

  p_data <- object@meta.data
  f_data <- data.frame(gene_short_name = row.names(object),
                       row.names = row.names(object))
  pd <- new('AnnotatedDataFrame', data = p_data)
  fd <- new('AnnotatedDataFrame', data = f_data)
  cds <- newCellDataSet(expr_matrix,
                        phenoData = pd,
                        featureData = fd,
                        lowerDetectionLimit = 0.1,
                        expressionFamily = negbinomial.size())
  cds <- estimateSizeFactors(cds)
  cds <- estimateDispersions(cds)
  disp_table <- dispersionTable(cds)
  disp.genes <- subset(disp_table, mean_expression >= 0.01 & dispersion_empirical >= 1 * dispersion_fit)$gene_id
  cds <- setOrderingFilter(cds,disp.genes)
  cds <- reduceDimension(cds, max_components = 2,reduction_method = "DDRTree")
  cds <- orderCells(cds,root_state = NULL,reverse = T)
  return(cds)
}
cds <- RunMonocle(sub_sc_data)
cds <- orderCells(cds,root_state = NULL,reverse = F)
save(cds,file = "05_cds_Hep1.rda")
system.time(save.image('monocle_dataspace.rda'))

if (T) {

  library(ggsci)
  library(viridis)
  p6 <- plot_cell_trajectory(cds,
                             color_by = "Pseudotime",
                             cell_size = 0.5,
                             cell_link_size = 0.5) +

    theme(legend.text = element_text(size = 12),
          axis.title = element_text(size = 14),
          axis.text = element_text(size = 12),
          strip.text = element_text(size = 14))+
    scale_color_viridis()

  png(file.path(output, "06_keycell_Pseudotime.png"), w=5,h=5,
      family='Times', units='in', res=600)
  print(p6)
  dev.off()
  pdf(file.path(output, "06_keycell_Pseudotime.pdf"), w=5,h=5, family='Times')
  print(p6)
  dev.off()
}

if (T) {

  nn1 <- unique(cds$RNA_snn_res.0.1)
  p8 <- plot_cell_trajectory(cds,
                             color_by = "RNA_snn_res.0.1",
                             cell_size = 0.5,
                             cell_link_size = 0.5) +
    labs(color = "RNA_snn_res.0.1")+
    guides(color = guide_legend(nrow = 2)) +
    theme(legend.text = element_text(size = 12),
          axis.title = element_text(size = 14),
          axis.text = element_text(size = 12),
          strip.text = element_text(size = 14))+

    scale_color_manual(values = c(paletteer_d("ggsci::nrc_npg")[1:length(nn1)]))

  png(file.path(output, "07_keycell_celltype.png"), w=5,h=5,
      family='Times', units='in', res=600)
  print(p8)
  dev.off()
  pdf(file.path(output, "07_keycell_celltype.pdf"), w=5,h=5, family='Times')
  print(p8)
  dev.off()


  nn2 <- unique(cds$State)
  p7 <- plot_cell_trajectory(cds,
                             color_by = "State",
                             cell_size = 0.5,
                             cell_link_size = 0.5)+

    theme(legend.text = element_text(size = 12),
          axis.title = element_text(size = 14),
          axis.text = element_text(size = 12),
          strip.text = element_text(size = 14))+
    scale_color_manual(values = rev(paletteer_d("tvthemes::Day"))[c(1:length(nn2))])+
    guides(color = guide_legend(nrow = 1))

  png(file.path(output, "08_keycell_state.png"), w=5,h=5,
      family='Times', units='in', res=600)
  print(p7)
  dev.off()
  pdf(file.path(output, "08_keycell_state.pdf"), w=5,h=5, family='Times')
  print(p7)
  dev.off()
}

sub_clus_name = 'monocle'

gene <- read.csv('../../04_riskScore1/03.riskScore_Lasso_gene_coef.csv')
gene <- gene$Gene

p <- plot_genes_in_pseudotime(
  cds[gene,],
  color_by = "State",
  ncol = 2,
  panel_order = gene
) +
  labs(x = "Pseudotime", y = "Expression", title = "") +
  theme_bw() +
  scale_color_viridis_d()

pdf(file=paste0("09.cds_",sub_clus_name,"_geneExp.pdf"),width = 5,height = 3,family = 'Times')
print(p)
dev.off()
png(file=paste0("09.cds_",sub_clus_name,"_geneExp.png"),width = 5,height = 3,family = 'Times',units = 'in',res = 600)
print(p)
dev.off()

plot_pseudotime_heatmap(cds[gene,],
                        show_rownames = T,
                        cluster_rows = F,
                        hmcols = colorRampPalette(c("navy","white","firebrick3"))(100))
graphics.off()
if (T) {
  png(file.path(output, "09_peu_keygene_heatmap.png"), width = 3, height = 2.5,
      family='Times', units='in', res=600)
  plot_pseudotime_heatmap(cds[gene],
                          show_rownames = T,
                          cluster_rows = F,
                          hmcols = colorRampPalette(c("navy","white","firebrick3"))(100))
  dev.off()
  graphics.off()
  pdf(file.path(output, "09_peu_keygene_heatmap.pdf"), width = 3, height = 2.5,
      onefile = FALSE, family='Times')
  plot_pseudotime_heatmap(cds[gene,],
                          show_rownames = T,
                          cluster_rows = F,
                          hmcols = colorRampPalette(c("navy","white","firebrick3"))(100))
  dev.off()
  graphics.off()
}
