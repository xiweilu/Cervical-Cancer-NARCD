rm(list = ls()); gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "12_SC/00_rawdata")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)

if (T){
  library(Seurat)
  library(harmony)
  library(patchwork)
  library(dplyr)
  library(data.table)
  library(qs)
  library(GEOquery)
  library(tibble)
  library(GEOquery)
  library(stringr)
}

unzip('E-MTAB-12305.zip', exdir = './')

files <- list.files(pattern = "^(T|N).*")

sample_names <- unique(substring(files,1,2))
sample_names

for (sample in sample_names) {

  dir.create(sample, recursive = TRUE, showWarnings = FALSE)


  barcodes_file <- files[grepl(paste0("^", sample), files) & grepl("barcodes", files)]
  matrix_file <- files[grepl(paste0("^", sample), files) & grepl("matrix", files)]
  features_file <- files[grepl(paste0("^", sample), files) & grepl("features", files)]


  if (length(barcodes_file) > 0) {
    file.rename(from = barcodes_file,
                to = file.path(sample, "barcodes.tsv.gz"))
  }


  if (length(matrix_file) > 0) {
    file.rename(from = matrix_file,
                to = file.path(sample, "matrix.mtx.gz"))
  }


  if (length(features_file) > 0) {
    file.rename(from = features_file,
                to = file.path(sample, "features.tsv.gz"))
  }
}

dir = './'
folders <- list.dirs(full.names = FALSE, recursive = FALSE)
print(folders)

sc.list <- lapply(folders, function(folder){
  print(folder)
  sc.data = Read10X(data.dir = paste0(dir, folder))
  sc <- CreateSeuratObject(counts = sc.data,
                           project = folder,
                           min.cells = 3,
                           min.features = 200)
  return(sc)
})

names(sc.list) = folders
sc.list

seurat.data <- merge(x = sc.list[[1]],
                     y = sc.list[-1],
                     add.cell.ids = names(sc.list))
dim(seurat.data)

seurat.data$sample <- Idents(seurat.data)
seurat.data$group <- ifelse(seurat.data$sample %in% c('T1','T2','T3','T4'),'CC','Control')
table(seurat.data$sample,seurat.data$group)

qsave(seurat.data, file = 'scRNA_rawdata.qs')

rm(list = ls()); gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "12_SC/01_qc")
if (!dir.exists(output)) {
  dir.create(output, recursive = TRUE)
}
setwd(output)

if (T){
  library(dplyr)
  library(data.table)
  library(ggplot2)
  library(Seurat)
  library(tidyverse)
  library(clustree)
  library(patchwork)
  library(qs)
  library(BiocParallel)
  library(scDblFinder)
  library(SingleCellExperiment)
}

scRNA <- qread('../00_rawdata/scRNA_rawdata.qs')

scRNA[['percent.mt']] <- PercentageFeatureSet(scRNA, pattern = '^MT-')

mycolor <- c('#E5D2DD','#53A85F','#F1BB72','#F3B1A0','#D6E7A3',
             '#57C3F3','#E95C59','#E59CC4','#AB3282','#BD956A',
             '#9FA3A8','#E0D4CA','#C5DEBA','#F7F398','#C1E6F3',
             '#6778AE','#91D0BE','#B53E2B','#712820','#DCC1DD',
             '#CCE0F5','#CCC9E6','#625D9E','#68A180','#3A6963',
             '#968175',"#F0E68C","#FFFFE0","#EE82EE","#FF6347")

p <- VlnPlot(scRNA,
             cols = mycolor,
             pt.size = 0,
             idents = NULL,
             group.by = 'sample',
             features =  c("nFeature_RNA", "nCount_RNA", "percent.mt"),ncol = 3)
ggsave('01_vlnplot_before_qc.pdf',plot = p,width = 10,height = 5,dpi = 600)
ggsave('01_vlnplot_before_qc.png',plot = p,width = 10,height = 5,dpi = 600)

p <- wrap_plots(ncol = 2,
                FeatureScatter(scRNA,feature1 = 'nCount_RNA',group.by = 'sample',feature2 = 'percent.mt',cols = mycolor,pt.size = 0.1),
                FeatureScatter(scRNA,feature1 = 'nCount_RNA',group.by = 'sample',feature2 = 'nFeature_RNA',cols = mycolor,pt.size = 0.1))
ggsave('01_QC_featureCor_before.pdf',plot = p,width = 15,height = 7,dpi = 600)
ggsave('01_QC_featureCor_before.png',plot = p,width = 15,height = 7,dpi = 600)

dim(scRNA)

table(scRNA$group)

quantile(scRNA$nFeature_RNA, seq(0.01, 0.1, 0.01))
quantile(scRNA$nFeature_RNA, seq(0.9, 1, 0.01))

quantile(scRNA$nCount_RNA, seq(0.01, 0.1, 0.01))
quantile(scRNA$nCount_RNA, seq(0.9, 1, 0.01))

quantile(scRNA$percent.mt, seq(0.9, 1, 0.01))

seurat_obj <- subset(scRNA, subset =
                       nFeature_RNA > 200 &
                       nFeature_RNA < 5000 &
                       nCount_RNA < 30000 &
                       nCount_RNA > 200 &
                       percent.mt < 10)

seurat_obj <- JoinLayers(seurat_obj)
sce <- as.SingleCellExperiment(seurat_obj)
param <- MulticoreParam(3, RNGseed = 123)
set.seed(123)
sce <- scDblFinder(sce, samples="orig.ident", BPPARAM=param)

seurat_obj$doublet_class <- sce$scDblFinder.class
table(seurat_obj$doublet_class )

seurat_obj <- subset(seurat_obj,subset =
                       doublet_class == 'singlet')
dim(seurat_obj)

p <- VlnPlot(seurat_obj,
             cols = mycolor,
             pt.size = 0,
             group.by = 'sample',
             features =  c("nFeature_RNA", "nCount_RNA", "percent.mt"),ncol = 3)
ggsave('02_vlnplot_after_qc.pdf',plot = p,width = 10,height = 5,dpi = 600)
ggsave('02_vlnplot_after_qc.png',plot = p,width = 10,height = 5,dpi = 600)

p <- wrap_plots(ncol = 2,
                FeatureScatter(seurat_obj,feature1 = 'nCount_RNA',group.by = 'sample',feature2 = 'percent.mt',cols = mycolor,pt.size = 0.1),
                FeatureScatter(seurat_obj,feature1 = 'nCount_RNA',group.by = 'sample',feature2 = 'nFeature_RNA',cols = mycolor,pt.size = 0.1))
ggsave('02_QC_featureCor_after.pdf',plot = p,width = 15,height = 7,dpi = 600)
ggsave('02_QC_featureCor_after.png',plot = p,width = 15,height = 7,dpi = 600)

qsave(seurat_obj, file = 'scRNA_qc.qs')
system.time(save.image('scRNA_qc.rda'))

rm(list = ls()); gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "12_SC/02_pca")
if (!dir.exists(output)) {dir.create(output, recursive = TRUE)}
setwd(output)

if (T){
  library(Seurat)
  library(harmony)
  library(tidyverse)
  library(patchwork)
  library(ggplot2)
  library(cowplot)
  library(dplyr)
  library(data.table)
  library(qs)
}

scRNA <- qread('../01_qc/scRNA_qc.qs')

rownames(scRNA@assays$RNA@layers$counts) <- Features(scRNA)
colnames(scRNA@assays$RNA@layers$counts) <- Cells(scRNA)

scRNA<-NormalizeData(scRNA,normalization.method = "LogNormalize",
                     scale.factor = 10000)

scRNA<-FindVariableFeatures(scRNA, selection.method = "vst", nfeatures = 2000)

top10 <- head(VariableFeatures(scRNA), 10)

p <- VariableFeaturePlot(scRNA)
p <- LabelPoints(plot = p,
                 points = top10,
                 max.overlaps = 20,
                 xnudge = 0,
                 ynudge = 0,
                 repel = T)
ggsave(filename = "01_feature_selection.pdf",p,w=10,h=10, dpi = 600)
ggsave(filename = "01_feature_selection.png",p,w=10,h=10,dpi = 600)

scRNA <- ScaleData(scRNA, vars.to.regress = c("nCount_RNA", "percent.mt"))

scRNA <- RunPCA(scRNA,
                features = VariableFeatures(object = scRNA),
                npcs = 50)

print(scRNA[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(scRNA, dims = 1:2, reduction = "pca")

p <- DimPlot(object = scRNA,

             reduction = 'pca',
             pt.size = 0.1,
             seed = 123,
             group.by = 'sample')
ggsave('02_PCA.pdf',plot = p,width = 10,height = 9,dpi = 600)
ggsave('02_PCA.png',plot = p,width = 10,height = 9,dpi = 600)
dev.off()

scRNA <- scRNA %>% RunHarmony(group.by.vars="orig.ident",plot_convergence = FALSE)

p_harmony <- DimPlot(object = scRNA,
             reduction = 'harmony',
             pt.size = 0.1,
             seed = 123,
             group.by = 'sample')
ggsave('02_harmony.pdf',plot = p_harmony,width = 10,height = 9,dpi = 600)
ggsave('02_harmony.png',plot = p_harmony,width = 10,height = 9,dpi = 600)

if (T){
  png("02_PCs_heatmap.png", width = 15.00, height = 18.00, units='in', res=600)
  DimHeatmap(scRNA, reduction = "pca",
             dims = 1:50, ncol = 5,
             cells = 500, balanced = TRUE)
  dev.off()

  pdf("02_PCs_heatmap.pdf", width = 15, height = 18)
  DimHeatmap(scRNA, reduction = "pca",
             dims = 1:50, ncol = 5,
             cells = 500, balanced = TRUE)
  dev.off()
}

scRNA <- JackStraw(scRNA, num.replicate = 100, dims = 30)
scRNA <- ScoreJackStraw(scRNA, dims = 1:30)

p <- JackStrawPlot(object = scRNA, dims = 1:30)
ggsave('03_PCA_JackStraw.pdf',plot = p,width=12,height=6)
ggsave('03_PCA_JackStraw.png',plot = p,width=12,height=6,dpi = 600)

plot_elbow <- ElbowPlot(scRNA, ndims = 30, reduction = "harmony")
ggsave(filename = '04_pca_sd.pdf',plot_elbow,w=8,h=5)
ggsave(filename = '04_pca_sd.png',plot_elbow,w=8,h=5,dpi = 600)

pct <- scRNA[["pca"]]@stdev / sum(scRNA[["pca"]]@stdev) * 100

cumu <- cumsum(pct)

co1 <- which(cumu > 90 & pct < 5)[1]
co1

co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1

co2

pcs = 20
scRNA.c<-FindNeighbors(scRNA,dims = 1:pcs,reduction = "harmony")

library(clustree)

res =  seq(.1,1.2,.1)

seurat_object <- FindClusters(scRNA.c, resolution = res)
p_cluster <- clustree(seurat_object)
ggsave('05_pca_clustree.pdf',width = 12, height = 10, plot = p_cluster)
ggsave('05_pca_clustree.png',width = 12, height = 10, plot = p_cluster,dpi = 600)
system.time(save.image('05_scRNA_pca_clustree.rda'))

best_resolution = 0.3
scRNA.c2<-FindClusters(scRNA.c,resolution = best_resolution)

UMAP<-RunUMAP(scRNA.c2,
              reduction = "harmony",



              dims = 1:pcs)

mycolor <- c('#E5D2DD','#53A85F','#F1BB72','#F3B1A0','#E95C59',
             '#57C3F3','#E59CC4','#AB3282','#BD956A','#D6E7A3',
             '#9FA3A8','#E0D4CA','#C5DEBA','#F7F398','#C1E6F3',
             '#6778AE','#91D0BE','#B53E2B','#712820','#DCC1DD',
             '#CCE0F5','#CCC9E6','#625D9E','#68A180','#3A6963',
             '#968175',"#F0E68C","#FFFFE0","#EE82EE","#FF6347")

umap_plot <- DimPlot(UMAP, reduction = 'umap',
                     label = T,
                     repel = T,
                     label.box = T,

                     cols = mycolor,
                     pt.size = 0.1,
                     seed = 123)+
  theme_classic()+
  theme(panel.border = element_rect(fill = NA, color = 'black',size = 0.1,linetype = 'solid'),legend.position = 'right')
ggsave('06_pca_umap_plot.pdf',width = 8, height = 6, plot = umap_plot)
ggsave('06_pca_umap_plot.png',width = 8, height = 6, plot = umap_plot,dpi = 600)

qsave(UMAP, file = "UMAP.qs")

rm(list = ls()); gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "12_SC/03_annotation")
if (!dir.exists(output)) {dir.create(output, recursive = TRUE)}
setwd(output)

if (T){
  library(GEOquery)
  library(Seurat)
  library(Matrix)
  library(stringr)
  library(tidyverse)
  library(SingleR)
  library(matrixStats)
  library(ggrepel)
  library(data.table)
  library(future)
  library(qs)
}

plan("multisession", workers = 10)
options(future.globals.maxSize = Inf)

seu <- qread('../02_pca/UMAP.qs')
marker <- read.xlsx('./markers.xlsx')

p1 <- DotPlot(seu, features = marker$Marker, group.by = 'seurat_clusters')+
  theme(panel.grid = element_blank(), axis.text.x=element_text(hjust = 1,vjust=1,angle = 45))+
  labs(x=NULL,y=NULL)+guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.1),colours = c('#330066','#336699','#66CC66','#FFCC33'))

ggsave('01.Marker_Gene_Cluster_before.pdf',plot = p1,width = 10, height = 5,dpi = 600)
ggsave('01.Marker_Gene_Cluster_before.png',plot = p1,width = 10, height = 5,dpi = 600)

seu <- RenameIdents(seu,
                    "0"="Epithelial cells",
                    "1"="Fibroblasts",
                    "2"="Endothelial cells",
                    "3"= 'Smooth muscle cells',
                    "4"= "T/NK cells",
                    "5"= "Smooth muscle cells",
                    "6"= "Epithelial cells",
                    "7"= "Fibroblasts",
                    "8"= "Neutrophils",
                    '9'= "Epithelial cells",
                    "10"= "Macrophages",
                    "11"= 'T/NK cells',
                    "12"= "Mast cells",
                    "13"= 'B/Plasma cells',
                    "14"= "Epithelial cells"
)

manual.markers <- list(
  `Epithelial cells` = c("CDKN2A", "EPCAM", "CD24", "CDH1"),
  `Endothelial cells` = c("PECAM1", "CDH5", "ENG", "EGFL7"),
  `Fibroblasts` = c("COL1A2", "DCN", "APOD"),
  `Smooth muscle cells` = c("ACTA2", "ACTG2"),
  `T/NK cells` = c("CD3E", "CD3D", "CD2", "NKG7"),
  `Macrophages` = c("CD68", "CD163", "LYZ", "CD14"),
  `Neutrophils` = c("CSF3R"),
  `Mast cells` = c("TPSB2", "MS4A2"),
  `B/Plasma cells` = c("CD79A", "CD19", "MZB1")
)

desired_order <- c('Epithelial cells', 'Endothelial cells', 'Fibroblasts',
                   'Smooth muscle cells', 'T/NK cells', 'Macrophages',
                   'Neutrophils', 'Mast cells', 'B/Plasma cells')

gene_order <- c("CD79A", "CD19", "MZB1",
                "TPSB2", "MS4A2",
                "CSF3R",
                "CD68", "CD163", "LYZ", "CD14",
                "CD3E", "CD3D", "CD2", "NKG7",
                "ACTA2", "ACTG2",
                "COL1A2", "DCN", "APOD",
                "PECAM1", "CDH5", "ENG", "EGFL7",
                "CDKN2A", "EPCAM", "CD24", "CDH1")

gene_order <- gene_order[gene_order %in% rownames(seu)]

marker_df <- purrr::imap_dfr(manual.markers,
                             ~ tibble(gene = .x, group = .y)) %>%
  filter(gene %in% rownames(seu))

features_uniq <- marker_df %>%
  distinct(gene) %>%
  pull(gene) %>%
  rev()

p.tmp <- DotPlot(
  seu,
  features = features_uniq,
  dot.scale = 6
)
plot_df <- p.tmp$data
plot_df <- left_join(
  plot_df,
  marker_df %>% distinct(gene, group),
  by = c("features.plot" = "gene"),
  relationship = "many-to-many"
)

plot_df$group <- factor(plot_df$group, levels = names(manual.markers))

plot_df$id <- factor(plot_df$id, levels = rev(desired_order))

plot_df$features.plot <- factor(plot_df$features.plot, levels = gene_order)

p.dot <- ggplot(plot_df,
                aes(x = id, y = features.plot)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) +
  scale_size(range = c(0, 6), name = "pct.exp") +
  scale_color_gradient(low = "lightgrey", high = "firebrick",
                       name = "Average Expression") +

  coord_flip() +
  theme_classic(base_size = 14) +
  theme(
    strip.text = element_text(size = 9, face = "bold"),
    axis.text.y = element_text(size = 14),
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    strip.text.x = element_blank()
  ) +
  labs(x = NULL, y = NULL)

ggsave("02.Dotplot.png", p.dot, width = 12, height = 5, dpi = 600)
ggsave("02.Dotplot.pdf", p.dot, width = 12, height = 5, dpi = 600)

seu@meta.data$cell_type <- Idents(seu)
table(seu@meta.data$cell_type)

mycolors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
             '#E95C59', '#E59CC4', '#AB3282',  '#BD956A', '#8C549C', '#585658',
             '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
             '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
             '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
             '#968175')

p.anno <- DimPlot(seu,
                  group.by = "cell_type",
                  label = TRUE,
                  label.box = T,
                  label.size = 5,
                  cols = mycolors,
                  repel = TRUE,
                  pt.size = 0.1) +
  ggtitle("UMAP cell-type annotation")

ggsave("03.UMAP_anno.png", p.anno, width = 10, height = 8, dpi = 600)
ggsave("03.UMAP_anno.pdf", p.anno, width = 10, height = 8, dpi = 600)

qsave(seu, file = 'scRNA_anno.qs')
system.time(save.image('scRNA_anno.rda'))

rm(list = ls()); gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "12_SC/04_kc")
if (!dir.exists(output)) {dir.create(output, recursive = TRUE)}
setwd(output)

if (T){
  library(GEOquery)
  library(Seurat)
  library(Matrix)
  library(stringr)
  library(tidyverse)
  library(SingleR)
  library(matrixStats)
  library(ggrepel)
  library(data.table)
  library(future)
  library(qs)

}

sce.all <- qread('../03_annotation/scRNA_anno.qs')
Idents(sce.all)[1:5]
table(sce.all@meta.data$group)

if (T) {

  exp_name = "CC"
  ctr_name = "Control"

  library(RColorBrewer)
  colorSet <- function(colorName){
    if (colorName == "ob") {
      condition_color <- c(brewer.pal(7,"Set2")[2],
                           brewer.pal(7,"Set1")[2]
      )
    } else if (colorName == "gp") {
      condition_color <- c(brewer.pal(7, "Set3")[1],
                           brewer.pal(7, "Set3")[3]
      )
    } else {
      condition_color <- c(brewer.pal(7, "RdBu")[1],
                           brewer.pal(7, "RdBu")[7]
      )
    }
    names(condition_color) <- c(exp_name, ctr_name)
    return(condition_color)
  }
  condition_color <- colorSet(1)
  color_low = as.character(condition_color[2])
  color_high = as.character(condition_color[1])
}

types <- as.character(unique(sce.all$cell_type))
types

library(paletteer)
cols <- paletteer_d("ggthemes::Green_Orange_Teal")[1:length(types)]
names(cols) <- sort(types)

nncell.type = as.data.frame(table(sce.all$group, sce.all$cell_type))
nncell.type.2 = as.data.frame(table(sce.all$group))
nncell.type.3 = merge(nncell.type, nncell.type.2, by = "Var1")
colnames(nncell.type.3) = c("groupType", "cell_type", "n", "N")
nncell.type.3.prop <- nncell.type.3 %>%
  mutate(prop = round((n / N)*100, 2))
nncell.type.3.prop

nncell.type.exp <- nncell.type.3.prop[nncell.type.3.prop$groupType == exp_name, ]
nncell.type.exp <- nncell.type.exp %>%
  arrange(desc(cell_type)) %>%
  mutate(text_y = cumsum(prop) - prop/2) %>%
  mutate(labels = paste0(prop, "%"))
nncell.type.exp

library(ggrepel)
p1.1 <- ggplot(nncell.type.exp,
               aes(x = "", y = prop, fill = cell_type)) +


  geom_col(key_glyph = draw_key_point, color = "white") +
  coord_polar(theta = "y") +
  geom_label_repel(aes(label = labels, y = text_y),
                   nudge_x = 0.6,
                   nudge_y = 0.6,
                   size = 5,
                   show.legend = F,
                   segment.color = "grey50"
  ) +

  guides(fill = guide_legend(title = paste0(exp_name),
                             ncol = 1,
                             override.aes = list(shape = 21,
                                                 linewidth=5))) +
  scale_fill_manual(values = cols) +
  theme_void()+
  theme(legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))

nncell.type.ctr <- nncell.type.3.prop[nncell.type.3.prop$groupType == ctr_name, ]
nncell.type.ctr <- nncell.type.ctr %>%
  arrange(desc(cell_type)) %>%
  mutate(text_y = cumsum(prop) - prop/2) %>%
  mutate(labels = paste0(prop, "%"))
nncell.type.ctr
p1.2 <- ggplot(nncell.type.ctr,
               aes(x = "", y = prop, fill = cell_type)) +
  geom_col(key_glyph = draw_key_point, color = "white") +
  coord_polar(theta = "y") +
  geom_label_repel(aes(label = labels, y = text_y),
                   nudge_x = 0.6,
                   nudge_y = 0.6,
                   size = 5,
                   show.legend = F,
                   segment.color = "grey50"
  ) +
  guides(fill = guide_legend(title = paste0(ctr_name),
                             ncol = 1,
                             override.aes = list(shape = 21,
                                                 linewidth=5))) +
  scale_fill_manual(values = cols) +
  theme_void()+
  theme(legend.text = element_text(size = 14),
        legend.title = element_text(size = 16))
library(patchwork)
png("01_cell_type_prop.png", width = 12, height = 6,
    family='Times', units='in', res=600)
p1.2 + p1.1
dev.off()

pdf("01_cell_type_prop.pdf", width = 12, height = 6, family='Times')
p1.2 + p1.1
dev.off()

library(rstatix)
library(dplyr)
cell_type <- data.frame(sample = sce.all$sample,
                        Celltype = sce.all$cell_type,
                        group = sce.all$group)
celltype <- as.data.frame(table(cell_type$Celltype))
table(Idents(sce.all), sce.all$sample)
table(cell_type$Celltype, cell_type$group)

result <- list()
for (i in c(1:nrow(celltype))) {
  print(as.character(celltype$Var1[i]))
  mydata <- cell_type[which(cell_type$Celltype==celltype$Var1[i]),]
  mydata$Celltype <- as.character(mydata$Celltype)
  ka.data <- xtabs(~mydata$Celltype+mydata$group,data = mydata)

  print(chisq.test(ka.data)$expected)
  stat_res <- chisq_test(ka.data)
  result[[i]] <- stat_res
}
names(result) <- celltype$Var1
result <- do.call(rbind,lapply(result,data.frame))
result$p.adj <- p.adjust(result$p, method = "BH")
result <- rstatix::add_significance(result, "p.adj")
result$celltype <- celltype$Var1
result
write.csv(result, file.path(output, '02_res_chiseq.csv'), quote = F)

nncell.sample = as.data.frame(table(sce.all$sample, sce.all$cell_type))
nncell.sampletype = as.data.frame(table(sce.all$sample, sce.all$group)) %>%
  filter(Freq > 0)
nncell.prop = merge(nncell.sample, nncell.sampletype, by = "Var1")
colnames(nncell.prop) = c("sample", "celltype", "n", "sampleType", "N")
nncell.prop <- nncell.prop %>% mutate(prop = (n / N))
nncell.prop$sampleType <- factor(as.character(nncell.prop$sampleType),
                                 levels = c(ctr_name, exp_name))
head(nncell.prop)
nncell.prop$celltype <- as.character(nncell.prop$celltype)
nncell.prop_1 <- nncell.prop
result_2 <- result
result_2 <- result_2[sort(as.character(unique(sce.all$cell_type))), ]
nncell.prop_1$celltype <- factor(nncell.prop_1$celltype, levels = c(result_2$celltype))
pp_diff <- ggplot(nncell.prop_1,
                  aes(x = celltype, y = prop))+
  labs(y="Cell Proportion", x =  NULL, title = "")+
  geom_boxplot(aes(color = sampleType),
               position = position_dodge(0.5),
               width = 0.5, alpha = 0,
               outlier.alpha = 0)+
  scale_y_continuous(expand = c(0.01,0),label=scales::percent)+

  geom_point(aes(color = sampleType),
             position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.5),
             alpha = 0.5, size = 2) +
  scale_color_manual(values = condition_color) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1 ),
        panel.grid = element_blank(),
        legend.position = "top",
        legend.title=element_blank(),
        legend.text=element_text(size=12),
        axis.title=element_text(size=12),
        axis.text=element_text(size=10),
        axis.text.y = element_text(angle = 90))+
  geom_text(aes(x, y, label=lab),
            data = data.frame(x = 1:length(c(result_2$celltype)),
                              y = max(nncell.prop_1$prop)*1.05,
                              lab = result_2$p.adj.signif,
                              celltype = factor(result_2$celltype,
                                                levels = c(result_2$celltype))),
            vjust=1)
png(file.path(output, "03_celltype_prop_diff.png"), w=9, h=6,
    family='Times', units='in', res=600)
pp_diff
dev.off()
pdf(file.path(output, "03_celltype_prop_diff.pdf"), w=9, h=6, family='Times')
pp_diff
dev.off()

rm(list = ls());gc()
UMAP <- qread('../03_annotation/scRNA_anno.qs')
table(UMAP$cell_type)

inter_gene <- read.csv('../../04_riskScore1/03.riskScore_Lasso_gene_coef.csv')
inter_gene  <-data.frame(symbol=inter_gene$Gene)

getwd()
pdf('04_gene_distribution.pdf',w=7,h=7,family='Times')
FeaturePlot(UMAP, features = inter_gene$symbol, col=c('grey','red'))
dev.off()
png('04.gene_distribution.png',w=7,h=7,family='Times',units='in',res=600)
FeaturePlot(UMAP, features = inter_gene$symbol, col=c('grey','red'))
dev.off()

dat.tpm <- as.data.frame(UMAP@assays$RNA$counts) %>% apply(2,function(x){x/sum(x) * 10000})
dat.tpm <- log2(dat.tpm+1) %>% ScaleData()
qsave(dat.tpm,'dat_tpm.qs')

library(ggpubr)

DE_cell <- data.frame()
for (i in c(1 : length(inter_gene$symbol))) {
  var <- inter_gene$symbol[i]
  temp1 <- dat.tpm[rownames(dat.tpm) %in% inter_gene$symbol[i], ] %>% as.data.frame()
  names(temp1) <- 'expr'
  temp1$sample <- rownames(temp1)
  group <- data.frame(sample = colnames(UMAP), Group = UMAP$group)
  cell_type <- data.frame(sample = colnames(UMAP), cell_type = UMAP$cell_type)
  dat <- merge(temp1, group, by = "sample")
  dat <- merge(dat, cell_type, by = "sample")
  table(dat$expr)

  p1 <- ggplot(dat, aes(x = Group,
                        y = expr,
                        fill = Group)) +
    geom_point()+
    geom_violin(trim=T,color="black") +
    stat_boxplot(geom="errorbar",
                 width=0.1,
                 position = position_dodge(0.9)) +
    scale_fill_manual(values= c("#F08080","#20B2AA"), name = "Group")+
    labs(title="", x="", y = inter_gene$symbol[i],size=20) +
    stat_compare_means(data = dat,
                       mapping = aes(group = Group),
                       label ="p.signif",
                       method = 'wilcox.test',
                       paired = F,label.x = 1.4) +
    theme(plot.title = element_text(hjust =0.5,colour="black",face="bold",size=18),
          axis.text.x=element_text(angle=45,hjust=1,colour="black",face="bold",size=10),
          axis.text.y=element_text(hjust=0.5,colour="black",face="bold",size=12),
          axis.title.x=element_text(size=16,face="bold"),
          axis.title.y=element_text(size=16,face="bold"),
          legend.text=element_text(face = "bold", hjust = 0.5,colour="black", size=8),
          legend.title = element_text(face = "bold", size = 10),
          legend.position = "top",
          panel.background = element_rect(fill = "white", colour = NA),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())+facet_wrap(~cell_type,scales = "free",nrow = 2) +
    guides(fill='none')
  p1
  ggsave(paste0('04.', i, '_', inter_gene$symbol[i], '_cell_DE.pdf'),p1,w=14,h=8)
  ggsave(paste0('04.', i, '_', inter_gene$symbol[i], '_cell_DE.png'),p1,w=14,h=8)

}

DE_cell <- data.frame()
for (i in c(1 : length(inter_gene$symbol))) {

  DE_cell <- data.frame()
  for (i in c(1 : length(inter_gene$symbol))) {
    var <- inter_gene$symbol[i]
    temp1 <- dat.tpm[rownames(dat.tpm) %in% inter_gene$symbol[i], ] %>% as.data.frame()
    names(temp1) <- 'expr'
    temp1$sample <- rownames(temp1)


    if (all(temp1$expr == 0)) {
      next
    }

    group <- data.frame(sample = colnames(UMAP), Group = UMAP$group)
    cell_type <- data.frame(sample = colnames(UMAP), cell_type = UMAP$cell_type)
    dat <- merge(temp1, group, by = "sample")
    dat <- merge(dat, cell_type, by = "sample")
    table(dat$expr)


    cell_type2 <- data.frame(dat$cell_type) %>% distinct(.keep_all = T)
    for (x in c(1 : length(cell_type2$dat.cell_type))) {
      mean_expr <- mean(dat[dat$cell_type %in% cell_type2$dat.cell_type[x], ]$expr)
      first_value <- dat[dat$cell_type %in% cell_type2$dat.cell_type[x], ]$expr[1]
      if( mean_expr == first_value ){
        dat <- dat[!dat$cell_type %in% cell_type2$dat.cell_type[x], ]
      }
    }

    library(rstatix)
    stat_cibersort <- dat %>%
      group_by(cell_type) %>%
      wilcox_test(expr ~ Group) %>%
      adjust_pvalue(method = "fdr") %>%
      add_significance("p")



    mean_expr <- aggregate(expr ~ cell_type + Group, data = dat, FUN = mean, na.rm = TRUE)


    mean_expr_wide <- reshape(mean_expr,
                              idvar = "cell_type",
                              timevar = "Group",
                              direction = "wide")


    colnames(mean_expr_wide) <- c("cell_type", "Control", "CC")


    mean_expr_wide <- mean_expr_wide %>%
      mutate(
        expr_diff = Control - CC,
        higher_in = ifelse(Control > CC, "Control", "CC")
      )


    stat_cibersort <- stat_cibersort %>%
      left_join(mean_expr_wide, by = "cell_type")

    write.csv(stat_cibersort, paste0('04.', i, '_', inter_gene$symbol[i], 'wilcox_res.csv'))
    temp2 <- stat_cibersort[stat_cibersort$p.signif != 'ns', ]$cell_type %>% as.data.frame()
    DE_cell <- rbind(DE_cell, temp2)
    assign(var, stat_cibersort)
  }
}

rm(list = ls());gc()

seu <- qread('../03_annotation/scRNA_anno.qs')
seu <- seu[,seu$group == 'CC']
gene <- read.csv('../../04_riskScore1/03.riskScore_Lasso_gene_coef.csv')

p <- DotPlot(object = seu,features = gene$Gene,cols = c('#C0C0C0','#E41C12')) +
  RotatedAxis()
ggsave('05.dotplot.pdf',p,width = 7,height = 5,dpi = 600)
ggsave('05.dotplot.png',p,width = 7,height = 5,dpi = 600, bg = "white")

gene <- gene$Gene
p1 <- VlnPlot(seu,
              ncol = 2,
              features = gene,
              sort = T,
              raster = FALSE,
              group.by = 'cell_type')
ggsave('05.VlnPlot.pdf',p1,width = 15.5,height = 10,dpi = 600)
ggsave('05.VlnPlot.png',p1,width = 15.5,height = 10,dpi = 600, bg = "white")
