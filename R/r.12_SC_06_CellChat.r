rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "12_SC/06_CellChat/CC")
if(!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

if (T){
  library(tidyverse)
  library(Seurat)
  library(CellChat)
  library(patchwork)
  library(paletteer)
  library(ggplot2)
  library(qs)
}

if (T) {
  sce.all <- qread("../../03_annotation/scRNA_anno.qs")
  head(sce.all@meta.data)
  allcell <- as.character(unique(sce.all@meta.data$cell_type))
  keycell <- 'Fibroblasts'
  othercell <- allcell[!(allcell %in% keycell)]
}

if (T) {
  types <- as.character(unique(sce.all$cell_type))
  types
  library(paletteer)
  my_color <- paletteer_d("ggthemes::Green_Orange_Teal")[1:length(types)]
  names(my_color) <- sort(types)
}

sce.all@meta.data$DataSet <- sce.all@meta.data$group

if (T) {
  Idents(sce.all) <- "DataSet"
  ctr_name = "Control"
  exp_name = "CC"
  sce.sub <- subset(sce.all, idents = exp_name)
  print(table(sce.sub$DataSet, sce.sub$cell_type))
  sce.sub$cell_type <- as.factor(as.character(sce.sub$cell_type))
  Idents(sce.sub) <- "cell_type"
}

allcell <- as.character(unique(sce.sub@meta.data$cell_type))

if (T) {
  cellchat <- createCellChat(object = sce.sub,
                             meta = sce.sub@meta.data,
                             group.by = "cell_type")
  cellchat
  CellChatDB <- CellChatDB.human
  showDatabaseCategory(CellChatDB)

  CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")

  cellchat@DB <- CellChatDB.use

  cellchat <- subsetData(cellchat)

  future::plan("multisession", workers = 1)

  cellchat <- identifyOverExpressedGenes(cellchat)

  cellchat <- identifyOverExpressedInteractions(cellchat)

  cellchat <- projectData(cellchat, PPI.human)
  cellchat@data.project[1:4,1:4]
}

if (T) {

  cellchat <- computeCommunProb(cellchat, raw.use = TRUE, population.size = TRUE, type = "triMean")

  cellchat <- filterCommunication(cellchat, min.cells = 10)

  df.net <- subsetCommunication(cellchat)
  write.csv(df.net, "00_cell_cell_communication.csv")

  df.net1 <- subsetCommunication(cellchat,slot.name = "netP")

  levels(cellchat@idents)
  df.net2 <- subsetCommunication(cellchat, sources.use = keycell, targets.use = othercell)
}

if (T) {

  cellchat <- computeCommunProbPathway(cellchat)
  head(cellchat@net)
  head(cellchat@netP)

  cellchat <- aggregateNet(cellchat)
}

groupSize <- as.numeric(table(cellchat@idents))

p_pheatmap <- netVisual_heatmap(cellchat)

if (T) {

  png('01.CC_number_of_interactions.png', width = 6, height = 5, units = 'in',res = 300)
  print(p_pheatmap)
  dev.off()

  pdf('01.CC_number_of_interactions.pdf',width = 6, height = 5)
  print(p_pheatmap)
  dev.off()
}

pdf('02.CC_cell_Interaction_number.pdf',w=7,h=9)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
dev.off()

png('02.CC_cell_Interaction_number.png',w=7,h=9,units='in',res=600)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
dev.off()

pdf('03.CC_cell_Interaction_weights.pdf',w=7,h=9)
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weight/strength")
dev.off()

png('03.CC_cell_Interaction_weights.png',w=7,h=9,units='in',res=600)
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weight/strength")
dev.off()

p3 <- netVisual_bubble(cellchat,
                       sources.use = allcell,
                       targets.use = allcell,
                       remove.isolate = FALSE,
                       angle.x = 45,
                       font.size = 10)
if (T) {
  png("04.CC_cell_commun_dot.png", width = 15, height = 8,
      family='Times', units='in', res=600)
  print(p3)
  dev.off()
  pdf( "04.CC_cell_commun_dot.pdf", width = 15, height = 8)
  print(p3)
  dev.off()
}

save.image("CC_DataSpace.Rdata")
load('CC_DataSpace.Rdata')

p4 <- netVisual_bubble(cellchat,
                       sources.use = 'Fibroblasts',
                       targets.use = allcell,
                       remove.isolate = FALSE,
                       angle.x = 45,
                       font.size = 10)
if (T) {
  png("04_cell_commun_dot_sourceFibroblasts.png", width = 5, height = 8,
      family='Times', units='in', res=600)
  print(p4)
  dev.off()
  pdf( "04_cell_commun_dot_sourceFibroblasts.pdf", width = 5, height = 8)
  print(p4)
  dev.off()
}

p5 <- netVisual_bubble(cellchat,
                       sources.use = allcell,
                       targets.use = 'Fibroblasts',
                       remove.isolate = FALSE,
                       angle.x = 45,
                       font.size = 10)
if (T) {
  png("04_cell_commun_dot_targetFibroblasts.png", width = 5, height = 5,
      family='Times', units='in', res=600)
  print(p5)
  dev.off()
  pdf( "04_cell_commun_dot_targetFFibroblasts.pdf", width = 5, height = 5)
  print(p5)
  dev.off()
}

all_comms <- subsetCommunication(cellchat)
fibroblast_comms <- all_comms[all_comms$source == "Fibroblasts" | all_comms$target == "Fibroblasts", ]
write.csv(fibroblast_comms,'05_Fibroblasts_commun.csv',row.names = F,quote = F)

rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "12_SC/06_CellChat/Control")
if(!dir.exists(output)){
  dir.create(output, recursive = T)
}
setwd(output)

if (T){
  library(tidyverse)
  library(Seurat)
  library(CellChat)
  library(patchwork)
  library(paletteer)
  library(ggplot2)
  library(qs)
}

if (T) {
  sce.all <- qread("../../03_annotation/scRNA_anno.qs")
  head(sce.all@meta.data)
  allcell <- as.character(unique(sce.all@meta.data$cell_type))
  keycell <- 'Fibroblasts'
  othercell <- allcell[!(allcell %in% keycell)]
}

if (T) {
  types <- as.character(unique(sce.all$cell_type))
  types
  library(paletteer)
  my_color <- paletteer_d("ggthemes::Green_Orange_Teal")[1:length(types)]
  names(my_color) <- sort(types)
}

sce.all@meta.data$DataSet <- sce.all@meta.data$group

if (T) {
  Idents(sce.all) <- "DataSet"
  ctr_name = "Control"
  exp_name = "CC"
  sce.sub <- subset(sce.all, idents = ctr_name)
  print(table(sce.sub$DataSet, sce.sub$cell_type))
  sce.sub$cell_type <- as.factor(as.character(sce.sub$cell_type))
  Idents(sce.sub) <- "cell_type"
}

allcell <- as.character(unique(sce.sub@meta.data$cell_type))

if (T) {
  cellchat <- createCellChat(object = sce.sub,
                             meta = sce.sub@meta.data,
                             group.by = "cell_type")
  cellchat
  CellChatDB <- CellChatDB.human
  showDatabaseCategory(CellChatDB)

  CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")

  cellchat@DB <- CellChatDB.use

  cellchat <- subsetData(cellchat)

  future::plan("multisession", workers = 1)

  cellchat <- identifyOverExpressedGenes(cellchat)

  cellchat <- identifyOverExpressedInteractions(cellchat)

  cellchat <- projectData(cellchat, PPI.human)
  cellchat@data.project[1:4,1:4]
}

if (T) {

  cellchat <- computeCommunProb(cellchat, raw.use = TRUE, population.size = TRUE, type = "triMean")

  cellchat <- filterCommunication(cellchat, min.cells = 10)

  df.net <- subsetCommunication(cellchat)
  write.csv(df.net, "00_cell_cell_communication.csv")

  df.net1 <- subsetCommunication(cellchat,slot.name = "netP")

  levels(cellchat@idents)
  df.net2 <- subsetCommunication(cellchat, sources.use = keycell, targets.use = othercell)
}

if (T) {

  cellchat <- computeCommunProbPathway(cellchat)
  head(cellchat@net)
  head(cellchat@netP)

  cellchat <- aggregateNet(cellchat)
}

groupSize <- as.numeric(table(cellchat@idents))

p_pheatmap <- netVisual_heatmap(cellchat)

if (T) {

  png('01.Control_number_of_interactions.png', width = 6, height = 5, units = 'in',res = 300)
  print(p_pheatmap)
  dev.off()

  pdf('01.Control_number_of_interactions.pdf',width = 6, height = 5)
  print(p_pheatmap)
  dev.off()
}

pdf('02.Control_cell_Interaction_number.pdf',w=7,h=9)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
dev.off()

png('02.Control_cell_Interaction_number.png',w=7,h=9,units='in',res=600)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
dev.off()

pdf('03.Control_cell_Interaction_weights.pdf',w=7,h=9)
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weight/strength")
dev.off()

png('03.Control_cell_Interaction_weights.png',w=7,h=9,units='in',res=600)
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weight/strength")
dev.off()

p3 <- netVisual_bubble(cellchat,
                       sources.use = allcell,
                       targets.use = allcell,
                       remove.isolate = FALSE,
                       angle.x = 45,
                       font.size = 10)
if (T) {
  png("04.Control_cell_commun_dot.png", width = 15, height = 8,
      family='Times', units='in', res=600)
  print(p3)
  dev.off()
  pdf( "04.Control_cell_commun_dot.pdf", width = 15, height = 8)
  print(p3)
  dev.off()
}

save.image("Control_DataSpace.Rdata")

load('Control_DataSpace.Rdata')

p4 <- netVisual_bubble(cellchat,
                       sources.use = 'Fibroblasts',
                       targets.use = allcell,
                       remove.isolate = FALSE,
                       angle.x = 45,
                       font.size = 10)
if (T) {
  png("04_cell_commun_dot_sourceFibroblasts.png", width = 5, height = 7,
      family='Times', units='in', res=600)
  print(p4)
  dev.off()
  pdf( "04_cell_commun_dot_sourceFibroblasts.pdf", width = 5, height = 7)
  print(p4)
  dev.off()
}

p5 <- netVisual_bubble(cellchat,
                       sources.use = allcell,
                       targets.use = 'Fibroblasts',
                       remove.isolate = FALSE,
                       angle.x = 45,
                       font.size = 10)
if (T) {
  png("04_cell_commun_dot_targetFibroblasts.png", width = 5, height = 5,
      family='Times', units='in', res=600)
  print(p5)
  dev.off()
  pdf( "04_cell_commun_dot_targetFibroblasts.pdf", width = 5, height = 5)
  print(p5)
  dev.off()
}

all_comms <- subsetCommunication(cellchat)
fibroblast_comms <- all_comms[all_comms$source == "Fibroblasts" | all_comms$target == "Fibroblasts", ]
write.csv(fibroblast_comms,'05_Fibroblasts_commun.csv',row.names = F,quote = F)
