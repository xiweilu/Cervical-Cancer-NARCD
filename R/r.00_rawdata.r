rm(list = ls());gc()
original_dir <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(original_dir), dir.exists(original_dir))
output <- file.path(original_dir, '00_rawdata/TCGA-CESC')
if(!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

if(T){
  library(TCGAbiolinks)
  library(tidyverse)
  library(qs)
  library(maftools)
  library(dplyr)
  library(SummarizedExperiment)
  library(data.table)
}

sur <- fread('./TCGA-CESC.survival.tsv.gz',data.table = F)
sur <- sur[,-ncol(sur)]
sur <- sur[substring(sur$sample,14,16) == '01A',]

clinic_CESC <- fread('TCGA-CESC.clinical.tsv.gz')
clinic_CESC <- data.frame(sample = clinic_CESC$sample,
                          Age = clinic_CESC$age_at_index.demographic,
                          Gender = clinic_CESC$gender.demographic,
                          Type = clinic_CESC$sample_type.samples,
                          disease_type = clinic_CESC$disease_type,
                          Stage = clinic_CESC$figo_stage.diagnoses,
                          Stage_T = clinic_CESC$ajcc_pathologic_t.diagnoses,
                          Stage_M = clinic_CESC$ajcc_pathologic_m.diagnoses,
                          Stage_N = clinic_CESC$ajcc_pathologic_n.diagnoses)

table(clinic_CESC$Type, useNA = 'ifany')

clinic_CESC <- clinic_CESC[clinic_CESC$Type == 'Primary Tumor',]
table(clinic_CESC$disease_type, useNA = 'ifany')

sur <- sur[sur$sample %in% clinic_CESC$sample,]

if (file.exists("CESC.gdc_2025.5.rda")) {
  load("CESC.gdc_2025.5.rda")
} else {
  expression_query <- GDCquery(project="TCGA-CESC", data.category="Transcriptome Profiling",
                              data.type="Gene Expression Quantification", workflow.type="STAR - Counts")
  GDCdownload(expression_query)
  expquery <- GDCprepare(expression_query)
}

gene_infor <- rowData(expquery) %>% as.data.frame()
table(gene_infor$gene_type)

probe2symbol <- gene_infor %>%
  dplyr::filter(gene_type == "protein_coding") %>%
  dplyr::select(ID = gene_id, symbol = gene_name)

count <- setNames(as.data.frame(assay(expquery, "unstranded")), expquery$sample)
range(count)

table(substring(colnames(count), 14,16))

count <- count[,substring(colnames(count),14,16) %in% c('01A', '11A')]

dat_count <- count
dat_count$ID <- rownames(dat_count) %>% as.character()

dat_count <- dat_count %>%
  inner_join(probe2symbol, by = 'ID') %>%
  dplyr::select(-ID) %>%
  dplyr::select(symbol, everything()) %>%
  mutate(rowMean = rowMeans(.[grep('TCGA', names(.))])) %>%
  arrange(desc(rowMean)) %>%
  distinct(symbol, .keep_all = T) %>%
  dplyr::select(-rowMean) %>%
  tibble::column_to_rownames(colnames(.)[1])
dim(dat_count)

count_01A <- dat_count[,substring(colnames(dat_count),14,16) == '01A' &
                         colnames(dat_count) %in% sur$sample]

sameSample <- Reduce(intersect, list(sur$sample, colnames(count_01A)))

count11A <- dat_count[,substring(colnames(dat_count),14,16) == '11A']
count <- cbind(count_01A, count11A)

sur <- sur[sur$sample %in% sameSample,]
clinic_CESC <- clinic_CESC[clinic_CESC$sample %in% sameSample,]

group <- data.frame(sample = colnames(count))
group$group <- ifelse(substring(group$sample,14,16) == '01A','CC',
                      ifelse(substring(group$sample,14,16) == '11A','Control',NA))
table(group$group, useNA = 'ifany')

fpkm <- setNames(as.data.frame(assay(expquery, "fpkm_unstrand")), expquery$sample)
range(fpkm)

table(substring(colnames(fpkm), 14,16))

fpkm <- fpkm[,substring(colnames(fpkm),14,16) %in% c('01A', '11A')]
fpkm$ID <- rownames(fpkm)

dat_fpkm <- fpkm %>%
  inner_join(probe2symbol, by = 'ID') %>%
  dplyr::select(-ID) %>%
  dplyr::select(symbol, everything()) %>%
  mutate(rowMean = rowMeans(.[grep('TCGA', names(.))])) %>%
  arrange(desc(rowMean)) %>%
  distinct(symbol, .keep_all = T) %>%
  dplyr::select(-rowMean) %>%
  tibble::column_to_rownames(colnames(.)[1])
dim(dat_fpkm)

fpkm <- dat_fpkm[,colnames(count)]
identical(colnames(count), colnames(fpkm))

table(substring(colnames(fpkm),14,16))

range(fpkm)

fpkm_log <- log2(fpkm + 1)
range(fpkm_log)

clinic_CESC <- clinic_CESC[,-c(4,5)]

write.csv(sur, '00_TCGA_CESC_sur.csv', quote = F,row.names = F)
write.csv(clinic_CESC, '00_TCGA_CESC_clinic.csv', quote = F,row.names = F)
write.csv(group, '00_TCGA_CESC_group.csv', quote = F,row.names = F)
write.csv(count,"01_TCGA_CESC_count.csv",row.names = T,quote = F)
write.csv(fpkm,"01_TCGA_CESC_fpkm_nolog.csv",row.names = T,quote = F)
write.csv(fpkm_log,"01_TCGA_CESC_fpkm_log.csv",row.names = T,quote = F)

rm(list = ls());gc()

if (T){
  library(GEOquery)
  library(readr)
  library(tidyverse)
  library(rtracklayer)
  library(tidyverse)
  library(BiocManager)
  library(TCGAbiolinks)
  library(data.table)
}

rm(list = ls());gc()
cancer_type = "TCGA-CESC"
mutation_query <- GDCquery(
  project = 'TCGA-CESC',
  data.category = "Simple Nucleotide Variation",
  data.type = "Masked Somatic Mutation",
  workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
)
options(timeout = 9999999999)
GDCdownload(mutation_query, directory = "GDCdata",files.per.chunk = 20)
maf_data <- GDCprepare(mutation_query, directory = "GDCdata")
maf_data <- maf_data %>%
  mutate(Tumor_Sample_Barcode = substring(Tumor_Sample_Barcode, 1, 16))
save(maf_data,file = '02_maf.rdata')

write.table(
  maf_data,
  file = paste0("02_", cancer_type, ".maf"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

library(maftools)
laml <- read.maf(maf = '02_TCGA-CESC.maf')
tmb <- tmb(maf = laml)

write.csv(tmb,'02_CESC_TMB.csv',quote = F,row.names = F)

rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, "00_rawdata/GSE9750")
if(!dir.exists(output)){
  dir.create(output, recursive = T)
}
setwd(output)

if (T){
  library(GEOquery)
  library(tidyverse)
  library(tibble)
  library(limma)
}

options(timeout = 99999)
GEO_data <- 'GSE9750'
gset <- getGEO(GEO_data ,
               destdir = '.',
               GSEMatrix = T,
               getGPL = F)

save(gset,file = 'GSE9750_gset.rdata')

load('GSE9750_gset.rdata')

expr <- exprs(gset[[1]])
expr <- na.omit(expr)
qx <- as.numeric(quantile(expr, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) ||
  (qx[6]-qx[1] > 50 && qx[2] > 0) ||
  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
if (LogC) {
  expr[which(expr <= 0)] <- 0
  expr <- log2(expr + 1)
  print("log2 transform finished")
}else{
  print("log2 transform not needed")
}
range(expr)

gene_annotation <- 'GPL96'
gpl <- getGEO(gene_annotation, destdir = '.')
gpl <- Table(gpl)
save(gpl,file = 'GSE9750_gpl.rdata')

load('GSE9750_gpl.rdata')
colnames(gpl)
probe2symbol <- dplyr::select(gpl, 'ID', 'Gene Symbol')
colnames(probe2symbol)[2] <- 'Symbol'
probe2symbol <- filter(probe2symbol, `Symbol` != '')
probe2symbol <- separate(probe2symbol, `Symbol`, into = c('symbol','drop'), sep = ' /// ')
probe2symbol <- dplyr::select(probe2symbol, -drop)
names(probe2symbol) <- c('ID', 'symbol')
probe2symbol <- probe2symbol[probe2symbol$symbol != ' --- ', ]
probe2symbol$symbol <- gsub(' ', '', probe2symbol$symbol)

dat <- as.data.frame(expr)
dat$ID <- rownames(dat)
dat$ID <- as.character(dat$ID)
probe2symbol$ID <- as.character(probe2symbol$ID)

dat <- dat %>%
  merge(probe2symbol, by='ID')%>%
  dplyr::select(-ID)%>%
  dplyr::select(symbol, everything())%>%
  mutate(rowMean = rowMeans(.[grep('GSM', names(.))]))%>%
  arrange(desc(rowMean))%>%
  distinct(symbol, .keep_all = T)%>%
  dplyr::select(-rowMean)%>%
  tibble::column_to_rownames(colnames(.)[1])

library(tibble)
library(openxlsx)
a <- gset[[1]]
pd <- pData(a)

group <- data.frame(sample = pd$geo_accession,
                    group = pd$source_name_ch1)

group <- group[!grepl('cell line', group$group,ignore.case = T),]
group$group <- ifelse(grepl('Cervical', group$group, ignore.case = T), 'CC',
                      ifelse(grepl('Normal', group$group, ignore.case = T), 'Control',NA))
table(group$group, useNA = 'ifany')

group <- group[order(group$group),]
dat <- dat[, group$sample]

write.csv(group, 'GSE9750_group.csv', quote = F,row.names = F)
write.csv(dat,'GSE9750_exp.csv')

rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, '00_rawdata/Gene')
if (!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

library(readxl)

data <- read_excel('./Non-Apoptotic Regulatory Cell Death.xls',skip = 1)
table(data$Type)

data <- data.frame(Gene = unique(data$ID))
cat('去重后NARCDs基因有 ',nrow(data), ' 个')

openxlsx::write.xlsx(data,'NARCDs.xlsx')

rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, '00_rawdata/GSE56363')
if (!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

if(T){
  library(GEOquery)
  library(tidyverse)
  library(tibble)
  library(limma)
  library(data.table)
}

options(timeout = 9999999)
GEO_data <- 'GSE56363'
gset <- getGEO(GEO_data ,
               destdir = '.',
               GSEMatrix = T,
               getGPL = F)
save(gset,file = 'GSE56363_gset.rdata')

load('GSE56363_gset.rdata')

expr <- exprs(gset[[1]])
expr <- na.omit(expr)
qx <- as.numeric(quantile(expr, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) ||
  (qx[6]-qx[1] > 50 && qx[2] > 0) ||
  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
if (LogC) {
  expr[which(expr <= 0)] <- 0
  expr <- log2(expr + 1)
  print("log2 transform finished")
}else{
  print("log2 transform not needed")
}
range(expr)

gene_annotation <- 'GPL4133'
gpl <- getGEO(gene_annotation, destdir = '.')
gpl <- Table(gpl)
save(gpl,file = 'GSE56363_gpl.rdata')

load('GSE56363_gpl.rdata')
colnames(gpl)
probe2symbol <- dplyr::select(gpl, 'ID', 'GENE_SYMBOL')
colnames(probe2symbol)[2] <- 'Symbol'
probe2symbol <- filter(probe2symbol, `Symbol` != '')
probe2symbol <- separate(probe2symbol, `Symbol`, into = c('symbol','drop'), sep = ' /// ')
probe2symbol <- dplyr::select(probe2symbol, -drop)
names(probe2symbol) <- c('ID', 'symbol')
probe2symbol <- probe2symbol[probe2symbol$symbol != ' --- ', ]
probe2symbol$symbol <- gsub(' ', '', probe2symbol$symbol)

dat <- as.data.frame(expr)
dat$ID <- rownames(dat)
dat$ID <- as.character(dat$ID)
probe2symbol$ID <- as.character(probe2symbol$ID)

dat <- dat %>%
  merge(probe2symbol, by='ID')%>%
  dplyr::select(-ID)%>%
  dplyr::select(symbol, everything())%>%
  mutate(rowMean = rowMeans(.[grep('GSM', names(.))]))%>%
  arrange(desc(rowMean))%>%
  distinct(symbol, .keep_all = T)%>%
  dplyr::select(-rowMean)%>%
  tibble::column_to_rownames(colnames(.)[1])

library(tibble)
library(openxlsx)
a <- gset[[1]]
pd <- pData(a)

group <- data.frame(sample = pd$geo_accession,
                    group = pd$`clinical response (6 months after chemoradiotherapy treatment):ch1`)
table(group$group, useNA = 'ifany')

group$group <- ifelse(grepl('non',group$group),'NCR','CR')
table(group$group, useNA = 'ifany')

dat <- dat[,group$sample]
write.csv(group, 'GSE56363_group.csv', quote = F,row.names = F)
write.csv(dat,'GSE56363_exp.csv')
