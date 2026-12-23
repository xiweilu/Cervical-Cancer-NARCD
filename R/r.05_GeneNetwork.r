rm(list = ls());gc()
ORIGINAL_DIR <- Sys.getenv("NARCD_WORK", unset = NA_character_)
stopifnot(!is.na(ORIGINAL_DIR), dir.exists(ORIGINAL_DIR))
output <- file.path(ORIGINAL_DIR, '05_GeneNetwork')
if (!dir.exists(output)){dir.create(output, recursive = T)}
setwd(output)

library(openxlsx)
library(dplyr)
library(tidyr)

miRDB <- read.xlsx('./miRDB.xlsx')
miRDB <- miRDB[, c(4, 5)]
colnames(miRDB) <- c('miRNA', 'mRNA')

miRWalk <- read.csv('./miRWalk_miRNA_Targets.csv')
miRWalk <- miRWalk[, c(1, 3)]
colnames(miRWalk) <- c('miRNA', 'mRNA')

db_list <- miRDB %>%
  group_by(mRNA) %>%
  summarise(miRDB_set = list(unique(miRNA)), .groups = 'drop')

walk_list <- miRWalk %>%
  group_by(mRNA) %>%
  summarise(miRWalk_set = list(unique(miRNA)), .groups = 'drop')

common_miRNAs <- full_join(db_list, walk_list, by = "mRNA") %>%
  filter(!is.na(miRDB_set) & !is.na(miRWalk_set)) %>%
  rowwise() %>%
  mutate(common = list(intersect(unlist(miRDB_set), unlist(miRWalk_set)))) %>%
  filter(length(common) > 0) %>%
  select(mRNA, common)

common_miRNAs <- common_miRNAs %>%
  unnest(common) %>%
  rename(miRNA = common) %>%
  distinct()
table(common_miRNAs$mRNA)

write.csv(common_miRNAs, '01_mRNA_miRNA.csv',quote = F,row.names = F)
miRNA <- data.frame(Name = unique(common_miRNAs$miRNA),
                    Type = 'miRNA')
cat('去重后得到miRNA ',nrow(miRNA), ' 个')

write.csv(miRNA, '01_miRNA.csv',quote = F,row.names = F)

miRNA_lncRNA <- read.csv('./01_miRNA_lncRNA_spongeScan.csv')

colnames(miRNA_lncRNA) <- c('lncRNA', 'miRNA')
miRNA_lncRNA <- miRNA_lncRNA %>% distinct()

lncRNA <- data.frame(Name = unique(miRNA_lncRNA$lncRNA),
                     Type = 'lncRNA')
cat('去重后得到lncRNA ',nrow(lncRNA), ' 个')

mRNA <- data.frame(Name = unique(common_miRNAs$mRNA),
                   Type = 'mRNA')

Type <- rbind(mRNA,miRNA,lncRNA)

colnames(common_miRNAs) <- c('node1','node2')
colnames(miRNA_lncRNA) <- c('node1','node2')
data <- rbind(common_miRNAs, miRNA_lncRNA)

library(writexl)

data_list <- list(
  data = data,
  Type = Type
)

write_xlsx(data_list, '01_mRNA_miRNA_lncRNA.xlsx')
