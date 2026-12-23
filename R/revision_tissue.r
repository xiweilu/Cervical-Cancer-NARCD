cells <- read.csv(file.path(out,"cells.csv"),stringsAsFactors=FALSE)
stopifnot(nrow(cells)==48046,!anyDuplicated(cells$cell))
cells$sample <- substr(cells$cell,1,2)
genes <- c("CIRBP","CDO1","SIAH2","UBA52")
base <- file.path(root,"12_SC/00_rawdata")
rows <- list()
for (id in sort(unique(cells$sample))) {
  dir <- file.path(base,id)
  labels <- read.delim(file.path(dir,"features.tsv.gz"),header=FALSE,quote="",stringsAsFactors=FALSE)
  barcodes <- readLines(gzfile(file.path(dir,"barcodes.tsv.gz")))
  ids <- paste0(id,"_",barcodes)
  selected <- cells[cells$sample==id,]
  stopifnot(all(selected$cell %in% ids), all(table(factor(labels[,2],levels=unique(labels[,2])))[genes]==1))
  h <- gzfile(file.path(dir,"matrix.mtx.gz"),"rt")
  repeat {line <- readLines(h,n=1); if (!startsWith(line,"%")) break}
  dims <- scan(text=line,quiet=TRUE)
  z <- scan(h,what=list(0L,0L,0L),quiet=TRUE)
  close(h)
  stopifnot(length(z[[1]])==dims[3],length(ids)==dims[2],nrow(labels)==dims[1])
  sums <- function(val) {
    v <- rowsum(as.numeric(val),z[[2]],reorder=TRUE)
    stopifnot(nrow(v)==length(ids))
    v[,1]
  }
  counts <- data.frame(cell=ids,library=sums(z[[3]]))
  for (gene in genes) counts[[gene]] <- sums(z[[3]]*(z[[1]]==match(gene,labels[,2])))
  assigned <- merge(selected,counts,by="cell")
  for(ct in unique(cells$cell_type)){
    sub <- assigned[assigned$cell_type==ct,]
    nt <- nrow(sub)
    vals <- colSums(sub[,genes,drop=FALSE])
    total <- sum(sub$library)
    ans <- data.frame(sample=id,group=ifelse(startsWith(id,"T"),"CC","Control"),type=ct,cells=nt,total_cells=nrow(assigned),percent=100*nt/nrow(assigned),UMIs=total)
    for(gene in genes) ans[[gene]] <- if(total>0) log2(1+1e6*vals[gene]/total) else NA_real_
    rows[[length(rows)+1]] <- ans
  }
  print(c(id,nrow(assigned)))
  rm(z);gc()
}
tab <- do.call(rbind,rows)
write.csv(tab,file.path(out,"sample_summary.csv"),row.names=FALSE)
print(subset(tab,type=="Fibroblasts"))
meta <- attr(readRDS(file.path(root,"12_SC/07_monocle/00_sce_sc_v1.rds")),"meta.data")
stopifnot(setequal(rownames(meta),cells$cell[cells$cell_type=="Fibroblasts"]))
