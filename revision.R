# Run from repository root with a fresh R process for each stage.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=3L) stop("Rscript revision.R WORK OUTPUT STAGE")
root <- normalizePath(args[1],mustWork=TRUE)
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
out <- normalizePath(args[2],mustWork=TRUE)
stopifnot(root!=out,args[3] %in% c("model","gsea","drug","tissue","statistics"))
source(file.path("R",paste0("revision_",args[3],".r")),encoding="UTF-8")
writeLines(capture.output(sessionInfo()),file.path(out,paste0(args[3],"_versions.txt")))
