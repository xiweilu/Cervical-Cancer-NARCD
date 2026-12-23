# Run in a fresh R process, from the repository root.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript --vanilla run.R WORK_DIR MODULE")
modules <- list.files("R", pattern = "[.]r$", full.names = TRUE)
module <- modules[basename(modules) == args[2]]
if (length(module) != 1L) stop("Unknown module. See R/")
if (!dir.exists(args[1])) stop("Prepare a separate work directory first.")
Sys.setenv(NARCD_WORK = normalizePath(args[1], mustWork=TRUE))
source(module, local=globalenv(), encoding="UTF-8", chdir=FALSE)
