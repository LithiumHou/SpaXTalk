# Provenance only: the script that assembled the original 0.2.0 archive from the development
# project (it refers to that project's layout and is not needed to install or use the package).
# Rscript scripts/package_r_workflow.R /new/staging/path
args <- commandArgs(TRUE); stopifnot(length(args)==1)
root <- args[1]; stopifnot(!dir.exists(root))
dir.create(root,recursive=TRUE); root <- normalizePath(root)
copy_tree <- function(src,dst) {
  dir.create(dst,recursive=TRUE,showWarnings=FALSE)
  entries <- list.files(src,all.files=TRUE,no..=TRUE,full.names=TRUE)
  if(!all(file.copy(entries,dst,recursive=TRUE))) stop("Copy failed: ",src)
}
copy_tree("portable/SpaXTalk",root)
dir.create(file.path(root,"inst/rust/spatial"),recursive=TRUE)
copy_tree("rust/src",file.path(root,"inst/rust/src"))
copy_tree("rust/spatial/src",file.path(root,"inst/rust/spatial/src"))
file.copy(c("rust/Cargo.toml","rust/Cargo.lock"),file.path(root,"inst/rust"))
file.copy("rust/spatial/Cargo.toml",file.path(root,"inst/rust/spatial"))
dir.create(file.path(root,"inst/extdata/human"),recursive=TRUE)
human <- file.path(root,"inst/extdata/human")
source <- "outputs/xen5k_consensus_desc_2f7042e/RUN1_SLIDE2_S7/inputs"
stopifnot(all(file.copy(file.path(source,c("LRDB.tsv","RTDB.tsv")),human)))
stopifnot(file.copy("outputs/xen5k_modelA_region_2f7042e_20261103/TF_names_v_1.01.txt",file.path(human,"TF_names.txt")))
dir.create(file.path(root,"inst/extdata/reference"))
stopifnot(all(file.copy(c("data/CellChat_human.rda","data/KEGG_PPR_human.rda"),file.path(root,"inst/extdata/reference"))))
# Source database equality is checked directly in R, without Python conversion.
lr <- utils::read.delim(file.path(human,"LRDB.tsv"),stringsAsFactors=FALSE,check.names=FALSE)
rt <- utils::read.delim(file.path(human,"RTDB.tsv"),stringsAsFactors=FALSE,check.names=FALSE)
reference <- new.env(); load("data/CellChat_human.rda",envir=reference); load("data/KEGG_PPR_human.rda",envir=reference)
stopifnot(isTRUE(all.equal(lr,as.data.frame(reference$LRDB),check.attributes=FALSE)),
          isTRUE(all.equal(rt,as.data.frame(reference$RTDB),check.attributes=FALSE)))
writeLines(c(paste0("LR rows: ",nrow(lr)),paste0("RT rows: ",nrow(rt)),paste0("TF symbols: ",length(readLines(file.path(human,"TF_names.txt"))))),file.path(root,"DATABASE_COUNTS.txt"))
# Keep builder in archive for exact assembly provenance, not as a runtime requirement.
file.copy("scripts/package_r_workflow.R",file.path(root,"package_r_workflow.R"))
files <- list.files(file.path(root,"inst/extdata"),recursive=TRUE,full.names=TRUE)
sha <- function(f) sub(" .*", "",system2("sha256sum",shQuote(f),stdout=TRUE))
manifest <- data.frame(path=substring(files,nchar(root)+2),bytes=file.info(files)$size,sha256=vapply(files,sha,character(1)))
utils::write.table(manifest,file.path(root,"DATABASE_MANIFEST.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
cat("STAGED",root,"\n")
