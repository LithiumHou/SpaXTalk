# Xenium 5K cohort: single-cell, cell-type-stratified interaction analysis for every sample.
# Input: per-sample directories written by the Xenium 5K export (genes.txt, cells.txt,
# exp_data.mtx, meta.csv with x/y in 10 um units, celltypes.csv with CellAnnotation.Level0,
# qc.json with the disease state).
# Usage: Rscript xenium5k_singlecell.R EXPORT_ROOT RESULTS_ROOT ENGINE_DIR [THREADS] [SAMPLE ...]
# Completed stages are reused when the script is rerun with the same RESULTS_ROOT.
library(SpaXTalk)
args <- commandArgs(TRUE); stopifnot(length(args)>=3)
export_root <- normalizePath(args[1]); results <- args[2]; engine <- normalizePath(args[3])
threads <- if(length(args)>=4) as.integer(args[4]) else 16L
samples <- if(length(args)>=5) args[-(1:4)] else sort(basename(list.dirs(export_root,recursive=FALSE)))
cell_types <- c("Epithelium","Fibroblasts","Macrophages")
dir.create(results,recursive=TRUE,showWarnings=FALSE); results <- normalizePath(results)

read_export <- function(dir) {
  genes <- readLines(file.path(dir,"genes.txt")); cells <- readLines(file.path(dir,"cells.txt"))
  m <- methods::as(Matrix::readMM(file.path(dir,"exp_data.mtx")),"CsparseMatrix"); dimnames(m) <- list(genes,cells)
  meta <- utils::read.csv(file.path(dir,"meta.csv"),stringsAsFactors=FALSE)
  ct <- utils::read.csv(file.path(dir,"celltypes.csv"),stringsAsFactors=FALSE)
  stopifnot(identical(meta$cell,cells),identical(ct$cell,cells))
  list(exp_data=m,meta=data.frame(x=meta$x,y=meta$y,celltype=ct$celltype0,row.names=cells))
}

states <- list()
for(s in samples) {
  root <- file.path(results,s); dir.create(root,showWarnings=FALSE)
  qc <- jsonlite::fromJSON(file.path(export_root,s,"qc.json"))
  if(file.exists(file.path(root,"interaction","state.rds"))) {states[[s]] <- readRDS(file.path(root,"interaction","state.rds")); next}
  message(format(Sys.time())," ",s)
  input <- if(file.exists(file.path(root,"inputs","input.rds"))) readRDS(file.path(root,"inputs","input.rds")) else
    spax_prepare(read_export(file.path(export_root,s)),file.path(root,"inputs"),source_unit_um=10,bin_um=0,annotation="celltype")
  # Physical neighbourhood for single cells: 25 um radius, 10 um decay (2.5 and 1 coordinate units).
  ccc <- if(file.exists(file.path(root,"core","state.rds"))) readRDS(file.path(root,"core","state.rds")) else
    spax_ccc(input,file.path(root,"core"),radius_um=25,decay_scale_um=10,engine=engine,threads=threads)
  states[[s]] <- spax_interaction(ccc,cell_types=cell_types,sample=s,condition=qc$disease)
}
cohort_dir <- file.path(results,"cohort")
if(dir.exists(cohort_dir)) cohort_dir <- paste0(cohort_dir,"_",format(Sys.time(),"%Y%m%d_%H%M%S"))
L3 <- spax_cohort(states,cohort_dir)
message("cohort written to ",cohort_dir,": ",nrow(L3)," hypotheses")
# Graded per-cell effects for layer-1 significant pairs and the sample's rows of pooled-significant hypotheses.
for(s in samples) {
  if(dir.exists(file.path(states[[s]]$root,"interaction_effects"))) next
  spax_effects(states[[s]],cohort=L3)
}
