# Original Prepare_data extraction: preferred assay/layer, RNA/counts fallback.
.read_original <- function(object, assay_type, layer_type, x, y, annotation) {
  if (is.character(object) && length(object) == 1L) object <- readRDS(object)
  if (inherits(object, "Seurat")) {
    if (!requireNamespace("SeuratObject", quietly=TRUE)) stop("Install SeuratObject to read Seurat objects")
    assays <- names(object@assays)
    assay <- if (assay_type %in% assays) assay_type else if ("RNA" %in% assays) "RNA" else stop("Requested assay and RNA absent")
    layers <- SeuratObject::Layers(object[[assay]])
    layer <- if (layer_type %in% layers) layer_type else if ("counts" %in% layers) "counts" else stop("Requested layer and counts absent; join split layers first")
    expr <- SeuratObject::GetAssayData(object, assay=assay, layer=layer)
    meta <- object@meta.data
  } else if (is.list(object) && all(c("exp_data", "meta") %in% names(object))) {
    expr <- object$exp_data; meta <- object$meta; assay <- "prepared"; layer <- "raw_counts"
    if (!is.null(object$receiver) && !setequal(object$receiver, colnames(expr)))
      stop("This spatial workflow requires all analysis units as receivers; subset the input first")
  } else stop("Supply a Seurat object, its RDS path, or list(exp_data=gene-by-cell raw counts, meta=metadata)")
  stopifnot(all(c(x,y,annotation) %in% names(meta)))
  if (is.null(rownames(expr)) || is.null(colnames(expr)) || anyDuplicated(rownames(expr)) || anyDuplicated(colnames(expr))) stop("Unique gene and cell names required")
  if (anyDuplicated(rownames(meta)) || !all(colnames(expr) %in% rownames(meta))) stop("Metadata row names must identify expression columns")
  meta <- meta[colnames(expr), c(x,y,annotation),drop=FALSE]; names(meta) <- c("x","y","annotation")
  list(expr=expr, meta=meta, assay=assay, layer=layer)
}

spax_database <- function(species=c("human","mouse")) {
  species <- match.arg(species)
  p <- system.file("extdata", species, package="SpaXTalk")
  if (!nzchar(p)) stop("Bundled database missing: ", species)
  list(lr=file.path(p,"LRDB.tsv"), rt=file.path(p,"RTDB.tsv"), tf=file.path(p,"TF_names.txt"))
}

spax_prepare <- function(object, out, source_unit_um, bin_um=40,
                         mode=c("sum","mean","normalized"), log1p=FALSE,
                         assay_type="RNA", layer_type="counts", x="x", y="y",
                         annotation="annotation", regions=NULL, database=spax_database()) {
  .positive(source_unit_um,"source_unit_um"); .nonnegative(bin_um,"bin_um")
  mode <- match.arg(mode); stopifnot(is.logical(log1p), length(log1p)==1, !is.na(log1p))
  raw <- .read_original(object,assay_type,layer_type,x,y,annotation)
  m <- methods::as(methods::as(raw$expr,"CsparseMatrix"),"dMatrix")
  if (any(!is.finite(m@x)) || any(m@x<0) || any(abs(m@x-round(m@x))>1e-8)) stop("Finite nonnegative RAW counts required")
  if (anyNA(raw$meta) || !is.numeric(raw$meta$x) || !is.numeric(raw$meta$y)) stop("Coordinates must be numeric and annotation cannot be missing")
  if (any(grepl("[\r\n]",as.character(raw$meta$annotation)))) stop("Annotation cannot contain newlines")
  xy <- as.matrix(raw$meta[,c("x","y")])*source_unit_um
  if (any(!is.finite(xy))) stop("Coordinates must be finite")
  genes <- rownames(m); cells <- colnames(m)
  if (any(grepl("[\r\n=]", c(genes,cells)))) stop("Gene/cell names cannot contain newline or =")
  if (length(cells)<2 || length(genes)<1) stop("Insufficient input dimensions")
  if (bin_um==0) {
    group <- seq_along(cells); ids <- cells; centers <- xy; unit <- source_unit_um
  } else {
    key <- floor(xy/bin_um); keys <- unique(data.frame(x=key[,1],y=key[,2])); keys <- keys[order(keys$x,keys$y),]
    group <- match(paste(key[,1],key[,2]),paste(keys$x,keys$y))
    ids <- paste0("B",seq_len(nrow(keys))-1L); centers <- (as.matrix(keys)+0.5)*bin_um; unit <- bin_um
  }
  n <- length(ids); sizes <- tabulate(group,n)
  membership <- Matrix::sparseMatrix(i=seq_along(group),j=group,x=1,dims=c(length(group),n))
  totals <- Matrix::colSums(m)
  if (mode=="normalized") {
    if (any(totals==0)) stop("Zero-total cells must be removed before normalized mode")
    m <- m %*% Matrix::Diagonal(x=1e4/totals)
    if (log1p) m@x <- base::log1p(m@x)
  }
  aggregated <- m %*% membership
  if (mode!="sum") aggregated <- aggregated %*% Matrix::Diagonal(x=1/sizes)
  if (log1p && mode!="normalized") aggregated@x <- base::log1p(aggregated@x)
  majority <- function(labels) {
    labels <- as.character(labels); lev <- sort(unique(labels))
    code <- match(labels,lev)
    composition <- as.matrix(Matrix::sparseMatrix(i=group,j=code,x=1,dims=c(n,length(lev))))
    list(labels=lev[max.col(composition,ties.method="first")], levels=lev, counts=composition)
  }
  ann <- majority(raw$meta$annotation)
  region <- NULL
  if (!is.null(regions)) {
    if (is.null(names(regions)) || anyDuplicated(names(regions)) || !all(cells %in% names(regions)) || anyNA(regions[cells])) stop("regions must be a named cell-to-region vector")
    region <- majority(regions[cells])$labels
  }
  if (dir.exists(out)) stop("Refusing to overwrite existing input directory: ",out)
  for (f in c("lr","rt","tf")) if (!file.exists(database[[f]])) stop("Missing database file: ",f)
  lr <- utils::read.delim(database$lr,check.names=FALSE); rt <- utils::read.delim(database$rt,check.names=FALSE)
  if (!identical(names(lr)[1:4],c("From","To","Pathway","LR"))) stop("LRDB columns must start From, To, Pathway, LR")
  if (!identical(names(rt)[1:3],c("From","To","PPR")) || !all(c("Pathway","Category","Subcategory") %in% names(rt))) stop("RTDB requires From, To, PPR, Pathway, Category, Subcategory")
  dir.create(out,recursive=TRUE); out <- normalizePath(out)
  Matrix::writeMM(methods::as(aggregated,"generalMatrix"),file.path(out,"exp_data.mtx"))
  writeLines(genes,file.path(out,"genes.txt")); writeLines(ids,file.path(out,"cells.txt"))
  .csv(data.frame(cell=ids,x=centers[,1]/unit,y=centers[,2]/unit,annotation=ann$labels),file.path(out,"meta.csv"))
  .csv(data.frame(cell=ids,celltype0=ann$labels),file.path(out,"celltypes.csv"))
  .csv(data.frame(cell=cells,bin=ids[group]),file.path(out,"cell_to_bin.csv"))
  .csv(data.frame(cell=cells,x=xy[,1],y=xy[,2],annotation=as.character(raw$meta$annotation)),file.path(out,"source_cells_um.csv"))
  cov <- data.frame(cell=ids,n_cells=sizes,total_counts=as.numeric(totals %*% membership))
  for (j in seq_along(ann$levels)) cov[[paste0("fraction:",ann$levels[j])]] <- ann$counts[,j]/sizes
  .csv(cov,file.path(out,"covariates.csv"))
  if (!is.null(region)) .csv(data.frame(cell=ids,region=region),file.path(out,"regions.csv"))
  for (f in c("lr","rt","tf")) file.copy(database[[f]],file.path(out,c(lr="LRDB.tsv",rt="RTDB.tsv",tf="TF_names.txt")[[f]]))
  cfg <- list(n=n,cells_before=length(cells),bin_size_um=bin_um,coord_unit_um=unit,
              source_unit_um=source_unit_um,expression_mode=mode,log1p=log1p,
              normalization_scale=1e4,assay=raw$assay,layer=raw$layer,
              database_md5=as.list(unname(tools::md5sum(unlist(database[c("lr","rt","tf")])))))
  jsonlite::write_json(cfg,file.path(out,"qc.json"),auto_unbox=TRUE,pretty=TRUE)
  state <- list(inputs=out,unit=unit,qc=cfg); class(state) <- "spax_input"
  saveRDS(state,file.path(out,"input.rds")); state
}
