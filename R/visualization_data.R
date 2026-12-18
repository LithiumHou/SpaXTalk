# Data accessors that turn workflow outputs into the inputs expected by the plotting
# functions (ported from the original SpaXTalk R package).

.need <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if(length(miss)) stop("Install suggested package(s) for plotting: ",paste(miss,collapse=", "),call.=FALSE)
  invisible(TRUE)
}

# rows = unique(row) (sorted), columns = unique(col) (sorted); missing combinations are NA
.df_mat <- function(df, row, col, value) {
  r <- sort(unique(as.character(df[[row]]))); k <- sort(unique(as.character(df[[col]])))
  m <- matrix(NA_real_,length(r),length(k),dimnames=list(r,k))
  m[cbind(match(as.character(df[[row]]),r),match(as.character(df[[col]]),k))] <- df[[value]]
  m
}

spax_meta <- function(state) {
  m <- .read(file.path(state$inputs,"meta.csv"))
  data.frame(x=m$x*state$unit,y=m$y*state$unit,annotation=as.character(m$annotation),row.names=m$cell)
}

spax_xt <- function(paths, level=c("cell","aggregate","annotation")) {
  level <- match.arg(level)
  if(is.null(paths$paths)) stop("Supply the state returned by spax_paths")
  if(level=="cell") {
    f <- file.path(paths$paths,"cell_paths.csv")
    if(!file.exists(f)) stop("Cell-level paths need spax_paths(..., cellwise=TRUE)")
    return(.read(f))
  }
  d <- .read(file.path(paths$paths,if(level=="aggregate") "all_TF_paths.csv" else "annotation_TF_paths.csv"))
  data.frame(Annotation=d$annotation,Ligand=d$ligand,Receptor=d$receptor,TF=d$tf,Weight=d$weight,
             Fidelity=d$fidelity,Specificity_LR=d$specificity_lr,Specificity_Ligand=d$specificity_ligand,
             LR=d$lr,Pathway=d$pathway,N_active=d$n_active)
}

spax_grn_long <- function(grn, beta_thres=0.005) {
  .nonnegative(beta_thres,"beta_thres")
  cells <- readLines(file.path(grn$inputs,"cells.txt")); edges <- readLines(file.path(grn$core,"grn_names_edge.txt"))
  file <- file.path(grn$core,"grn_beta_values.f64"); n <- length(cells)
  if(file.info(file)$size!=8*n*length(edges)) stop("Binary dimensions do not match names")
  con <- file(file,"rb"); on.exit(close(con))
  maxabs <- 0; for(e in seq_along(edges)) {b <- readBin(con,"double",n=n,size=8,endian="little"); maxabs <- max(maxabs,abs(b[is.finite(b)]))}
  close(con); con <- file(file,"rb")
  out <- vector("list",length(edges))
  for(e in seq_along(edges)) {
    b <- readBin(con,"double",n=n,size=8,endian="little"); keep <- which(is.finite(b) & abs(b)>=beta_thres*maxabs)
    if(length(keep)) out[[e]] <- data.frame(Gene=edges[e],Cell=cells[keep],beta=b[keep])
  }
  d <- do.call(rbind,out)
  d$Receptor <- sub("=.*","",d$Gene); d$TF <- sub(".*=","",d$Gene); d
}

# Sender-resolved CCC with the spax-ccc kernel: C(s->r, L=R) = R_r * w_rs * L_s,
# w_rs proportional to exp(-(d/h)^2) within the radius, row-normalized over senders.
spax_sender_ccc <- function(state, lr=NULL, receivers=NULL) {
  if(is.null(state$core)) stop("Supply a state from spax_ccc or later")
  cells <- readLines(file.path(state$inputs,"cells.txt")); genes <- readLines(file.path(state$inputs,"genes.txt"))
  meta <- spax_meta(state); xy <- as.matrix(meta[cells,c("x","y")])
  lrs <- unique(readLines(file.path(state$core,"ccc_names_lr.txt")))
  lr <- if(is.null(lr)) lrs else intersect(lr,lrs)
  if(!length(lr)) stop("No requested LR pair is among the CCC columns")
  ridx <- if(is.null(receivers)) seq_along(cells) else match(intersect(receivers,cells),cells)
  if(!length(ridx)) stop("No requested receiver found")
  radius <- state$radius_um; h <- state$decay_scale_um
  # neighbour pairs by grid lookup
  bx <- floor(xy[,1]/radius); by <- floor(xy[,2]/radius)
  bins <- split(seq_along(cells),paste(bx,by))
  pr <- list(); k <- 0
  for(dx in -1:1) for(dy in -1:1) {
    key <- paste(bx[ridx]+dx,by[ridx]+dy); hit <- bins[key]; len <- lengths(hit)
    if(!sum(len)) next
    k <- k+1; pr[[k]] <- cbind(r=rep(ridx,len),s=unlist(hit,use.names=FALSE))
  }
  pr <- do.call(rbind,pr)
  d2 <- rowSums((xy[pr[,"r"],,drop=FALSE]-xy[pr[,"s"],,drop=FALSE])^2)
  keep <- d2<=radius^2 & (isTRUE(state$self_neighbor) | pr[,"r"]!=pr[,"s"])
  pr <- pr[keep,,drop=FALSE]; d2 <- d2[keep]
  dmin <- stats::ave(d2,pr[,"r"],FUN=min); w <- exp(-(d2-dmin)/h^2); w <- w/stats::ave(w,pr[,"r"],FUN=sum)
  lig <- sub("=.*","",lr); rec <- sub(".*=","",lr)
  X <- Matrix::readMM(file.path(state$inputs,"exp_data.mtx")); X <- methods::as(X,"CsparseMatrix")
  need <- unique(c(lig,rec)); G <- as.matrix(Matrix::t(X[match(need,genes),,drop=FALSE])); colnames(G) <- need
  out <- lapply(seq_along(lr),function(j) {
    v <- G[pr[,"r"],rec[j]]*w*G[pr[,"s"],lig[j]]; nz <- v>0
    if(!any(nz)) return(NULL)
    data.frame(sender=cells[pr[nz,"s"]],receiver=cells[pr[nz,"r"]],lr=lr[j],value=v[nz])
  })
  do.call(rbind,out)
}

# Original Aggr_CCC_results semantics on the sender-resolved table:
# "Receiver" -> sender x LR, "Sender" -> receiver x LR, "LR" -> sender x receiver.
spax_aggregate_ccc <- function(sender_ccc, flag=c("Receiver","Sender","LR")) {
  flag <- match.arg(flag); d <- sender_ccc
  pick <- switch(flag,Receiver=c("sender","lr"),Sender=c("receiver","lr"),LR=c("sender","receiver"))
  a <- stats::aggregate(d$value,list(d[[pick[1]]],d[[pick[2]]]),sum)
  r <- unique(a[[1]]); k <- unique(a[[2]])
  Matrix::sparseMatrix(i=match(a[[1]],r),j=match(a[[2]],k),x=a[[3]],dims=c(length(r),length(k)),dimnames=list(r,k))
}

# LR x "sender=receiver" matrix for one receiver (input of Plot_Signaling_Radial).
spax_receiver_signals <- function(sender_ccc, receiver) {
  d <- sender_ccc[sender_ccc$receiver==receiver,,drop=FALSE]
  if(!nrow(d)) stop("No incoming signal for this receiver")
  col <- paste(d$sender,d$receiver,sep="="); r <- unique(d$lr); k <- unique(col)
  m <- matrix(0,length(r),length(k),dimnames=list(r,k)); m[cbind(match(d$lr,r),match(col,k))] <- d$value; m
}

# Port of the original Group_signals: k-means spatial groups of receiver cells and summed
# ligand and TF weights per group (input of PlotSpa_Scatterpie).
spax_group_signals <- function(results, meta, features=NULL, groups=NULL, cluster_k=3) {
  if(is.null(features)) features <- unique(results$TF)
  results_filtered <- results[results$TF %in% features,,drop=FALSE]
  cells <- as.character(unique(results_filtered$Cell))
  if(is.null(groups) || !is.list(groups)) {
    meta_used <- meta[cells,c("x","y")]
    km_res <- stats::kmeans(meta_used,centers=cluster_k)
    groups <- split(rownames(meta_used),km_res$cluster)
  }
  group_names <- names(groups) <- paste0("Group",seq_along(groups))
  mylist <- lapply(group_names,function(x) {
    temp <- results_filtered[results_filtered$Cell %in% groups[[x]],,drop=FALSE]
    signal_s <- stats::aggregate(temp$Weight,list(temp$Ligand),sum); colnames(signal_s) <- c("Signal","Value")
    target_s <- stats::aggregate(temp$Weight,list(temp$TF),sum); colnames(target_s) <- c("Target","Value")
    list(Cells=groups[[x]],Signals=signal_s,Targets=target_s)
  })
  names(mylist) <- group_names
  mylist
}
