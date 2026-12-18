# Visualization of the cell-type-stratified interaction analysis (spax_interaction / spax_effects).

# Plot label: arrows and a times sign in UTF-8 sessions (tables keep the ASCII form of .pair_label).
.pretty_label <- function(x) {
  if(!isTRUE(l10n_info()[["UTF-8"]])) return(x)
  gsub("->","\u2192",gsub(") x (",") \u00d7 (",x,fixed=TRUE),fixed=TRUE)
}

# Per-cell effects of one pair with coordinates (um); non-coactive cells of the type have log_effect 0.
spax_effect_cells <- function(effects, cell_type, tf, lr1, lr2, all_cells=TRUE) {
  if(is.null(effects$interaction_effects)) stop("Supply the state returned by spax_effects")
  f <- file.path(effects$interaction_effects,"effect_cells.csv")
  if(!file.exists(f)) stop("No effects computed for this sample")
  d <- .read(f); d <- d[d$cell_type==cell_type & d$tf==tf & d$lr1==lr1 & d$lr2==lr2,,drop=FALSE]
  if(!nrow(d)) stop("Pair not found in effect_cells.csv")
  m <- spax_meta(effects)
  if(all_cells) {
    cells <- rownames(m)[m$annotation==cell_type]
    out <- data.frame(cell=cells,coactive=cells %in% d$cell,s1=0,s2=0,log_effect=0)
    i <- match(d$cell,cells); out$s1[i] <- d$s1; out$s2[i] <- d$s2; out$log_effect[i] <- d$log_effect
  } else out <- data.frame(cell=d$cell,coactive=TRUE,s1=d$s1,s2=d$s2,log_effect=d$log_effect)
  out$effect <- exp(out$log_effect)
  cbind(out,m[out$cell,c("x","y")])
}

# Volcano of the distinct, stable hypotheses of one sample; colour = receiver cell type.
# y = "p": uncorrected LRT p with the p = q line (dashed) and the BH cut-off (dotted);
# y = "q": BH q with the q line. Outlined: the `highlight` most significant BH-significant pairs,
# split evenly between negative and positive g. Designed for 60 x 62 mm.
Plot_InteractionVolcano <- function(interaction, y=c("p","q"), q=0.05, highlight=12, colors=NULL,
                                    base_size=8, base_family="sans", legend_title="Receiver cell type") {
  .need("ggplot2"); y <- match.arg(y)
  dir <- if(is.character(interaction)) interaction else interaction$interaction
  if(is.null(dir) || !file.exists(file.path(dir,"interaction_results.csv"))) stop("Supply a spax_interaction state or its directory")
  d <- .read(file.path(dir,"interaction_results.csv"))
  d <- d[!d$is_duplicate & !d$unstable,,drop=FALSE]
  if(!nrow(d)) stop("No stable tested hypotheses in this sample")
  ty <- .read(file.path(dir,"types.csv")); types <- ty$cell_type[ty$status=="ok"]
  d$type <- factor(d$cell_type,levels=types)
  if(is.null(colors)) colors <- c("#B5525C","#5B7DB1","#6A9F6E","#9C7AB0","#C89B4B","#4F9A9A","#8C6D46")
  if(length(colors)<length(types)) colors <- grDevices::colorRampPalette(colors)(length(types))
  if(is.null(names(colors))) colors <- stats::setNames(colors[seq_along(types)],types)
  d$nl <- -log10(pmax(if(y=="p") d$p_lrt else d$q_lrt,1e-300))
  d$hit <- if(y=="p") d$p_lrt<q else d$significant
  s <- d[d$significant,,drop=FALSE]; s <- s[order(s$q_lrt),,drop=FALSE]
  k <- ceiling(highlight/2)
  top <- utils::head(rbind(utils::head(s[s$g_mle<0,,drop=FALSE],k),utils::head(s[s$g_mle>0,,drop=FALSE],k)),highlight)
  d$shown <- paste(d$cell_type,d$label) %in% paste(top$cell_type,top$label)
  bh <- if(nrow(s)) -log10(max(s$p_lrt)) else NA_real_
  xr <- range(d$g_mle); pad <- diff(xr)*0.04; xl <- c(xr[1]-pad,xr[2]+pad); ymax <- max(d$nl)*1.05
  if(y=="p" && is.finite(bh) && bh>ymax*0.85) ymax <- bh*1.18
  up <- d$nl>ymax*0.5; right <- sum(up & d$g_mle>mean(xl))<=sum(up & d$g_mle<mean(xl))
  small <- base_size*7/8
  lab <- function(yy,txt) ggplot2::annotate("label",x=if(right) xl[1]+pad else xl[2]-pad,y=yy,label=txt,
    hjust=if(right) 0 else 1,vjust=-0.5,size=small/ggplot2::.pt,family=base_family,colour="grey35",
    fill="white",border.colour=NA,label.padding=grid::unit(0.3,"mm"))
  p <- ggplot2::ggplot(d,ggplot2::aes(g_mle,nl)) +
    ggplot2::geom_hline(yintercept=-log10(q),linetype=2,linewidth=0.3,colour="grey45") +
    (if(y=="p" && is.finite(bh)) ggplot2::geom_hline(yintercept=bh,linetype=3,linewidth=0.3,colour="grey45")) +
    ggplot2::geom_vline(xintercept=0,linewidth=0.3,colour="grey70") +
    ggplot2::geom_point(data=d[!d$hit,],ggplot2::aes(colour=type),size=0.45,alpha=0.3,stroke=0) +
    ggplot2::geom_point(data=d[d$hit & !d$shown,],ggplot2::aes(colour=type),size=if(y=="p") 0.8 else 1.1) +
    ggplot2::geom_point(data=d[d$shown,],ggplot2::aes(fill=type),shape=21,colour="black",size=1.3,stroke=0.3) +
    lab(-log10(q),sprintf("%s = %.2f",y,q)) +
    (if(y=="p" && is.finite(bh)) lab(bh,sprintf("BH q = %.2f",q))) +
    ggplot2::scale_colour_manual(values=colors,name=legend_title,drop=FALSE) +
    ggplot2::scale_fill_manual(values=colors,guide="none",drop=FALSE) +
    ggplot2::scale_x_continuous(limits=xl,expand=c(0,0)) +
    ggplot2::scale_y_continuous(limits=c(0,ymax),expand=ggplot2::expansion(mult=c(0.02,0))) +
    ggplot2::guides(colour=ggplot2::guide_legend(override.aes=list(size=1.5,alpha=1),ncol=1)) +
    ggplot2::labs(x=expression("Interaction coefficient"~italic(g)),y=if(y=="p") "-log10 p (LRT)" else "-log10 q (LRT, BH)") +
    ggplot2::theme_classic(base_size=base_size,base_family=base_family) +
    ggplot2::theme(axis.line=ggplot2::element_line(linewidth=0.35,colour="black"),
      axis.ticks=ggplot2::element_line(linewidth=0.35,colour="black"),
      axis.text=ggplot2::element_text(colour="black",size=small),
      legend.title=ggplot2::element_text(size=base_size*15/16),legend.text=ggplot2::element_text(size=small),
      legend.key.size=grid::unit(3,"mm"),panel.grid=ggplot2::element_blank(),
      legend.position="inside",legend.position.inside=if(right) c(0.98,0.98) else c(0.02,0.98),
      legend.justification=if(right) c(1,1) else c(0,1),
      legend.background=ggplot2::element_rect(fill="white",colour="black",linewidth=0.3),
      legend.margin=ggplot2::margin(1.2,1.5,1.2,1.2,"mm"),legend.key=ggplot2::element_blank(),
      legend.key.spacing.y=grid::unit(0.4,"mm"))
  p
}

# TF-hub chord diagram of the significant pairs of one sample. Inner ring: one segment per channel
# (ligand -> receptor), labelled by the ligand; outer band: the receptor of the channels beneath it;
# the 12 o'clock gap carries the ring titles. Each pair is a chord between its two channels that
# passes through the hub of its TF (rounded V, separate lanes per chord at the hub); chord colour
# and opacity = g. `max_pairs` keeps the most significant pairs. Designed for 89 x 92 mm.
Plot_InteractionChord <- function(interaction, max_pairs=NULL, colors=NULL, base_size=8, base_family="sans",
                                  gap_top=0.5) {
  .need("ggplot2")
  dir <- if(is.character(interaction)) interaction else interaction$interaction
  if(is.null(dir) || !file.exists(file.path(dir,"significant.csv"))) stop("Supply a spax_interaction state or its directory")
  s <- .read(file.path(dir,"significant.csv"))
  if(!nrow(s)) stop("No significant pairs in this sample")
  s <- s[order(s$q_lrt),,drop=FALSE]
  if(!is.null(max_pairs)) s <- utils::head(s,max_pairs)
  fs <- function(pt) pt*base_size/8/ggplot2::.pt
  ch <- unique(c(s$lr1,s$lr2)); lig <- sub("=.*","",ch); rec <- sub(".*=","",ch)
  rec_ord <- names(sort(table(rec),decreasing=TRUE))
  o <- order(match(rec,rec_ord),lig); ch <- ch[o]; lig <- lig[o]; rec <- rec[o]; n <- length(ch)
  gap_rec <- 0.06; grp <- match(rec,rec_ord)
  step <- (2*pi-gap_top-(length(rec_ord)-1)*gap_rec)/n
  start <- gap_top/2+cumsum(c(0,rep(step,n-1)))+(grp-1)*gap_rec; mid <- start+step/2
  ang <- function(t) pi/2-t                       # clockwise from 12 o'clock
  xy <- function(r,t) cbind(x=r*cos(ang(t)),y=r*sin(ang(t)))
  # chord endpoints: slots within each channel segment, ordered by the partner's position
  s$k1 <- match(s$lr1,ch); s$k2 <- match(s$lr2,ch)
  uses <- split(c(seq_len(nrow(s)),seq_len(nrow(s))),c(s$k1,s$k2))
  slot_t <- matrix(NA_real_,nrow(s),2)
  for(k in names(uses)) {
    rows <- uses[[k]]; kk <- as.integer(k)
    partner <- ifelse(s$k1[rows]==kk,s$k2[rows],s$k1[rows])
    rows <- rows[order(-((mid[partner]-mid[kk])%%(2*pi)))]
    ts <- start[kk]+step*(seq_along(rows)-0.5)/length(rows)
    for(j in seq_along(rows)) { i <- rows[j]; slot_t[i,if(s$k1[i]==kk && is.na(slot_t[i,1])) 1 else 2] <- ts[j] }
  }
  # TF hubs: towards the circular mean of their channels, then pushed apart by label width
  tfs <- names(sort(table(s$tf),decreasing=TRUE))
  hub <- t(vapply(tfs,function(tf) {
    v <- colMeans(xy(1,c(slot_t[s$tf==tf,1],slot_t[s$tf==tf,2]))); r <- sqrt(sum(v^2))
    v/max(r,1e-9)*(0.1+0.5*r)
  },numeric(2)))
  colnames(hub) <- c("x","y")
  if(length(tfs)>1) for(it in 1:300) for(a in seq_along(tfs)) for(b in seq_along(tfs)) if(a<b) {
    need <- 0.06*(nchar(tfs[a])+nchar(tfs[b]))/2+0.34
    dvs <- (hub[a,]-hub[b,])*c(1,2); dd <- sqrt(sum(dvs^2))
    if(dd<need) { u <- if(dd>1e-6) dvs/dd else c(1,0); u <- u/sqrt(sum(u^2))
      hub[a,] <- hub[a,]+u*(need-dd)/2; hub[b,] <- hub[b,]-u*(need-dd)/2 }
  }
  bez <- function(p0,p1,p2,p3,m=40) { t <- seq(0,1,length.out=m)
    outer((1-t)^3,p0)+outer(3*(1-t)^2*t,p1)+outer(3*(1-t)*t^2,p2)+outer(t^3,p3) }
  A <- xy(1,slot_t[,1]); B <- xy(1,slot_t[,2])
  dirs <- (B-A)/sqrt(rowSums((B-A)^2))
  side <- rowSums(((A+B)/2-hub[s$tf,,drop=FALSE])*cbind(-dirs[,2],dirs[,1]))
  lane <- numeric(nrow(s))
  for(tf in tfs) { ii <- which(s$tf==tf); lane[ii] <- (rank(side[ii],ties.method="first")-(length(ii)+1)/2)*0.009 }
  hub_r <- vapply(tfs,function(tf) max(abs(lane[s$tf==tf]))+0.03,numeric(1))
  chords <- do.call(rbind,lapply(seq_len(nrow(s)),function(i) {
    u <- dirs[i,]; H <- hub[s$tf[i],]+c(-u[2],u[1])*lane[i]; a <- A[i,]; b <- B[i,]
    p <- rbind(bez(a,a+(H-a)*0.35,H-u*0.05,H),bez(H,H+u*0.05,b+(H-b)*0.35,b)[-1,])
    data.frame(id=i,x=p[,1],y=p[,2],g=s$g_mle[i])
  }))
  # each chord: white halo then the coloured line, weakest first
  chord_layers <- unlist(lapply(order(abs(s$g_mle)),function(i) list(
    ggplot2::geom_path(data=chords[chords$id==i,],ggplot2::aes(x,y),colour="white",linewidth=1.2,lineend="round"),
    ggplot2::geom_path(data=chords[chords$id==i,],ggplot2::aes(x,y,colour=g,alpha=abs(g)),linewidth=0.5,lineend="round"))),
    recursive=FALSE)
  circle <- function(cx,cy,r) { t <- seq(0,2*pi,length.out=60); data.frame(x=cx+r*cos(t),y=cy+r*sin(t)) }
  hub_disk <- do.call(rbind,lapply(tfs,function(tf) data.frame(circle(hub[tf,1],hub[tf,2],hub_r[tf]),tf=tf)))
  hub_lab <- data.frame(x=hub[,1],y=hub[,2]+hub_r+0.065,tf=tfs)
  arc <- function(t1,t2,r1,r2) { t <- seq(t1,t2,length.out=30); rbind(xy(r2,t),xy(r1,rev(t))) }
  ring_ch <- do.call(rbind,lapply(seq_len(n),function(k) data.frame(arc(start[k],start[k]+step*0.96,1.02,1.08),k=k,rec=rec[k])))
  band <- do.call(rbind,lapply(rec_ord,function(r) { k <- which(rec==r)
    data.frame(arc(start[min(k)],start[max(k)]+step*0.96,1.50,1.56),rec=r) }))
  if(is.null(colors)) colors <- c("#7A8FB8","#B98C6E","#8FA97A","#B07A9C","#7AA8A8","#A8A07A","#9A8AB8","#B8A07A")
  if(length(colors)<length(rec_ord)) colors <- grDevices::colorRampPalette(colors)(length(rec_ord))
  if(is.null(names(colors))) colors <- stats::setNames(colors[seq_along(rec_ord)],rec_ord)
  lab_lig <- data.frame(xy(1.12,mid),lab=lig,angle=(ang(mid)*180/pi)%%360)
  lab_lig$flip <- lab_lig$angle>90 & lab_lig$angle<270
  lab_lig$angle <- ifelse(lab_lig$flip,lab_lig$angle-180,lab_lig$angle)
  lab_rec <- do.call(rbind,lapply(rec_ord,function(r) { t <- mean(mid[rec==r]); a <- (ang(t)*180/pi)%%360
    data.frame(xy(1.64,t),lab=r,angle=a-90+ifelse(a>0 & a<180,0,180)) }))
  gl <- max(abs(s$g_mle)); br <- pretty(c(-gl,gl),3); br <- br[abs(br)<=gl]
  ggplot2::ggplot() +
    ggplot2::geom_polygon(data=hub_disk,ggplot2::aes(x,y,group=tf),fill="grey90",colour=NA) +
    chord_layers +
    ggplot2::geom_polygon(data=ring_ch,ggplot2::aes(x,y,group=k,fill=rec),colour=NA) +
    ggplot2::geom_polygon(data=band,ggplot2::aes(x,y,group=rec,fill=rec),colour=NA) +
    ggplot2::geom_text(data=lab_lig,ggplot2::aes(x,y,label=lab,angle=angle,hjust=ifelse(flip,1,0)),size=fs(6.2),family=base_family) +
    ggplot2::geom_text(data=lab_rec,ggplot2::aes(x,y,label=lab,angle=angle),size=fs(7),family=base_family,fontface="bold") +
    ggplot2::geom_label(data=hub_lab,ggplot2::aes(x,y,label=tf),size=fs(6.5),family=base_family,fontface="bold.italic",
                        fill="white",border.colour=NA,label.padding=grid::unit(0.25,"mm")) +
    ggplot2::annotate("text",x=0,y=1.53,label="Receptor",size=fs(6.2),family=base_family,colour="grey35") +
    ggplot2::annotate("text",x=0,y=1.05,label="Ligand",size=fs(6.2),family=base_family,colour="grey35") +
    ggplot2::scale_colour_gradient2(low="#2166AC",mid="grey85",high="#B2182B",midpoint=0,limits=c(-gl,gl),breaks=br,
                                    name=expression("Interaction"~italic(g))) +
    ggplot2::scale_alpha_continuous(range=c(0.45,0.95),guide="none") +
    ggplot2::scale_fill_manual(values=colors,guide="none") +
    ggplot2::coord_equal(xlim=c(-1.76,1.76),ylim=c(-1.76,1.76),expand=FALSE,clip="off") +
    ggplot2::theme_void(base_size=base_size,base_family=base_family) +
    ggplot2::guides(colour=ggplot2::guide_colourbar(direction="horizontal",title.position="top",title.hjust=0.5)) +
    ggplot2::theme(legend.position="bottom",legend.key.height=grid::unit(1.5,"mm"),legend.key.width=grid::unit(4,"mm"),
                   legend.margin=ggplot2::margin(0,0,0,0),plot.margin=ggplot2::margin(2,2,2,2,"mm"),
                   legend.title=ggplot2::element_text(size=base_size*7/8),legend.text=ggplot2::element_text(size=base_size*6.5/8))
}

# Cells of one pair for the effect, TF and tissue maps: spax_effect_cells() plus the TF's expression,
# log1p(counts per 10,000), and the log2 effect. Tall sections are rotated 90 degrees clockwise
# for display when rotate = "auto" (orientation carries no meaning). Attributes keep the pair label
# and g so that the maps can be titled consistently; attribute cells_all holds every cell of the
# sample (display coordinates, annotation, counts of the two ligands) for the tissue and source maps,
# ligand_share the share of each ligand's counts by annotation. Columns score1/score2: graded scores
# of the two channels for every receiver cell (needed by the signal map).
spax_effect_map_data <- function(effects, cell_type, tf, lr1, lr2, rotate=c("auto","none","clockwise")) {
  rotate <- match.arg(rotate)
  d <- spax_effect_cells(effects, cell_type, tf, lr1, lr2)
  genes <- readLines(file.path(effects$inputs,"genes.txt")); cells <- readLines(file.path(effects$inputs,"cells.txt"))
  m <- Matrix::readMM(file.path(effects$inputs,"exp_data.mtx"))
  if(!tf %in% genes) stop("TF not found in genes.txt: ",tf)
  tot <- Matrix::colSums(m); j <- match(d$cell,cells)
  d$tf_expr <- log1p(as.numeric(m[match(tf,genes),j])/tot[j]*1e4)
  d$l2 <- d$log_effect/log(2)
  m_all <- spax_meta(effects)
  ligs <- intersect(unique(sub("=.*","",c(lr1,lr2))),genes)
  lig_share <- do.call(rbind,lapply(ligs,function(L) {
    v <- tapply(as.numeric(m[match(L,genes),match(rownames(m_all),cells)]),m_all$annotation,sum)
    data.frame(ligand=L,cell_type=names(v),share=as.numeric(v)/sum(v))
  }))
  # graded scores of both channels for every receiver cell (as in spax-interaction --effects): percentile
  # rank of CCC among the type's active units, 0 if inactive; CCC columns streamed from ccc_values.f64
  lr <- readLines(file.path(effects$core,"ccc_names_lr.txt")); k <- match(c(lr1,lr2),lr)
  if(anyNA(k)) stop("Channel not found in ccc_names_lr.txt")
  ccc2 <- .ccc_columns(file.path(effects$core,"ccc_values.f64"),length(cells),length(lr),k)
  iu <- which(m_all$annotation==cell_type & tot[match(rownames(m_all),cells)]>0)
  ju <- match(rownames(m_all)[iu],cells)
  for(q in 1:2) {
    col <- ccc2[ju,q]; a <- col>0 & col>=0.01*stats::quantile(col,0.95,names=FALSE)
    sc <- numeric(length(col)); sc[a] <- rank(col[a])/sum(a)
    d[[paste0("score",q)]] <- sc[match(d$cell,rownames(m_all)[iu])]
    d[[paste0("score",q)]][is.na(d[[paste0("score",q)]])] <- 0
  }
  lig <- sub("=.*","",c(lr1,lr2))
  lig_cnt <- vapply(lig,function(L) if(L %in% genes) as.numeric(m[match(L,genes),match(rownames(m_all),cells)]) else rep(0,nrow(m_all)),numeric(nrow(m_all)))
  rot <- rotate=="clockwise" || (rotate=="auto" && diff(range(d$y))>1.3*diff(range(d$x)))
  if(rot) { x0 <- d$x; d$x <- d$y; d$y <- -x0 }
  m <- spax_meta(effects)                         # all cells, for the tissue map
  if(rot) { x0 <- m$x; m$x <- m$y; m$y <- -x0 }
  e <- .read(file.path(effects$interaction_effects,"effects.csv"))
  e <- e[e$cell_type==cell_type & e$tf==tf & e$lr1==lr1 & e$lr2==lr2,,drop=FALSE]
  attr(d,"label") <- .pair_label(lr1,lr2,tf); attr(d,"tf") <- tf
  attr(d,"g") <- if(nrow(e)) e$g_graded[1] else NA_real_; attr(d,"rotated") <- rot
  attr(d,"cells_all") <- data.frame(x=m$x,y=m$y,annotation=m$annotation,cell=rownames(m),lig1=lig_cnt[,1],lig2=lig_cnt[,2])
  attr(d,"ligand_share") <- lig_share; attr(d,"ligands") <- lig; attr(d,"cell_type") <- cell_type
  attr(d,"channels") <- c(lr1,lr2)
  attr(d,"neighbourhood") <- c(radius_um=effects$radius_um,decay_scale_um=effects$decay_scale_um)
  d
}

# Two columns of the row-major receiver x LR CCC binary, read in row chunks.
.ccc_columns <- function(file, n, nlr, cols, chunk=20000L) {
  out <- matrix(0,n,length(cols)); con <- file(file,"rb"); on.exit(close(con)); r0 <- 0L
  while(r0<n) { nr <- min(chunk,n-r0); v <- readBin(con,"double",nr*nlr,size=8)
    out[r0+seq_len(nr),] <- matrix(v,nr,nlr,byrow=TRUE)[,cols,drop=FALSE]; r0 <- r0+nr }
  out
}

.map_theme <- function(base_size, base_family) {
  # legend inside a fixed right margin, so the effect and TF maps get the same panel size and scale
  ggplot2::theme_void(base_size=base_size,base_family=base_family) +
    ggplot2::theme(plot.title=ggplot2::element_text(size=base_size+1),legend.position="inside",
      legend.position.inside=c(1.03,0.5),legend.justification=c(0,0.5),
      legend.title=ggplot2::element_text(size=base_size,margin=ggplot2::margin(b=2.5,unit="mm")),
      legend.text=ggplot2::element_text(size=base_size-0.5),
      legend.key.height=grid::unit(5,"mm"),legend.key.width=grid::unit(2,"mm"),
      plot.margin=ggplot2::margin(2,26,2,2,"mm"))
}

.scale_bar <- function(d, base_size, base_family) {
  xr <- range(d$x); yr <- range(d$y); w <- diff(xr)/5
  sb <- 10^floor(log10(w)); sb <- sb*c(1,2,5)[max(which(sb*c(1,2,5)<=w))]
  sbx <- xr[2]-sb; sby <- yr[1]-diff(yr)*0.04
  list(ggplot2::annotate("segment",x=sbx,xend=sbx+sb,y=sby,yend=sby,linewidth=0.6),
       ggplot2::annotate("text",x=sbx+sb/2,y=sby,label=paste(sb,"\u00b5m"),vjust=1.5,
                         size=(base_size-0.5)/ggplot2::.pt,family=base_family))
}

.map_size <- function(d, width_mm=120) c(width=width_mm,height=width_mm*0.8*diff(range(d$y))/diff(range(d$x))+13.97)

# Displayed extent (display coordinates, um): xlim / ylim when given, otherwise the range of d, or the
# trim .. 1 - trim quantiles of it (drops a few stray units far from the section).
.map_extent <- function(d, xlim=NULL, ylim=NULL, trim=0) {
  if(!is.numeric(trim) || length(trim)!=1 || trim<0 || trim>=0.5) stop("trim must be in [0, 0.5)")
  q <- function(v) if(trim>0) stats::quantile(v,c(trim,1-trim),names=FALSE) else range(v)
  if(!is.null(xlim) && length(xlim)!=2) stop("xlim must have length 2")
  if(!is.null(ylim) && length(ylim)!=2) stop("ylim must have length 2")
  list(x=if(is.null(xlim)) q(d$x) else sort(xlim),y=if(is.null(ylim)) q(d$y) else sort(ylim))
}
.in_extent <- function(d, e) d$x>=e$x[1] & d$x<=e$x[2] & d$y>=e$y[1] & d$y<=e$y[2]
# Row subset that keeps the spax_effect_map_data attributes (label, tf, g, cells_all, ...).
.subset_keep <- function(d, i) {
  a <- attributes(d); r <- d[i,,drop=FALSE]
  for(n in setdiff(names(a),c("names","row.names","class"))) attr(r,n) <- a[[n]]
  r
}

# Per-cell crosstalk effect: coactive cells coloured by log2 exp(g * s1 * s2) (yellow weak, blue
# strong when all effects share a sign; blue-red otherwise), other cells of the type in light grey.
# pt_size / bg_size / bg_colour: coactive and other receiver points; xlim, ylim, trim: displayed extent
# (see .map_extent); width_mm: figure width used for the size_mm attribute.
Plot_InteractionEffectMap <- function(data, base_size=9, base_family="sans", pt_size=0.45, title=NULL,
                                      bg_size=pt_size*0.4, bg_colour="grey88", xlim=NULL, ylim=NULL, trim=0, width_mm=120) {
  .need("ggplot2")
  e <- .map_extent(data,xlim,ylim,trim); data <- .subset_keep(data,.in_extent(data,e)); ex <- data.frame(x=e$x,y=e$y)
  co <- data[data$coactive,,drop=FALSE]; co <- co[order(abs(co$l2)),,drop=FALSE]; lim <- max(abs(co$l2))
  neg <- all(co$l2<=0); pos <- all(co$l2>=0)
  sc <- if(neg || pos) ggplot2::scale_colour_gradientn(colours=if(neg) c("blue","yellow") else c("yellow","blue"),
                                                      limits=if(neg) c(-lim,0) else c(0,lim),name="Effect\n(log2 FC)") else
    ggplot2::scale_colour_gradient2(low="#2166AC",mid="#F2F2F2",high="#B2182B",midpoint=0,limits=c(-lim,lim),name="Effect\n(log2 FC)")
  if(is.null(title)) title <- sprintf("%s  (g = %.2f)",.pretty_label(attr(data,"label")),attr(data,"g"))
  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data=data[!data$coactive,],ggplot2::aes(x,y),colour=bg_colour,size=bg_size,stroke=0) +
    ggplot2::geom_point(data=co,ggplot2::aes(x,y,colour=l2),size=pt_size,stroke=0) +
    .scale_bar(ex,base_size,base_family) + sc +
    ggplot2::coord_equal(xlim=e$x,ylim=e$y,clip="off") +
    ggplot2::labs(title=title) + .map_theme(base_size,base_family)
  attr(p,"size_mm") <- .map_size(ex,width_mm); p
}

# Expression of the pair's TF in the same cells, orientation and extent as the effect map
# (same extent and point arguments as Plot_InteractionEffectMap).
Plot_InteractionTFMap <- function(data, base_size=9, base_family="sans", pt_size=0.45, title=NULL,
                                  bg_size=pt_size*0.4, bg_colour="grey88", xlim=NULL, ylim=NULL, trim=0, width_mm=120) {
  .need("ggplot2")
  e <- .map_extent(data,xlim,ylim,trim); data <- .subset_keep(data,.in_extent(data,e)); ex <- data.frame(x=e$x,y=e$y)
  tf <- attr(data,"tf"); de <- data[order(data$tf_expr),,drop=FALSE]
  if(is.null(title)) title <- paste(tf,"expression")
  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data=de[de$tf_expr==0,],ggplot2::aes(x,y),colour=bg_colour,size=bg_size,stroke=0) +
    ggplot2::geom_point(data=de[de$tf_expr>0,],ggplot2::aes(x,y,colour=tf_expr),size=pt_size,stroke=0) +
    ggplot2::scale_colour_gradientn(colours=c("#C7E9C0","#41AB5D","#00441B"),name=paste0(tf,"\nlog1p(CP10k)")) +
    .scale_bar(ex,base_size,base_family) +
    ggplot2::coord_equal(xlim=e$x,ylim=e$y,clip="off") +
    ggplot2::labs(title=title) + .map_theme(base_size,base_family)
  attr(p,"size_mm") <- .map_size(ex,width_mm); p
}

# Default grouping of annotations into tissue compartments for Plot_InteractionTissueMap.
.default_compartments <- list(Epithelium="Epithelium",Stroma=c("Fibroblasts","Pericytes","Muscularis"),
  Vascular=c("Endothelium","Lymphatics"),Lymphoid=c("T-Cells","B-Cells","Plasma"),
  Myeloid=c("Macrophages","DCs","Mast","Neutrophils"),Neural=c("Glia","Neurons"))

# Per-cell effect on a faint tissue background: every cell of the sample coloured by compartment
# (annotations grouped by `groups`; NULL keeps the annotations), coactive receiver cells coloured
# by the effect on top. Background colours avoid the yellow-purple-blue of the effect scale.
# bg_size / bg_alpha: background (all cells) points; xlim, ylim, trim, width_mm as in Plot_InteractionEffectMap
# (trim is applied to the receiver cells, as in the effect map).
Plot_InteractionTissueMap <- function(data, groups=.default_compartments, colors=NULL, base_size=9, base_family="sans",
                                      pt_size=0.45, bg_alpha=0.28, title=NULL, bg_size=0.32, xlim=NULL, ylim=NULL,
                                      trim=0, width_mm=120) {
  .need("ggplot2")
  e <- .map_extent(data,xlim,ylim,trim); data <- .subset_keep(data,.in_extent(data,e)); ex <- data.frame(x=e$x,y=e$y)
  m <- attr(data,"cells_all")
  if(is.null(m)) stop("Supply the data frame returned by spax_effect_map_data")
  if(is.null(groups)) groups <- stats::setNames(as.list(sort(unique(m$annotation))),sort(unique(m$annotation)))
  lookup <- stats::setNames(rep(names(groups),lengths(groups)),unlist(groups))
  m$comp <- factor(ifelse(m$annotation %in% names(lookup),lookup[m$annotation],"Other"),levels=c(names(groups),"Other"))
  if(is.null(colors)) {
    base_cols <- c("#E99A9A","#9FC497","#B48A62","#8DC2C7","#C8C8C8","#7F7F7F","#D9A6C2","#A3B8A0","#C9B48F","#9DB3C9")
    if(length(groups)>length(base_cols)) base_cols <- grDevices::colorRampPalette(base_cols)(length(groups))
    colors <- c(stats::setNames(base_cols[seq_along(groups)],names(groups)),Other="#E5E5E5")
  }
  xr <- e$x; yr <- e$y
  m <- m[.in_extent(m,e),,drop=FALSE]
  co <- data[data$coactive,,drop=FALSE]; co <- co[order(abs(co$l2)),,drop=FALSE]; lim <- max(abs(co$l2))
  neg <- all(co$l2<=0); pos <- all(co$l2>=0); brk <- function(l) { b <- pretty(l,3); if(length(b)>4) b <- pretty(l,2); b }
  sc <- if(neg || pos) ggplot2::scale_colour_gradientn(colours=if(neg) c("blue","yellow") else c("yellow","blue"),
                                                      limits=if(neg) c(-lim,0) else c(0,lim),breaks=brk,name="Effect\n(log2 FC)") else
    ggplot2::scale_colour_gradient2(low="#2166AC",mid="#F2F2F2",high="#B2182B",midpoint=0,limits=c(-lim,lim),breaks=brk,name="Effect\n(log2 FC)")
  if(is.null(title)) title <- sprintf("%s  (g = %.2f)",.pretty_label(attr(data,"label")),attr(data,"g"))
  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data=m,ggplot2::aes(x,y,fill=comp),shape=21,colour="transparent",size=bg_size,stroke=0.01,alpha=bg_alpha) +
    ggplot2::scale_fill_manual(values=colors,name=NULL,drop=TRUE) +
    ggplot2::geom_point(data=co,ggplot2::aes(x,y,colour=l2),size=pt_size,stroke=0) + sc +
    .scale_bar(ex,base_size,base_family) +
    ggplot2::coord_equal(xlim=xr,ylim=yr,clip="off") +
    ggplot2::guides(fill=ggplot2::guide_legend(ncol=1,order=1,override.aes=list(size=2.4,alpha=1),
                      theme=ggplot2::theme(legend.background=ggplot2::element_rect(fill="white",colour="black",linewidth=0.3),
                                           legend.margin=ggplot2::margin(1.2,1.5,1.2,1.2,"mm"))),
                    colour=ggplot2::guide_colourbar(order=2,theme=ggplot2::theme(legend.key.height=grid::unit(14,"mm"),
                                                                                 legend.key.width=grid::unit(2,"mm")))) +
    ggplot2::labs(title=title) +
    ggplot2::theme_void(base_size=base_size,base_family=base_family) +
    ggplot2::theme(plot.title=ggplot2::element_text(size=base_size+1),legend.position="inside",
      legend.position.inside=c(1.03,0.5),legend.justification=c(0,0.5),
      legend.title=ggplot2::element_text(size=base_size,margin=ggplot2::margin(b=2.5,unit="mm")),
      legend.text=ggplot2::element_text(size=base_size-0.5),
      legend.key.size=grid::unit(3,"mm"),legend.box="vertical",legend.box.just="left",
      legend.spacing.y=grid::unit(3,"mm"),legend.key.spacing.y=grid::unit(0.3,"mm"),
      plot.margin=ggplot2::margin(2,30,2,2,"mm"))
  attr(p,"size_mm") <- .map_size(ex,width_mm); p
}

# Pairs (i in a, j in b) closer than r, from a grid of cell size r: list of neighbour indices per a.
.radius_neighbours <- function(ax, ay, bx, by, r) {
  gx <- floor(bx/r); gy <- floor(by/r); key <- paste(gx,gy)
  cells <- split(seq_along(bx),key)
  ix <- floor(ax/r); iy <- floor(ay/r)
  lapply(seq_along(ax),function(i) {
    cand <- unlist(cells[paste(rep(ix[i]+(-1:1),3),rep(iy[i]+(-1:1),each=3))],use.names=FALSE)
    if(!length(cand)) return(integer())
    cand[(bx[cand]-ax[i])^2+(by[cand]-ay[i])^2<=r^2]
  })
}

# Neighbourhood composition of effect hotspots for one pair (data from spax_effect_map_data).
# Receiver cells: hotspot = coactive cells whose local mean effect (coactive receivers within
# radius_um, self included) is among the strongest `top`; coactive non-hotspot; non-coactive.
# Composition = cell-type fractions of all cells within radius_um (self excluded). Enrichment is
# log2 of the group's mean fraction over that of non-coactive cells; 95% CIs by bootstrap over
# `blocks` spatial blocks (k-means of receiver coordinates). Also returns the composition by
# quintile of the local mean effect and the ligand-sender cell types.
spax_niche <- function(data, radius_um=50, top=0.2, blocks=40, boot=500, seed=7, sender_share=0.15) {
  m <- attr(data,"cells_all"); if(is.null(m)) stop("Supply the data frame returned by spax_effect_map_data")
  .positive(radius_um,"radius_um"); if(top<=0 || top>=1) stop("top must lie in (0,1)")
  types <- names(sort(table(m$annotation),decreasing=TRUE)); tcode <- match(m$annotation,types)
  rec <- match(data$cell,m$cell); co <- data$coactive
  nb <- .radius_neighbours(m$x[rec],m$y[rec],m$x,m$y,radius_um)
  comp <- t(vapply(seq_along(rec),function(i) {
    js <- nb[[i]]; js <- js[js!=rec[i]]
    if(!length(js)) return(numeric(length(types)))
    tabulate(tcode[js],length(types))/length(js)
  },numeric(length(types))))
  colnames(comp) <- types
  ci <- which(co); e <- data$log_effect[ci]
  nbc <- .radius_neighbours(data$x[ci],data$y[ci],data$x[ci],data$y[ci],radius_um)
  local <- vapply(nbc,function(js) mean(e[js]),numeric(1))
  neg <- mean(e)<0
  thr <- stats::quantile(local,if(neg) top else 1-top,names=FALSE)
  hot <- if(neg) local<=thr else local>=thr
  groups <- c("Hotspot","Coactive, non-hotspot","Non-coactive")
  group <- rep(groups[3],length(rec)); group[ci] <- ifelse(hot,groups[1],groups[2])
  gi <- match(group,groups)
  set.seed(seed)
  lab <- stats::kmeans(cbind(data$x,data$y),centers=blocks,iter.max=50)$cluster
  # per block x group sums and counts; a bootstrap replicate re-weights blocks
  S <- array(0,c(blocks,3,length(types))); N <- matrix(0,blocks,3)
  for(b in seq_len(blocks)) for(g in 1:3) { k <- lab==b & gi==g; N[b,g] <- sum(k); if(any(k)) S[b,g,] <- colSums(comp[k,,drop=FALSE]) }
  gmeans <- function(w) t(vapply(1:3,function(g) colSums(S[,g,,drop=FALSE][,1,]*w)/sum(N[,g]*w),numeric(length(types))))
  M <- gmeans(rep(1,blocks))
  B <- replicate(boot,gmeans(tabulate(sample.int(blocks,blocks,replace=TRUE),blocks)),simplify="array")
  eps <- 1e-4; lfc <- log2((M+eps)/rep(M[3,]+eps,each=3))
  blfc <- sweep(log2(B+eps),c(2,3),0) - aperm(array(log2(B[3,,]+eps),c(length(types),boot,3)),c(3,1,2))
  q <- function(x,p) apply(x,c(1,2),stats::quantile,probs=p,na.rm=TRUE,names=FALSE)
  lo <- q(blfc,0.025); hi <- q(blfc,0.975)
  hc <- log2((M[1,]+eps)/(M[2,]+eps)); bhc <- log2((B[1,,]+eps)/(B[2,,]+eps))
  enrichment <- data.frame(group=rep(groups,each=length(types)),cell_type=rep(types,3),frac=as.vector(t(M)),
                           lfc=as.vector(t(lfc)),lo=as.vector(t(lo)),hi=as.vector(t(hi)),n=rep(tabulate(gi,3),each=length(types)))
  hot_vs_coactive <- data.frame(cell_type=types,hot_vs_co=hc,lo=apply(bhc,1,stats::quantile,0.025,na.rm=TRUE,names=FALSE),
                                hi=apply(bhc,1,stats::quantile,0.975,na.rm=TRUE,names=FALSE))
  qb <- cut(abs(local),stats::quantile(abs(local),0:5/5,names=FALSE),include.lowest=TRUE,labels=FALSE)
  dose <- rbind(data.frame(bin="Non-coactive",order=0,med_effect=NA_real_,t(colMeans(comp[!co,,drop=FALSE])),check.names=FALSE),
                do.call(rbind,lapply(1:5,function(b) data.frame(bin=paste0("Q",b),order=b,med_effect=stats::median(local[qb==b])/log(2),
                  t(colMeans(comp[ci[qb==b],,drop=FALSE])),check.names=FALSE))))
  ls <- attr(data,"ligand_share")
  list(enrichment=enrichment,hot_vs_coactive=hot_vs_coactive,dose=dose,
       groups=data.frame(cell=data$cell,x=data$x,y=data$y,group=group),
       senders=ls[ls$share>=sender_share,,drop=FALSE],label=attr(data,"label"),
       settings=list(radius_um=radius_um,top=top,blocks=blocks,boot=boot,seed=seed,sender_share=sender_share,threshold=thr))
}

.niche_theme <- function(base_size, base_family) {
  ggplot2::theme_classic(base_size=base_size,base_family=base_family) +
    ggplot2::theme(axis.line=ggplot2::element_line(linewidth=0.35),axis.ticks=ggplot2::element_line(linewidth=0.35),
      axis.text=ggplot2::element_text(colour="black",size=base_size-1),legend.title=ggplot2::element_text(size=base_size-1),
      legend.text=ggplot2::element_text(size=base_size-1.5),plot.title=ggplot2::element_text(size=base_size))
}

# Enrichment dot plot of a spax_niche result: rows = neighbour cell types (ordered by hotspot vs
# coactive non-hotspot), columns = receiver groups; size = mean fraction, fill = log2 enrichment
# over non-coactive cells, black outline = 95% block-bootstrap CI excludes 0; [ ] marks ligand
# senders. Designed for 120 x 105 mm.
Plot_InteractionNicheDot <- function(niche, base_size=9, base_family="sans", title=NULL) {
  .need("ggplot2")
  en <- niche$enrichment; hv <- niche$hot_vs_coactive; st <- niche$settings
  groups <- c("Hotspot","Coactive, non-hotspot","Non-coactive")
  n <- stats::setNames(en$n[match(groups,en$group)],groups)
  glab <- c(sprintf("Hotspot\n(n = %s)",format(n[1],big.mark=",")),
            sprintf("Coactive,\nnon-hotspot\n(n = %s)",format(n[2],big.mark=",")),
            sprintf("Non-coactive\n(n = %s)",format(n[3],big.mark=",")))
  snd <- niche$senders
  snd <- if(nrow(snd)) stats::aggregate(ligand~cell_type,snd,function(x) paste(x,collapse=", ")) else data.frame(cell_type=character(),ligand=character())
  type_ord <- hv$cell_type[order(hv$hot_vs_co)]
  ylab <- stats::setNames(ifelse(type_ord %in% snd$cell_type,paste0(type_ord,"  [",snd$ligand[match(type_ord,snd$cell_type)],"]"),type_ord),type_ord)
  en$group <- factor(en$group,levels=groups,labels=glab); en$cell_type <- factor(en$cell_type,levels=type_ord)
  en$sig <- en$group!=glab[3] & (en$lo>0 | en$hi<0)
  lim <- 2.5; en$lfc_c <- pmax(pmin(en$lfc,lim),-lim); en$lfc_c[en$group==glab[3]] <- NA
  if(is.null(title)) title <- .pretty_label(niche$label)
  sub <- sprintf("Neighbours within %g \u00b5m. Black outline: 95%% block-bootstrap CI excludes 0.\n[ ]: ligand sender (\u2265 %g%% of the ligand's counts).",
                 st$radius_um,100*st$sender_share)
  p <- ggplot2::ggplot(en,ggplot2::aes(group,cell_type)) +
    ggplot2::geom_point(ggplot2::aes(size=frac,fill=lfc_c),shape=21,colour=ifelse(en$sig,"black","grey60"),stroke=ifelse(en$sig,0.6,0.25)) +
    ggplot2::scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",midpoint=0,limits=c(-lim,lim),
                                  na.value="grey85",name="log2 enrichment\nvs non-coactive") +
    ggplot2::scale_size_area(max_size=6,name="Mean fraction\nof neighbours",breaks=c(0.05,0.1,0.2)) +
    ggplot2::scale_y_discrete(labels=ylab) +
    ggplot2::labs(x=NULL,y=NULL,title=title,subtitle=sub) +
    .niche_theme(base_size,base_family) +
    ggplot2::theme(plot.subtitle=ggplot2::element_text(size=base_size-1.5,colour="grey30",lineheight=1.1),plot.title.position="plot",
                   axis.line=ggplot2::element_blank(),axis.ticks=ggplot2::element_blank(),
                   panel.grid.major=ggplot2::element_line(colour="grey93",linewidth=0.3),legend.key.height=grid::unit(3.5,"mm"))
  attr(p,"size_mm") <- c(width=120,height=105); p
}

# Neighbour fractions by quintile of the local mean effect (coactive cells), with non-coactive cells
# as reference; the `n_types` cell types that change most. Designed for 120 x 70 mm.
Plot_InteractionNicheDose <- function(niche, n_types=6, colors=NULL, base_size=9, base_family="sans", title=NULL) {
  .need(c("ggplot2","scales"))
  dr <- niche$dose; types <- setdiff(names(dr),c("bin","order","med_effect")); q <- dr[dr$order>0,]
  chg <- vapply(types,function(t) abs(log2((q[[t]][5]+1e-4)/(q[[t]][1]+1e-4)))*max(q[[t]]),numeric(1))
  top <- names(sort(chg,decreasing=TRUE))[seq_len(min(n_types,length(types)))]
  if(is.null(colors)) { type_ord <- niche$hot_vs_coactive$cell_type[order(niche$hot_vs_coactive$hot_vs_co)]
    colors <- stats::setNames(scPalette(length(type_ord)),rev(type_ord)) }
  long <- do.call(rbind,lapply(top,function(t) data.frame(cell_type=t,order=dr$order,frac=dr[[t]])))
  xl <- c("Non-\ncoactive",sprintf("Q%d\n(%.1f)",1:5,q$med_effect))
  if(is.null(title)) title <- .pretty_label(niche$label)
  p <- ggplot2::ggplot(long,ggplot2::aes(order,frac,colour=cell_type,group=cell_type)) +
    ggplot2::geom_vline(xintercept=0.5,colour="grey80",linewidth=0.3,linetype=2) +
    ggplot2::geom_line(data=long[long$order>0,],linewidth=0.6) + ggplot2::geom_point(size=1.6) +
    ggplot2::scale_colour_manual(values=colors[top],name=NULL) +
    ggplot2::scale_x_continuous(breaks=0:5,labels=xl) + ggplot2::scale_y_continuous(labels=scales::percent) +
    ggplot2::labs(x="Coactive cells by local effect quintile (median log2 FC)",y="Neighbour fraction",title=title) +
    .niche_theme(base_size,base_family) + ggplot2::theme(legend.key.size=grid::unit(3,"mm"))
  attr(p,"size_mm") <- c(width=120,height=70); p
}

# CellChat annotation (Secreted Signaling, ECM-Receptor, Cell-Cell Contact, Non-protein Signaling)
# of each ligand=receptor channel, from a CellChatDB object or .rda supplied by the user (not shipped
# with the package). Complexes are split into their member genes, as in the frozen LRDB.
spax_cellchat_annotation <- function(cellchatdb) {
  if(is.character(cellchatdb)) { e <- new.env(); n <- load(cellchatdb,envir=e); cellchatdb <- get(n[1],e) }
  i <- cellchatdb$interaction; cx <- cellchatdb$complex
  if(is.null(i$annotation)) stop("CellChatDB interaction table has no annotation column")
  members <- function(x) if(!is.null(cx) && x %in% rownames(cx)) { v <- unlist(cx[x,]); v[!is.na(v) & nzchar(v)] } else x
  rows <- do.call(rbind,lapply(seq_len(nrow(i)),function(k) {
    g <- expand.grid(ligand=members(i$ligand[k]),receptor=members(i$receptor[k]),stringsAsFactors=FALSE)
    if(nrow(g)) g$annotation <- i$annotation[k]
    g
  }))
  rows$LR <- paste(rows$ligand,rows$receptor,sep="=")
  ann <- tapply(rows$annotation,rows$LR,function(x) paste(sort(unique(x)),collapse=" + "))
  data.frame(LR=names(ann),annotation=unname(ann))
}

# Distinct, stable hypotheses of one or several spax_interaction states with z = g/se, the CellChat
# pathway (LRDB) and CellChat annotation of both channels. `annotation`: spax_cellchat_annotation()
# output (or a data frame with LR and annotation); channels without one become "(none)".
spax_synergy_table <- function(states, annotation) {
  if(is.character(states) || !is.null(states$interaction)) states <- if(is.character(states)) as.list(states) else list(states)
  states <- lapply(states,function(x) if(is.character(x)) readRDS(if(dir.exists(x)) file.path(x,"state.rds") else x) else x)
  d <- do.call(rbind,lapply(states,function(x) {
    f <- file.path(x$interaction,"interaction_results.csv")
    if(length(readLines(f,n=2))<2) return(NULL)
    r <- .read(f); if(!nrow(r)) return(NULL)
    r <- r[!r$is_duplicate & !r$unstable & is.finite(r$se_mle) & r$se_mle>0,,drop=FALSE]
    r[,c("sample","condition","cell_type","tf","lr1","lr2","label","g_mle","se_mle","q_lrt","significant","pathway1","pathway2"),drop=FALSE]
  }))
  if(is.null(d) || !nrow(d)) stop("No stable tested hypotheses in the supplied states")
  d$z <- d$g_mle/d$se_mle
  a <- stats::setNames(annotation$annotation,annotation$LR)
  d$annotation1 <- unname(a[d$lr1]); d$annotation2 <- unname(a[d$lr2])
  d$annotation1[is.na(d$annotation1)] <- "(none)"; d$annotation2[is.na(d$annotation2)] <- "(none)"
  rownames(d) <- NULL; d
}

# Vertical arc diagram of strong synergy between CellChat pathways (spax_synergy_table output).
# Pathways (nodes, left) are grouped by CellChat annotation and ordered by involvement; arcs (right)
# join pathway pairs, coloured promoting (z > z_cut) or inhibiting (z < -z_cut), width = number of such
# hypotheses pooled over the supplied samples (one or several), cell types and TFs; pairs with a single
# hypothesis are faint; loops
# are pairs within one pathway. Designed for 95 x 160 mm.
# Density: top_pathways keeps the N pathways most often involved; min_hypotheses drops arcs (per direction)
# backed by fewer hypotheses, and pathways left without arcs; show_single = FALSE hides the faint
# single-hypothesis arcs (single_alpha their transparency). Text: label_size (pathway names, pt),
# group_label_size (bracket labels, pt), group_labels (named character, annotation -> bracket label).
Plot_InteractionArc <- function(synergy, z_cut=1.96, base_size=8, base_family="sans", title="Synergistic crosstalk between pathways",
                                top_pathways=NULL, min_hypotheses=1, show_single=TRUE, single_alpha=0.18,
                                label_size=base_size-1, group_label_size=base_size+1.5, group_labels=NULL) {
  .need("ggplot2")
  d <- synergy; d$strong <- ifelse(d$z>z_cut,"pos",ifelse(d$z< -z_cut,"neg",NA))
  ann <- unique(rbind(data.frame(p=d$pathway1,a=d$annotation1),data.frame(p=d$pathway2,a=d$annotation2)))
  ann <- ann[!duplicated(ann$p),]
  s <- d[!is.na(d$strong),,drop=FALSE]
  if(!nrow(s)) stop("No hypotheses beyond z_cut")
  if(!is.null(top_pathways)) {
    inv0 <- sort(table(c(s$pathway1,s$pathway2)),decreasing=TRUE)
    keep <- names(inv0)[seq_len(min(top_pathways,length(inv0)))]
    s <- s[s$pathway1 %in% keep & s$pathway2 %in% keep,,drop=FALSE]
    if(!nrow(s)) stop("No hypotheses left among the top pathways")
  }
  s$p1 <- pmin(s$pathway1,s$pathway2); s$p2 <- pmax(s$pathway1,s$pathway2)
  e <- stats::aggregate(cbind(pos=strong=="pos",neg=strong=="neg")~p1+p2,s,sum)
  mh <- max(1,min_hypotheses); if(!show_single) mh <- max(mh,2)
  e$pos[e$pos<mh] <- 0; e$neg[e$neg<mh] <- 0; e <- e[e$pos+e$neg>0,,drop=FALSE]
  if(!nrow(e)) stop("No pathway pair reaches min_hypotheses")
  inv <- table(c(s$pathway1,s$pathway2))
  if(mh>1) inv <- inv[names(inv) %in% c(e$p1,e$p2)]
  nodes <- data.frame(p=names(inv),n=as.integer(inv)); nodes$a <- ann$a[match(nodes$p,ann$p)]
  lev <- c("Secreted Signaling","ECM-Receptor","Cell-Cell Contact","Non-protein Signaling")
  lev <- c(lev,setdiff(unique(nodes$a),lev))
  nodes <- nodes[order(match(nodes$a,lev),-nodes$n),]
  grp <- match(nodes$a,lev); nodes$y <- -(seq_len(nrow(nodes))+(grp-1))
  Y <- stats::setNames(nodes$y,nodes$p)
  kx <- c(pos=0.36,neg=0.28)                  # promoting arcs bulge slightly further
  arc <- function(y1,y2,side,id) { t <- seq(0,pi,length.out=80); r <- abs(y1-y2)/2
    data.frame(id=id,x=r*sin(t)*kx[[side]],y=(y1+y2)/2+r*cos(t)) }
  loop <- function(y,side,id) { t <- seq(0,2*pi,length.out=60); r <- if(side=="pos") 0.36 else 0.24
    data.frame(id=id,x=r+r*-cos(t),y=y+r*sin(t)) }
  paths <- list(); meta <- list()
  for(k in seq_len(nrow(e))) for(side in c("neg","pos")) {
    w <- e[[side]][k]; if(w<1) next
    id <- paste(k,side)
    paths[[id]] <- if(e$p1[k]==e$p2[k]) loop(Y[e$p1[k]],side,id) else arc(Y[e$p1[k]],Y[e$p2[k]],side,id)
    meta[[id]] <- data.frame(id=id,side=side,w=w)
  }
  P <- merge(do.call(rbind,paths),do.call(rbind,meta),by="id",sort=FALSE)
  P <- P[order(P$w,P$id),]; P$id <- factor(P$id,levels=unique(P$id))
  gcol <- c("Secreted Signaling"="#B2182B","ECM-Receptor"="#8C6D46","Cell-Cell Contact"="#3E7CB1","Non-protein Signaling"="#5E9C6B")
  extra <- setdiff(lev,names(gcol)); gcol <- c(gcol,stats::setNames(rep("grey50",length(extra)),extra))
  short <- c("Secreted Signaling"="Secreted","ECM-Receptor"="ECM","Cell-Cell Contact"="Contact","Non-protein Signaling"="Non-\nprotein")
  if(!is.null(group_labels)) short[names(group_labels)] <- group_labels
  lev_used <- lev[lev %in% nodes$a]
  br <- do.call(rbind,lapply(lev_used,function(a) { yy <- nodes$y[nodes$a==a]; data.frame(a=a,y1=max(yy)+0.3,y2=min(yy)-0.3) }))
  br$lab <- ifelse(br$a %in% names(short),short[br$a],br$a)
  lab_x <- -0.35; br_x <- -4.4; bs <- base_size; tz <- format(z_cut)
  ggplot2::ggplot() +
    ggplot2::geom_path(data=P[P$w==1,],ggplot2::aes(x,y,group=id,linewidth=w,colour=side),alpha=single_alpha,lineend="round") +
    ggplot2::geom_path(data=P[P$w>1,],ggplot2::aes(x,y,group=id,linewidth=w,colour=side),alpha=0.6,lineend="round") +
    ggplot2::scale_linewidth_continuous(range=c(0.25,3),name="Hypotheses",breaks=c(1,10,50,100)) +
    ggplot2::scale_colour_manual(values=c(pos="#C0392B",neg="#4A6FA5"),
      labels=c(pos=paste0("Promoting (z > ",tz,")"),neg=paste0("Inhibiting (z < \u2212",tz,")")),name=NULL,breaks=c("pos","neg")) +
    ggplot2::geom_point(data=nodes,ggplot2::aes(0,y,fill=a),shape=21,colour="white",size=1.9,stroke=0.3) +
    ggplot2::scale_fill_manual(values=gcol,guide="none") +
    ggplot2::geom_text(data=nodes,ggplot2::aes(lab_x,y,label=p),hjust=1,size=label_size/ggplot2::.pt,family=base_family,colour="grey15") +
    ggplot2::geom_segment(data=br,ggplot2::aes(x=br_x,xend=br_x,y=y1,yend=y2),colour=gcol[br$a],linewidth=0.8) +
    ggplot2::geom_text(data=br,ggplot2::aes(br_x-0.6,(y1+y2)/2,label=lab),angle=90,lineheight=0.85,size=group_label_size/ggplot2::.pt,
                       family=base_family,fontface="bold",colour=gcol[br$a]) +
    ggplot2::coord_cartesian(xlim=c(br_x-1.4,max(P$x)*1.02),clip="off") +
    ggplot2::guides(colour=ggplot2::guide_legend(override.aes=list(linewidth=1.5,alpha=0.9),order=1),
                    linewidth=ggplot2::guide_legend(order=2)) +
    ggplot2::labs(title=title) +
    ggplot2::theme_void(base_size=bs,base_family=base_family) +
    ggplot2::theme(plot.title=ggplot2::element_text(size=bs+1,face="bold"),plot.title.position="plot",
      legend.position="inside",legend.position.inside=c(1,0.02),legend.justification=c(1,0),legend.box.just="right",
      legend.text=ggplot2::element_text(size=bs-0.5),legend.title=ggplot2::element_text(size=bs-0.5),
      legend.key.height=grid::unit(3,"mm"),plot.margin=ggplot2::margin(3,3,3,3,"mm"))
}

.unit_label <- function(cell_type) tolower(sub("s$","",cell_type))
.source_colors <- c(lig1="#D9822B",lig2="#1F8A84",both="#3B2A3F")

# Window around the strongest local mean effect (coactive receivers within 60 um), display coordinates.
.zoom_centre <- function(data, radius=60) {
  co <- data[data$coactive,,drop=FALSE]
  nb <- .radius_neighbours(co$x,co$y,co$x,co$y,radius)
  loc <- vapply(nb,function(j) mean(co$log_effect[j]),numeric(1))
  i <- if(mean(co$log_effect)<0) which.min(loc) else which.max(loc)
  c(x=co$x[i],y=co$y[i])
}

# Bivariate map of the two channel signals on all receiver cells of the pair (3 x 3 palette: orange =
# channel 1, teal = channel 2, dark = both high; bins 0 / <= 0.5 / > 0.5 of the graded score). The
# window of Plot_InteractionSourceZoom is outlined. Designed for 150 x 85 mm (attribute size_mm).
# Point sizes: bg_size (cells of other types, bg_colour), none_size (receivers with neither signal,
# none_colour), one_size / both_size (one / both signals). xlim, ylim, trim: displayed extent (trim on all
# cells); width_mm / height_mm: size_mm attribute.
Plot_InteractionSignalMap <- function(data, zoom=TRUE, half_width_um=100, centre=NULL, base_size=9, base_family="sans", title=NULL,
                                      bg_size=0.08, bg_colour="grey94", none_size=0.15, none_colour="grey82", one_size=0.4,
                                      both_size=0.7, xlim=NULL, ylim=NULL, trim=0, width_mm=150, height_mm=85) {
  .need("ggplot2")
  m <- attr(data,"cells_all"); if(is.null(data$score1)) stop("Supply the data frame returned by spax_effect_map_data")
  ch <- sub("=","\u2192",attr(data,"channels"),fixed=TRUE); bs <- base_size; col1 <- .source_colors[["lig1"]]; col2 <- .source_colors[["lig2"]]
  b <- data; o <- m[!(m$cell %in% data$cell),,drop=FALSE]
  bin3 <- function(s) ifelse(s==0,0,ifelse(s<=0.5,1,2))
  pal <- matrix(c("#E9E9E9","#A8D5CF","#3FA59C","#F2C79B","#B8A9A0","#4E7F79","#E08A33","#9E6448","#3B2A3F"),3,3,byrow=TRUE)
  b$i <- bin3(b$score1); b$j <- bin3(b$score2); b$col <- pal[cbind(b$i+1,b$j+1)]
  b$grp <- ifelse(b$i==0 & b$j==0,"none",ifelse(b$i>0 & b$j>0,"both","one"))
  b <- b[order(match(b$grp,c("none","one","both")),b$score1*b$score2),]
  key <- expand.grid(i=0:2,j=0:2); key$col <- pal[cbind(key$i+1,key$j+1)]
  pk <- ggplot2::ggplot(key,ggplot2::aes(j,i,fill=col)) + ggplot2::geom_tile(colour="white",linewidth=0.4) +
    ggplot2::scale_fill_identity() + ggplot2::coord_equal() +
    ggplot2::scale_x_continuous(breaks=0:2,labels=c("0","low","high"),expand=c(0,0),guide=ggplot2::guide_axis(angle=45)) +
    ggplot2::scale_y_continuous(breaks=0:2,labels=c("0","low","high"),expand=c(0,0)) +
    ggplot2::labs(x=ch[2],y=ch[1]) + ggplot2::theme_minimal(base_size=bs-1,base_family=base_family) +
    ggplot2::theme(panel.grid=ggplot2::element_blank(),axis.title.x=ggplot2::element_text(colour=col2,face="bold",size=bs-1),
                   axis.title.y=ggplot2::element_text(colour=col1,face="bold",size=bs-1),axis.text=ggplot2::element_text(size=bs-2))
  e <- .map_extent(data.frame(x=c(o$x,b$x),y=c(o$y,b$y)),xlim,ylim,trim); xr <- e$x; yr <- e$y
  o <- o[.in_extent(o,e),,drop=FALSE]; b <- b[.in_extent(b,e),,drop=FALSE]
  w <- diff(xr)/5; sb <- 10^floor(log10(w)); sb <- sb*c(1,2,5)[max(which(sb*c(1,2,5)<=w))]
  sbl <- if(sb>=1000) paste(sb/1000,"mm") else paste(sb,"\u00b5m")
  if(is.null(title)) title <- sprintf("Where (%s) and (%s) meet in %ss",ch[1],ch[2],.unit_label(attr(data,"cell_type")))
  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data=o,ggplot2::aes(x,y),colour=bg_colour,size=bg_size,stroke=0) +
    ggplot2::geom_point(data=b[b$grp=="none",],ggplot2::aes(x,y),colour=none_colour,size=none_size,stroke=0) +
    ggplot2::geom_point(data=b[b$grp!="none",],ggplot2::aes(x,y,colour=col,size=grp),stroke=0) +
    ggplot2::scale_colour_identity() + ggplot2::scale_size_manual(values=c(one=one_size,both=both_size),guide="none")
  if(zoom) {
    cz <- if(is.null(centre)) .zoom_centre(data) else centre; W <- half_width_um
    p <- p + ggplot2::annotate("rect",xmin=cz[[1]]-W,xmax=cz[[1]]+W,ymin=cz[[2]]-W,ymax=cz[[2]]+W,fill=NA,colour="black",linewidth=0.4) +
      ggplot2::annotate("label",x=cz[[1]]+W*1.4,y=cz[[2]]+W,label="zoom",hjust=0,vjust=0.2,size=(bs-1)/ggplot2::.pt,family=base_family,
                        fill="white",border.colour=NA,label.padding=grid::unit(0.4,"mm"))
  }
  p <- p + ggplot2::annotate("segment",x=xr[2]-sb,xend=xr[2],y=yr[1]-diff(yr)*0.04,yend=yr[1]-diff(yr)*0.04,linewidth=0.6) +
    ggplot2::annotate("text",x=xr[2]-sb/2,y=yr[1]-diff(yr)*0.04,label=sbl,vjust=1.6,size=(bs-0.5)/ggplot2::.pt,family=base_family) +
    ggplot2::coord_equal(xlim=xr,ylim=yr,clip="off") + ggplot2::labs(title=title) +
    ggplot2::theme_void(base_size=bs,base_family=base_family) +
    ggplot2::theme(plot.title=ggplot2::element_text(size=bs+1),plot.title.position="plot",plot.margin=ggplot2::margin(2,34,6,2,"mm")) +
    ggplot2::annotation_custom(ggplot2::ggplotGrob(pk),xmin=xr[2]+diff(xr)*0.03,xmax=xr[2]+diff(xr)*0.27,
                               ymin=yr[2]-diff(yr)*0.55,ymax=yr[2]+diff(yr)*0.02)
  attr(p,"size_mm") <- c(width=width_mm,height=height_mm); p
}

# Zoom on one window (default: around the strongest local effect): coactive receivers coloured by the
# effect, other receivers as open circles, ligand-expressing cells as sources (orange ligand 1, teal
# ligand 2, dark both), and lines from each coactive receiver to sources within the CCC radius
# (width = ligand counts x Gaussian kernel of the CCC decay scale). Designed for 120 x 100 mm.
# When both channels use the same ligand, sources are shown as one ligand. point_scale multiplies all
# point sizes (e.g. 0.5 for wide windows on spot data); link_width: range of link widths (mm);
# scale_um: scale bar length; width_mm / height_mm: size_mm attribute.
Plot_InteractionSourceZoom <- function(data, centre=NULL, half_width_um=100, base_size=9, base_family="sans", title=NULL,
                                       point_scale=1, link_width=c(0.2,1.4), scale_um=50, width_mm=120, height_mm=100) {
  .need("ggplot2")
  m <- attr(data,"cells_all"); if(is.null(m$lig1)) stop("Supply the data frame returned by spax_effect_map_data")
  nbh <- attr(data,"neighbourhood"); rad <- nbh[["radius_um"]]; dec <- nbh[["decay_scale_um"]]
  if(is.null(rad) || is.null(dec)) stop("CCC radius / decay scale missing from the state")
  lig <- attr(data,"ligands"); same <- lig[1]==lig[2]; ps <- point_scale; bs <- base_size; tf <- attr(data,"tf"); unit <- .unit_label(attr(data,"cell_type"))
  cz <- if(is.null(centre)) .zoom_centre(data) else centre; cx <- cz[[1]]; cy <- cz[[2]]; W <- half_width_um
  inw <- function(x,y) abs(x-cx)<=W & abs(y-cy)<=W
  cells <- m[inw(m$x,m$y),,drop=FALSE]; rec <- data[inw(data$x,data$y),,drop=FALSE]
  rec$eff <- rec$log_effect/log(2); co <- rec[rec$coactive,,drop=FALSE]
  nb <- .radius_neighbours(co$x,co$y,cells$x,cells$y,rad)
  ln <- do.call(rbind,lapply(seq_len(nrow(co)),function(i) {
    j <- nb[[i]]; j <- j[cells$cell[j]!=co$cell[i]]; if(!length(j)) return(NULL)
    d <- sqrt((cells$x[j]-co$x[i])^2+(cells$y[j]-co$y[i])^2); kern <- exp(-(d/dec)^2)
    rbind(data.frame(x=cells$x[j],y=cells$y[j],xend=co$x[i],yend=co$y[i],ligand="lig1",weight=cells$lig1[j]*kern,src=j)[cells$lig1[j]>0,],
          if(!same) data.frame(x=cells$x[j],y=cells$y[j],xend=co$x[i],yend=co$y[i],ligand="lig2",weight=cells$lig2[j]*kern,src=j)[cells$lig2[j]>0,])
  }))
  if(is.null(ln)) ln <- data.frame(x=numeric(),y=numeric(),xend=numeric(),yend=numeric(),ligand=character(),weight=numeric(),src=integer())
  cells$linked <- seq_len(nrow(cells)) %in% ln$src
  cells$src <- ifelse(cells$lig1>0 & cells$lig2>0 & lig[1]!=lig[2],"both",ifelse(cells$lig1>0,"lig1",ifelse(cells$lig2>0,"lig2",NA)))
  srcs <- cells[!is.na(cells$src) & !(cells$cell %in% co$cell),,drop=FALSE]
  oth <- cells[is.na(cells$src) & !(cells$cell %in% rec$cell),,drop=FALSE]
  ln$ligand <- factor(ln$ligand,levels=c("lig1","lig2"))
  keys <- if(same) 1:3 else 1:5
  brk <- c("co","oth","lig1","lig2","both")[keys]
  lab <- c(paste("Coactive",unit),paste("Other",unit),paste(lig[1],"source"),paste(lig[2],"source"),"Both ligands")[keys]
  if(is.null(title)) title <- paste("Signal sources around the strongest",tf,"effect")
  lim <- if(nrow(co)) range(c(co$eff,0)) else c(-1,0)
  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data=oth,ggplot2::aes(x,y),colour="grey88",size=1*ps,stroke=0) +
    ggplot2::geom_point(data=rec[!rec$coactive,],ggplot2::aes(x,y,colour="oth",shape="oth"),fill="white",size=1.8*ps,stroke=0.35) +
    ggplot2::geom_segment(data=ln,ggplot2::aes(x,y,xend=xend,yend=yend,colour=ligand,linewidth=weight,
                          linetype=paste0("Link to ligand source\n(within ",format(rad)," \u00b5m)")),alpha=0.7,lineend="round",key_glyph="path") +
    ggplot2::scale_linewidth_continuous(range=link_width,guide="none") +
    ggplot2::scale_linetype_manual(values="solid",name=NULL) +
    ggplot2::geom_point(data=srcs[!srcs$linked,],ggplot2::aes(x,y,colour=src,shape=src),size=1.2*ps,stroke=0.35,alpha=0.35,show.legend=FALSE) +
    ggplot2::geom_point(data=srcs[srcs$linked,],ggplot2::aes(x,y,colour=src,shape=src),size=2*ps,stroke=0.7) +
    ggplot2::geom_point(data=co,ggplot2::aes(x,y,fill=eff,colour="co",shape="co"),size=3.2*ps,stroke=0.35) +
    ggplot2::scale_colour_manual(values=c(co="black",oth="grey55",.source_colors),breaks=brk,labels=lab,name=NULL,drop=FALSE) +
    ggplot2::scale_shape_manual(values=c(co=21,oth=1,lig1=2,lig2=0,both=5),breaks=brk,labels=lab,name=NULL,drop=FALSE) +
    ggplot2::scale_fill_gradientn(colours=if(lim[2]<=0) c("blue","yellow") else c("yellow","blue"),limits=lim,name=paste0("Effect on ",tf,"\n(log2 FC)")) +
    ggplot2::annotate("segment",x=cx+W-scale_um,xend=cx+W,y=cy-W-W/10,yend=cy-W-W/10,linewidth=0.6) +
    ggplot2::annotate("text",x=cx+W-scale_um/2,y=cy-W-W/10,label=paste(format(scale_um),"\u00b5m"),vjust=1.6,size=(bs-0.5)/ggplot2::.pt,family=base_family) +
    ggplot2::coord_equal(xlim=cx+c(-W,W),ylim=cy+c(-W,W),clip="off") +
    ggplot2::guides(colour=ggplot2::guide_legend(order=1,override.aes=list(shape=c(21,1,2,0,5)[keys],size=c(3,1.8,2,2,2)[keys],
                                                                           stroke=c(0.35,0.35,0.7,0.7,0.7)[keys],
                                                                           fill=c("#C77FB0",NA,NA,NA,NA)[keys],linetype=0,alpha=1)),
                    shape="none",linetype=ggplot2::guide_legend(order=2,override.aes=list(colour="grey40",linewidth=0.8,alpha=1)),
                    fill=ggplot2::guide_colourbar(order=3)) +
    ggplot2::labs(title=title) +
    ggplot2::theme_void(base_size=bs,base_family=base_family) +
    ggplot2::theme(plot.title=ggplot2::element_text(size=bs+1),plot.title.position="plot",
                   legend.title=ggplot2::element_text(size=bs,margin=ggplot2::margin(b=2.5,unit="mm")),legend.text=ggplot2::element_text(size=bs-0.5),
                   legend.position="right",legend.key.height=grid::unit(4,"mm"),legend.key.width=grid::unit(4,"mm"),
                   legend.spacing.y=grid::unit(3,"mm"),plot.margin=ggplot2::margin(2,2,7,2,"mm"))
  attr(p,"size_mm") <- c(width=width_mm,height=height_mm); p
}
