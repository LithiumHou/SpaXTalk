# Render every plotting function from workflow outputs (one sample).
# Usage: Rscript plot_examples.R CCC_STATE_DIR PATHS_STATE_DIR OUT_DIR [CELL_TYPE]
# CCC_STATE_DIR: a spax_ccc stage (core); PATHS_STATE_DIR: spax_paths(..., cellwise=TRUE).
library(SpaXTalk)
args <- commandArgs(TRUE); stopifnot(length(args)>=3)
ccc <- readRDS(file.path(args[1],"state.rds")); paths <- readRDS(file.path(args[2],"state.rds"))
out <- args[3]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
meta <- spax_meta(ccc)
cell_type <- if(length(args)>=4) args[4] else names(sort(table(meta$annotation),decreasing=TRUE))[1]
save_plot <- function(p, name, w=10, h=8) {
  grDevices::png(file.path(out,paste0(name,".png")),width=w,height=h,units="in",res=100)
  on.exit(grDevices::dev.off()); if(inherits(p,"gg") || inherits(p,"Heatmap")) print(p) else force(p)
  message("ok ",name)
}
xt <- spax_xt(paths,"cell"); agg <- spax_xt(paths,"aggregate")
ccc_mat <- spax_read_matrix(ccc,"ccc")
top_lr <- names(sort(Matrix::colSums(ccc_mat),decreasing=TRUE))[1:2]
top_tf <- names(sort(tapply(agg$Weight,agg$TF,sum),decreasing=TRUE))[1]
top_lig <- names(sort(tapply(agg$Weight,agg$Ligand,sum),decreasing=TRUE))[1]

save_plot(PlotSpa_Scatter(ccc_mat[,top_lr[1]],meta,legend_name=top_lr[1]),"PlotSpa_Scatter")
save_plot(PlotSpa_neighbor(meta,rownames(meta)[c(1,nrow(meta)%/%2)],dist_threshold=50),"PlotSpa_neighbor")
save_plot(PlotSpa_Contour(ccc_mat,meta,target=top_lr),"PlotSpa_Contour")
save_plot(PlotSpa_Comparison2(ccc_mat,top_lr[1],top_lr[2],meta),"PlotSpa_Comparison2_ratio")
save_plot(PlotSpa_Comparison2(ccc_mat,top_lr[1],top_lr[2],meta,mode="state"),"PlotSpa_Comparison2_state")
save_plot(Plot_DominantLR(ccc_mat,flag="LR"),"Plot_DominantLR")
# sender-resolved CCC for the two strongest channels
sc <- spax_sender_ccc(ccc,lr=top_lr)
chk <- spax_aggregate_ccc(sc,"Sender"); cc <- intersect(colnames(chk),colnames(ccc_mat))
message("sender-resolved CCC summed over senders vs spax-ccc: max abs diff ",
        signif(max(abs(as.matrix(chk[,cc,drop=FALSE])-ccc_mat[rownames(chk),cc,drop=FALSE])),3))
save_plot(PlotSpa_SRVector(spax_aggregate_ccc(sc,"LR"),meta),"PlotSpa_SRVector")
save_plot(PlotSpa_SenderLRCircle(spax_aggregate_ccc(sc,"Receiver"),meta,top_lr,cell_type),"PlotSpa_SenderLRCircle")
rcv <- names(sort(tapply(sc$value,sc$receiver,sum),decreasing=TRUE))[1]
save_plot(Plot_Signaling_Radial(spax_receiver_signals(sc,rcv),meta),"Plot_Signaling_Radial")
# ligand-receptor-TF paths
lrt <- stats::aggregate(Weight~Ligand+Receptor+TF,data=xt,sum)
save_plot(PlotXT_Alluvial(lrt[,c("Ligand","Receptor","TF","Weight")]),"PlotXT_Alluvial")
save_plot(PlotXT_Heatmap(lrt[,c("Ligand","Receptor","TF","Weight")],topk=20),"PlotXT_Heatmap",12,10)
save_plot(Plot_BubbleHeatmap(xt[,c("Ligand","Receptor","TF","Weight")],thresh_quantile=0.5),"Plot_BubbleHeatmap",12,10)
save_plot(Plot_FidSpe(agg,top_tf,mode="Fid"),"Plot_FidSpe_fidelity")
save_plot(Plot_FidSpe(agg,top_lig,mode="Spe"),"Plot_FidSpe_specificity")
one <- xt[xt$Cell==names(sort(table(xt$Cell),decreasing=TRUE))[1],]
save_plot(Plot_MultiLayer_Singlecell(one),"Plot_MultiLayer_Singlecell",14,8)
save_plot(PlotSpa_Comparison(xt,unique(paste(xt$Receptor,xt$TF,sep="="))[1],unique(paste(xt$Receptor,xt$TF,sep="="))[2],meta),"PlotSpa_Comparison")
groups <- spax_group_signals(xt,meta,cluster_k=3)
save_plot(PlotSpa_Scatterpie(groups,meta,pie_r=max(diff(range(meta$x)),diff(range(meta$y)))/20),"PlotSpa_Scatterpie")
fs <- stats::aggregate(Weight~Ligand+TF,data=lrt,sum); fs$Spe <- fs$Weight/stats::ave(fs$Weight,fs$TF,FUN=sum)
save_plot(PlotXT_MultiCircularBar(fs[,c("Ligand","TF","Spe")],topk=3),"PlotXT_MultiCircularBar",12,12)
lt <- stats::aggregate(Weight~Ligand+TF,data=lrt,sum); m <- xtabs(Weight~Ligand+TF,data=lt)
save_plot(PlotXT_Chord(m[,colSums(m)>0,drop=FALSE]),"PlotXT_Chord",12,12)
save_plot(Plot_EdgeBundle(lt[,c("Ligand","TF","Weight")]),"Plot_EdgeBundle")
g <- spax_grn_long(paths); cells <- unique(g$Cell); half <- cells[seq_len(length(cells)%/%2)]
save_plot(Plot_GRNVolcano(g[g$Cell %in% half,],g[!g$Cell %in% half,],label_lfc_cut=0.5,label_fdr_cut=0.5),"Plot_GRNVolcano")
message("ALL_PLOTS_DONE")
