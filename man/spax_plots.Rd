\name{spax_plots}
\alias{spax_plots}
\alias{spax_meta}
\alias{spax_xt}
\alias{spax_grn_long}
\alias{spax_sender_ccc}
\alias{spax_aggregate_ccc}
\alias{spax_receiver_signals}
\alias{spax_group_signals}
\alias{scPalette}
\alias{PlotSpa_Scatter}
\alias{PlotSpa_neighbor}
\alias{PlotSpa_SRVector}
\alias{PlotSpa_SenderLRCircle}
\alias{PlotSpa_Comparison}
\alias{PlotSpa_Comparison2}
\alias{PlotSpa_Scatterpie}
\alias{PlotSpa_Contour}
\alias{PlotXT_Alluvial}
\alias{PlotXT_Heatmap}
\alias{PlotXT_MultiCircularBar}
\alias{PlotXT_Chord}
\alias{Plot_DominantLR}
\alias{Plot_BubbleHeatmap}
\alias{Plot_MultiLayer_Singlecell}
\alias{Plot_Signaling_Radial}
\alias{Plot_GRNVolcano}
\alias{Plot_EdgeBundle}
\alias{Plot_FidSpe}
\title{Plotting Functions and Data Accessors}
\description{Plotting functions ported from the original SpaXTalk R package with the same
names, arguments and defaults, plus accessors that convert workflow outputs into their
input formats. Plotting packages are optional (Suggests). See docs/API.md section 9 for the
input of each plot and the differences from the original code.}
\usage{
spax_meta(state)
spax_xt(paths, level = c("cell", "aggregate", "annotation"))
spax_grn_long(grn, beta_thres = 0.005)
spax_sender_ccc(state, lr = NULL, receivers = NULL)
spax_aggregate_ccc(sender_ccc, flag = c("Receiver", "Sender", "LR"))
spax_receiver_signals(sender_ccc, receiver)
spax_group_signals(results, meta, features = NULL, groups = NULL, cluster_k = 3)
scPalette(n)
PlotSpa_Scatter(data, meta, colors = NULL, pt_size = 4, legend_name = "Specificity",
                plot_zero = FALSE)
PlotSpa_neighbor(meta, cell_names, dist_threshold = 50, point_size = 0.6,
                 neighbor_size = 1.4, sample_size = 6, label_size = 4, all_alpha = 0.25,
                 neighbor_alpha = 0.95, ncol = NULL, cell_palette = NULL)
PlotSpa_SRVector(data, meta, threshold = 0.02, local = FALSE, colors = NULL)
PlotSpa_SenderLRCircle(data, meta, features, target_type)
PlotSpa_Comparison(XT_results, path1, path2, meta, path_flag = "RT", value_flag = "XT",
                   sep = "=", colors_grad = NULL)
PlotSpa_Comparison2(CCC_mat, path1, path2, meta, mode = "ratio", pt_size = 3)
PlotSpa_Scatterpie(cluster_results, meta, pie_disp = "signal", topk = 5, pie_r = 5,
                   size_target = 3, size_others = 2, alpha_target = 0.6, alpha_others = 0.3)
PlotSpa_Contour(results, meta, target = NULL, logscale = TRUE, nlines = 10, pixel_um = NULL)
PlotXT_Alluvial(results, features = NULL, topk = 20, vertical = TRUE)
PlotXT_Heatmap(results, features = NULL, feature_flag = "Target", topk = 999)
PlotXT_MultiCircularBar(df, KeyFactors = NULL, topk = 5, label_max = NULL)
PlotXT_Chord(mat, orders = NULL, edge_colors = NULL)
Plot_DominantLR(results, flag = "LR", topk = 20)
Plot_BubbleHeatmap(results, thresh_quantile = 0.95, topk_Rec = 5)
Plot_MultiLayer_Singlecell(XT_filtered, x_scale = 1.0, y_gap = 1.0, rect_width = 0.9,
                           rect_height = 0.35, start_trim = 0.1, end_trim = 0.1,
                           arrow_len_cm = 0.15, abs_value = TRUE, layer_fill_colors = NULL,
                           border_darken_factor = 0.35, edge_width_range = c(0.4, 2.5),
                           box_linewidth = 0.8, label_size = 6, label_face = "bold",
                           show_layer_legend = TRUE)
Plot_Signaling_Radial(CCC_mat, meta, receiver_name = NULL, node_size = 6,
                      offset_step = 0.01, edge_trim = 0.1, arrow_len_mm = 3.5,
                      width_range = c(0.8, 3.5), node_palette = NULL,
                      no_communication_alpha = 0.45)
Plot_GRNVolcano(df1, df2, min_cells_per_group = 10, pseudocount = 1e-6, test = "wilcox",
                sig_lfc_cut = 1, sig_p_cut = 0.05, label_lfc_cut = 5, label_fdr_cut = 0.01,
                cols = c("Up-regulated" = "#D73027", "Down-regulated" = "#4575B4",
                         "No change" = "grey70"),
                label_size = 6, point_size = 1.5)
Plot_EdgeBundle(df, source_color = "#0072B2", target_color = "#D55E00",
                edge_colors = c("lightgray", "yellow", "red"), node_size = 4,
                text_size = 3, text_offset = 1.12, edge_width = 0.7, edge_alpha = 0.7,
                edge_strength = 0.6, legend_position = "right")
Plot_FidSpe(Aggr_XT_results, feature, mode = "Spe", topk = 20)
}
\arguments{
\item{state,paths,grn}{Workflow states (from spax_ccc or later, spax_paths, spax_grn).}
\item{level}{Cell-level paths (requires spax_paths(cellwise = TRUE)) or aggregated tables.}
\item{beta_thres}{Relative absolute-beta threshold, as in the original Process_GRN.}
\item{lr,receivers}{LR channels and receiver cells for sender-resolved CCC (default all).}
\item{sender_ccc}{Table returned by spax_sender_ccc.}
\item{flag}{Aggregation of the original Aggr_CCC_results.}
\item{receiver}{Receiver cell identifier.}
\item{pixel_um}{PlotSpa_Contour only: pixel width for irregular coordinates (default 20).}
\item{results,meta,features,groups,cluster_k,n,data,colors,pt_size,legend_name,plot_zero,cell_names,dist_threshold,point_size,neighbor_size,sample_size,label_size,all_alpha,neighbor_alpha,ncol,cell_palette,threshold,local,target_type,XT_results,path1,path2,path_flag,value_flag,sep,colors_grad,CCC_mat,mode,cluster_results,pie_disp,topk,pie_r,size_target,size_others,alpha_target,alpha_others,target,logscale,nlines,vertical,feature_flag,df,KeyFactors,label_max,mat,orders,edge_colors,thresh_quantile,topk_Rec,XT_filtered,x_scale,y_gap,rect_width,rect_height,start_trim,end_trim,arrow_len_cm,abs_value,layer_fill_colors,border_darken_factor,edge_width_range,box_linewidth,label_face,show_layer_legend,receiver_name,node_size,offset_step,edge_trim,arrow_len_mm,width_range,node_palette,no_communication_alpha,df1,df2,min_cells_per_group,pseudocount,test,sig_lfc_cut,sig_p_cut,label_lfc_cut,label_fdr_cut,cols,source_color,target_color,text_size,text_offset,edge_width,edge_alpha,edge_strength,legend_position,Aggr_XT_results,feature}{Arguments of the plotting functions ported from the original SpaXTalk package, with unchanged names, meanings and defaults (see docs/API.md section 9).}
}
\value{Accessors return data frames or (sparse) matrices. Plot functions return ggplot,
ggraph or ComplexHeatmap objects; PlotXT_Alluvial and PlotXT_Chord draw on the active device.}
\examples{
\dontrun{
meta <- spax_meta(ccc)
x <- spax_read_matrix(ccc, "ccc")
PlotSpa_Comparison2(x, "TGFA=EGFR", "AREG=ERBB2", meta, mode = "state")
xt <- spax_xt(paths, "cell")
Plot_MultiLayer_Singlecell(xt[xt$Cell == xt$Cell[1], ])
}
}
