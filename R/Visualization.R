# Plotting functions ported from the original SpaXTalk R package (R/Visualization.R,
# LithiumHou/SpaXTalk). Names, arguments, defaults, colours, sizes and themes are kept;
# inputs come from this workflow (see spax_meta, spax_xt, spax_sender_ccc,
# spax_aggregate_ccc, spax_receiver_signals, spax_grn_long, spax_group_signals,
# spax_read_matrix). Plotting packages are Suggests and are checked when a function runs.

scPalette <- function(n) {
  colorSpace <- c(
    '#E41A1C', '#377EB8', '#4DAF4A', '#984EA3', '#F29403', '#F781BF',
    '#BC9DCC', '#A65628', '#54B0E4', '#222F75', '#1B9E77', '#B2DF8A',
    '#E3BE00', '#FB9A99', '#E7298A', '#910241', '#00CDD1', '#A6CEE3',
    '#CE1261', '#5E4FA2', '#8CA77B', '#00441B', '#DEDC00', '#DCF0B9',
    '#8DD3C7', '#999999'
  )
  if (n <= length(colorSpace)) colorSpace[1:n] else grDevices::colorRampPalette(colorSpace)(n)
}

PlotSpa_Scatter <- function(data, meta, colors = NULL, pt_size = 4,
                            legend_name = "Specificity", plot_zero = FALSE) {
  .need(c("ggplot2", "ggnewscale"))
  df <- meta
  cells <- intersect(names(data), rownames(df))
  if (is.numeric(data)) {
    df$value <- 0
    df[cells, "value"] <- data[cells]
    active_cells <- if (plot_zero) cells else cells[df[cells, "value"] != 0]
    df <- df[order(df$value, decreasing = TRUE), ]
  } else {
    df$value <- NA_character_
    df[cells, "value"] <- as.character(data[cells])
    active_cells <- cells[!is.na(df[cells, "value"])]
    df$value <- factor(df$value, levels = unique(as.character(data)))
  }
  background_cells <- setdiff(rownames(df), active_cells)
  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data = df[background_cells, ], ggplot2::aes(x = x, y = y),
                        color = "lightgray", alpha = 0.4, size = pt_size - 1) +
    ggnewscale::new_scale("color") +
    ggplot2::geom_point(data = df[active_cells, ], ggplot2::aes(x = x, y = y, color = value),
                        alpha = 0.9, size = pt_size)
  if (is.numeric(data)) {
    if (is.null(colors)) colors <- c("yellow", "blue")
    p <- p + ggplot2::scale_color_gradientn(colors = colors, name = legend_name) +
      ggplot2::guides(color = ggplot2::guide_colorbar(order = 1))
  } else {
    value_levels <- levels(df$value)
    if (is.null(colors)) colors <- scPalette(length(value_levels))
    if (is.null(names(colors))) names(colors) <- value_levels
    p <- p + ggplot2::scale_color_manual(values = colors, limits = names(colors),
                                         name = legend_name, drop = FALSE) +
      ggplot2::guides(color = ggplot2::guide_legend(order = 1))
  }
  p + ggplot2::coord_fixed() + ggplot2::theme_bw() + ggplot2::theme(text = ggplot2::element_text(size = 24))
}

PlotSpa_neighbor <- function(meta, cell_names, dist_threshold = 50, point_size = 0.6,
                             neighbor_size = 1.4, sample_size = 6, label_size = 4,
                             all_alpha = 0.25, neighbor_alpha = 0.95, ncol = NULL,
                             cell_palette = NULL) {
  .need("ggplot2")
  if (!all(c("x", "y") %in% colnames(meta))) stop("meta must contain x and y columns.")
  if (is.null(rownames(meta))) stop("meta must have cell names as rownames.")
  cell_names <- as.character(cell_names)
  if (!length(cell_names)) stop("cell_names must contain at least one cell name.")
  missing_cells <- setdiff(cell_names, rownames(meta))
  if (length(missing_cells) > 0) stop("These cell_names are missing from meta rownames: ", paste(missing_cells, collapse = ", "))
  df <- meta
  df$cell <- rownames(df)
  df$x <- as.numeric(df$x); df$y <- as.numeric(df$y)
  df$annotation <- if ("annotation" %in% colnames(df)) as.character(df$annotation) else "Cell"
  df$annotation[is.na(df$annotation) | !nzchar(df$annotation)] <- "Unknown"
  df <- df[!is.na(df$x) & !is.na(df$y), ]
  if (length(setdiff(cell_names, df$cell)) > 0) stop("Some input cells have missing or non-numeric x/y coordinates.")
  sample_info <- data.frame(cell = cell_names, sample_label = paste0("Sample #", seq_along(cell_names)), stringsAsFactors = FALSE)
  sample_df <- df[match(sample_info$cell, df$cell), ]
  sample_df$sample_label <- sample_info$sample_label
  neighbor_list <- lapply(seq_len(nrow(sample_info)), function(i) {
    center <- df[df$cell == sample_info$cell[i], c("x", "y")]
    dist <- sqrt((df$x - center$x)^2 + (df$y - center$y)^2)
    neighbors <- df[dist <= dist_threshold & df$cell != sample_info$cell[i], ]
    neighbors$distance <- dist[match(neighbors$cell, df$cell)]
    neighbors$sample_cell <- rep(sample_info$cell[i], nrow(neighbors))
    neighbors$sample_label <- rep(sample_info$sample_label[i], nrow(neighbors))
    neighbors
  })
  neighbor_df <- do.call(rbind, neighbor_list)
  if (is.null(neighbor_df)) {
    neighbor_df <- df[0, ]; neighbor_df$distance <- numeric(0)
    neighbor_df$sample_cell <- character(0); neighbor_df$sample_label <- character(0)
  }
  if (nrow(neighbor_df) > 0) neighbor_df <- neighbor_df[!duplicated(neighbor_df$cell), ]
  annotations <- unique(df$annotation)
  if (is.null(cell_palette)) {
    cell_palette <- stats::setNames(scPalette(length(annotations)), annotations)
  } else if (is.null(names(cell_palette))) {
    names(cell_palette) <- annotations[seq_along(cell_palette)]
  }
  missing_annotations <- setdiff(annotations, names(cell_palette))
  if (length(missing_annotations) > 0) cell_palette <- c(cell_palette, stats::setNames(scPalette(length(missing_annotations)), missing_annotations))
  ggplot2::ggplot() +
    ggplot2::geom_point(data = df, ggplot2::aes(x = x, y = y, color = annotation), size = point_size, alpha = all_alpha, show.legend = TRUE) +
    ggplot2::geom_point(data = neighbor_df, ggplot2::aes(x = x, y = y, color = annotation), size = neighbor_size, alpha = neighbor_alpha, show.legend = FALSE) +
    ggplot2::geom_point(data = sample_df, ggplot2::aes(x = x, y = y), size = sample_size, shape = 21, fill = "#D73027", color = "black", stroke = 1, show.legend = FALSE) +
    ggplot2::geom_label(data = sample_df, ggplot2::aes(x = x, y = y, label = sample_label), size = label_size, linewidth = 0.2, fill = "white", color = "black", show.legend = FALSE) +
    ggplot2::scale_color_manual(values = cell_palette, name = "Cell type") +
    ggplot2::coord_fixed() + ggplot2::theme_bw() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.5),
                   text = ggplot2::element_text(family = "Arial", size = 18),
                   legend.text = ggplot2::element_text(size = 14, family = "Arial")) +
    ggplot2::labs(x = "x", y = "y")
}

PlotSpa_SRVector <- function(data, meta, threshold = 0.02, local = FALSE, colors = NULL) {
  .need(c("ggplot2", "RColorBrewer"))
  # data: sender x receiver matrix (spax_aggregate_ccc(spax_sender_ccc(...), "LR"))
  senders <- rownames(data)
  data_used <- Matrix::rowSums(data)
  sender_id <- max.col(as.matrix(data), ties.method = "first")
  receiver_of_sender <- colnames(data)[sender_id]
  df <- meta
  df$xend <- df$x; df$yend <- df$y
  df$value <- 0
  df[senders, "value"] <- data_used
  df$value <- df$value / max(df$value)
  df$value <- pmin(df$value, threshold)
  df[senders, "xend"] <- meta[receiver_of_sender, "x"]
  df[senders, "yend"] <- meta[receiver_of_sender, "y"]
  df$dx <- df$xend - df$x; df$dy <- df$yend - df$y
  df$xend_scaled <- df$x + df$value * df$dx
  df$yend_scaled <- df$y + df$value * df$dy
  sender_real <- rownames(df[df$value > 1e-4, ])
  non_senders <- setdiff(rownames(meta), sender_real)
  df <- df[order(df$value, decreasing = TRUE), ]
  if (is.null(colors)) colors <- RColorBrewer::brewer.pal(5, "Spectral")
  seg <- ggplot2::geom_segment(data = df[sender_real, ],
                               ggplot2::aes(x = x, y = y, xend = xend_scaled, yend = yend_scaled, color = value),
                               arrow = grid::arrow(length = grid::unit(0.15, "cm")), lineend = "round", linewidth = 0.7)
  if (local) {
    ggplot2::ggplot() + seg + ggplot2::scale_color_gradientn(colors = colors, name = "Strength") +
      ggplot2::coord_fixed() + ggplot2::theme_void() + ggplot2::theme(text = ggplot2::element_text(family = "Arial", size = 24))
  } else {
    ggplot2::ggplot() +
      ggplot2::geom_point(ggplot2::aes(x, y), data = df[non_senders, ], color = "lightgray", alpha = 0.2, size = 2, show.legend = FALSE) +
      seg + ggplot2::scale_color_gradientn(colors = colors, name = "Strength") +
      ggplot2::coord_fixed() + ggplot2::theme_void() +
      ggplot2::theme(text = ggplot2::element_text(family = "Arial", size = 24)) +
      ggplot2::labs(x = "x", y = "y")
  }
}

PlotSpa_SenderLRCircle <- function(data, meta, features, target_type) {
  .need(c("ggplot2", "ggforce"))
  # data: sender x LR (spax_aggregate_ccc(spax_sender_ccc(...), "Receiver"))
  features <- intersect(features, colnames(data))
  if (!length(features)) stop("No features found!")
  all_types <- unique(meta$annotation)
  median_x <- stats::aggregate(meta$x, list(meta$annotation), stats::median)
  median_y <- stats::aggregate(meta$y, list(meta$annotation), stats::median)
  colnames(median_x) <- colnames(median_y) <- c("Cluster", "value")
  node_coords <- data.frame(x = median_x$value, y = median_y$value, Sender = median_x$Cluster)
  rownames(node_coords) <- median_x$Cluster
  color_use <- scPalette(length(all_types)); names(color_use) <- all_types
  data_used <- Matrix::rowSums(data[, features, drop = FALSE])
  df <- meta
  df$color <- color_use[df$annotation]
  df$value <- 0
  df[rownames(data), "value"] <- data_used
  aggr_df <- stats::aggregate(df$value, list(df$annotation), sum)
  colnames(aggr_df) <- c("Sender", "Value")
  aggr_df$Sender <- as.character(aggr_df$Sender)
  aggr_df$xstart <- node_coords[aggr_df$Sender, "x"]; aggr_df$ystart <- node_coords[aggr_df$Sender, "y"]
  aggr_df$xend <- node_coords[target_type, "x"]; aggr_df$yend <- node_coords[target_type, "y"]
  aggr_df$Sender <- factor(aggr_df$Sender, levels = all_types)
  aggr_df$Receiver <- factor(target_type, levels = all_types)
  aggr_df$Value <- 3 * aggr_df$Value / max(aggr_df$Value) + 0.4
  aggr_df$Value[aggr_df$Value == 0.4] <- 0
  self_loops <- aggr_df[aggr_df$xstart == aggr_df$xend & aggr_df$ystart == aggr_df$yend, ]
  normal_edges <- aggr_df[!(aggr_df$xstart == aggr_df$xend & aggr_df$ystart == aggr_df$yend), ]
  diff_min <- min(abs(c(normal_edges$xstart - normal_edges$xend, normal_edges$ystart - normal_edges$yend)))
  self_loops$xstart <- self_loops$xstart - diff_min / 2
  ggplot2::ggplot() +
    ggplot2::geom_point(ggplot2::aes(x, y, color = annotation), data = df, alpha = 0.1, size = .25, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = color_use, name = "Cell Types") +
    ggplot2::theme(text = ggplot2::element_text(family = "Arial", size = 24)) +
    ggplot2::labs(x = "x", y = "y") +
    ggplot2::geom_curve(data = normal_edges, ggplot2::aes(x = xstart, y = ystart, xend = xend, yend = yend),
                        linewidth = normal_edges$Value, curvature = 0.25,
                        arrow = grid::arrow(length = grid::unit(0.15, "cm")), colour = color_use[normal_edges$Sender]) +
    ggforce::geom_arc(data = self_loops, ggplot2::aes(x0 = xstart, y0 = ystart, r = diff_min / 2, start = pi / 2, end = 5 * pi / 2),
                      color = color_use[self_loops$Sender], linewidth = self_loops$Value, inherit.aes = FALSE,
                      arrow = grid::arrow(length = grid::unit(0.15, "cm"))) +
    ggplot2::geom_point(ggplot2::aes(x, y, color = Sender), data = node_coords, size = 4, show.legend = TRUE) +
    ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 18))) +
    ggplot2::scale_color_manual(values = color_use, name = "Cell type") +
    ggplot2::coord_fixed() + ggplot2::theme_bw()
}

PlotXT_Alluvial <- function(results, features = NULL, topk = 20, vertical = TRUE) {
  .need("alluvial")
  colnames(results) <- c("Regulator", "Mediator", "Target", "Weight")
  if (is.null(features)) features <- unique(results$Target)
  CC_used <- results[results$Target %in% features, ]
  CC_used <- CC_used[order(CC_used$Weight, decreasing = TRUE), ]
  topk <- min(topk, nrow(CC_used))
  if (topk < 1) stop("No relationships remain after filtering `results`.", call. = FALSE)
  XT_toplot <- CC_used[seq_len(topk), , drop = FALSE]
  uf <- unique(XT_toplot$Regulator)
  col_map <- stats::setNames(scPalette(length(uf)), uf)
  alluvial::alluvial(XT_toplot[, 1:3], gap.width = 0.02, xw = 0.2, cw = 0.2, freq = XT_toplot$Weight,
                     border = NA, alpha = 0.75, col = col_map[XT_toplot$Regulator])
}

PlotSpa_Comparison <- function(XT_results, path1, path2, meta, path_flag = "RT", value_flag = "XT",
                               sep = "=", colors_grad = NULL) {
  .need("tidyr")
  if (path_flag == "LR") {
    XT_results$RT <- paste0(XT_results$Ligand, sep, XT_results$Receptor)
  } else if (path_flag == "RT") {
    XT_results$RT <- paste0(XT_results$Receptor, sep, XT_results$TF)
  } else {
    XT_results$RT <- paste0(XT_results$Ligand, sep, XT_results$Receptor, sep, XT_results$TF)
  }
  XT_used1 <- XT_results[XT_results$RT %in% path1, ]; XT_used1$class <- "Path1"
  XT_used2 <- XT_results[XT_results$RT %in% path2, ]; XT_used2$class <- "Path2"
  XT_used <- rbind(XT_used1, XT_used2)
  col <- if (value_flag == "CCC") "Value" else if (value_flag == "GRN") "beta" else "Weight"
  XT_used <- stats::aggregate(XT_used[[col]], list(XT_used$Cell, XT_used$class), sum)
  colnames(XT_used) <- c("Cell", "Path", "Weight")
  XT_used <- XT_used[XT_used$Weight > 1e-6, ]
  XT_ext <- as.data.frame(tidyr::pivot_wider(XT_used, names_from = Path, values_from = Weight))
  XT_ext[is.na(XT_ext)] <- 0
  for (p in c("Path1", "Path2")) if (!p %in% names(XT_ext)) XT_ext[[p]] <- 0
  XT_ext$ratio <- 2 * XT_ext[["Path1"]] / (XT_ext[["Path1"]] + XT_ext[["Path2"]]) - 1
  ratio <- stats::setNames(XT_ext$ratio, XT_ext$Cell)
  mycolor <- if (is.null(colors_grad)) c("red", "yellow", "green", "lightblue", "purple") else colors_grad
  PlotSpa_Scatter(data = ratio, meta = meta, colors = mycolor, pt_size = 2, legend_name = "Ratio", plot_zero = TRUE)
}

PlotSpa_Comparison2 <- function(CCC_mat, path1, path2, meta, mode = "ratio", pt_size = 3) {
  x <- CCC_mat[, path1]; y <- CCC_mat[, path2]
  exped <- names(x[x > 0 | y > 0])
  if (mode == "ratio") {
    values <- (2 * x / (x + y) - 1)[exped]
    legname <- gsub("=", "-", paste0(path1, " vs \n ", path2, " ratio"))
    PlotSpa_Scatter(data = values, meta = meta, colors = c("blue", "pink", "red"), pt_size = pt_size + 0.5,
                    legend_name = legname, plot_zero = TRUE)
  } else {
    cases <- gsub("=", "_", c("No activation", paste0(path1, " only"), paste0(path2, " only"), "Coexistance"))
    values <- cases[((x > 0) + 2 * (y > 0)) + 1]
    names(values) <- names(x)
    colors <- stats::setNames(c("lightgray", "#4C72B0", "#DD8452", "#55A868"), cases)
    PlotSpa_Scatter(data = values, meta = meta, colors = colors, pt_size = pt_size, legend_name = NULL, plot_zero = TRUE)
  }
}

PlotXT_Heatmap <- function(results, features = NULL, feature_flag = "Target", topk = 999) {
  .need(c("ComplexHeatmap", "grid"))
  colnames(results) <- c("Regulator", "Mediator", "Target", "Weight")
  other_cols <- setdiff(colnames(results), feature_flag)
  results_TG <- if (!is.null(features)) results[results[[feature_flag]] %in% features, ] else results
  if (nrow(results_TG) == 0) stop("No relationships remain after filtering `results`.", call. = FALSE)
  results_aggr <- stats::aggregate(results_TG$Weight, list(results_TG[[other_cols[1]]], results_TG[[other_cols[2]]]), sum)
  colnames(results_aggr) <- c("Var1", "Var2", "Value")
  temp_mat <- .df_mat(results_aggr, "Var1", "Var2", "Value")
  legend_name <- "Fidelity"
  temp_mat[is.na(temp_mat)] <- 0
  temp_mat <- temp_mat / sum(temp_mat)
  temp_mat2 <- temp_mat[order(apply(temp_mat / sum(temp_mat), 1, mean), decreasing = TRUE),
                        order(apply(temp_mat / sum(temp_mat), 2, mean), decreasing = TRUE), drop = FALSE]
  temp_mat2 <- temp_mat2[, seq_len(min(topk, ncol(temp_mat2))), drop = FALSE]
  temp_mat2 <- temp_mat2[seq_len(min(topk, nrow(temp_mat2))), , drop = FALSE]
  ra <- ComplexHeatmap::rowAnnotation(Fid = ComplexHeatmap::anno_boxplot(temp_mat2 / sum(temp_mat2), height = grid::unit(4, "cm")))
  ha <- ComplexHeatmap::HeatmapAnnotation(Fid = ComplexHeatmap::anno_boxplot(temp_mat2 / sum(temp_mat2), which = "column", height = grid::unit(4, "cm")))
  ComplexHeatmap::Heatmap(temp_mat2, right_annotation = ra, top_annotation = ha, cluster_rows = TRUE, cluster_columns = TRUE,
                          name = legend_name, row_names_gp = grid::gpar(fontsize = 18), column_names_gp = grid::gpar(fontsize = 18))
}

Plot_DominantLR <- function(results, flag = "LR", topk = 20) {
  .need(c("ggplot2", "forcats"))
  # results: receiver x LR (spax_read_matrix(state, "ccc")) or sender x LR (spax_aggregate_ccc(..., "Receiver"))
  flag <- match.arg(flag, c("LR", "Ligand", "Receptor"))
  Ligands <- sub("=.*", "", colnames(results)); Receptors <- sub(".*=", "", colnames(results))
  LR_strength <- Matrix::colSums(results)
  CCC_sum_LR <- switch(flag, Ligand = tapply(LR_strength, Ligands, sum), Receptor = tapply(LR_strength, Receptors, sum), LR = LR_strength)
  df <- data.frame(Signal = names(CCC_sum_LR), Strength = as.numeric(CCC_sum_LR))
  topk <- min(topk, nrow(df))
  if (topk < 1) stop("`results` does not contain any signals to plot.", call. = FALSE)
  df <- df[order(df$Strength, decreasing = TRUE), ][seq_len(topk), , drop = FALSE]
  df$Signal <- forcats::fct_reorder(df$Signal, df$Strength)
  ggplot2::ggplot(data = df, ggplot2::aes(x = Signal, y = Strength, fill = Signal)) +
    ggplot2::coord_flip() + ggplot2::geom_bar(stat = "identity", color = "black") + ggplot2::theme_bw() +
    ggplot2::labs(y = "Total strength", x = "CCC signal") +
    ggplot2::theme(text = ggplot2::element_text(family = "Arial", size = 24)) +
    ggplot2::theme(legend.position = "none")
}

PlotSpa_Scatterpie <- function(cluster_results, meta, pie_disp = "signal", topk = 5, pie_r = 5,
                               size_target = 3, size_others = 2, alpha_target = 0.6, alpha_others = 0.3) {
  .need(c("ggplot2", "ggnewscale", "scatterpie"))
  pie_disp <- tolower(pie_disp)
  group_names <- names(cluster_results)
  group_color <- stats::setNames(scPalette(length(group_names)), group_names)
  Cellid <- do.call(rbind, lapply(group_names, function(x) data.frame(Cell = cluster_results[[x]][["Cells"]], Type = x)))
  Cellid$x <- meta[Cellid$Cell, "x"]; Cellid$y <- meta[Cellid$Cell, "y"]
  other_cells <- setdiff(rownames(meta), Cellid$Cell)
  median_x <- stats::aggregate(Cellid$x, list(Cellid$Type), stats::median)
  median_y <- stats::aggregate(Cellid$y, list(Cellid$Type), stats::median)
  colnames(median_x) <- colnames(median_y) <- c("Group", "value")
  node_coords <- data.frame(Group = median_x$Group, x = median_x$value, y = median_y$value)
  Signal_df <- do.call(rbind, lapply(group_names, function(x) {
    tab <- if (pie_disp == "signal") cluster_results[[x]][["Signals"]] else cluster_results[[x]][["Targets"]]
    data.frame(Signal = tab[[1]], Value = tab[["Value"]], Group = x)
  }))
  Signal_mat <- .df_mat(Signal_df, "Group", "Signal", "Value")
  Signal_mat[is.na(Signal_mat)] <- 0
  topk <- min(topk, ncol(Signal_mat))
  df_topk <- do.call(rbind, lapply(rownames(Signal_mat), function(g) {
    row <- Signal_mat[g, ]; o <- order(row, decreasing = TRUE)[seq_len(topk)]
    data.frame(Group = g, Signal = colnames(Signal_mat)[o], Value = as.numeric(row[o]))
  }))
  Signal_mat_filtered <- .df_mat(df_topk, "Group", "Signal", "Value")
  Signal_mat_filtered[is.na(Signal_mat_filtered)] <- 0
  df_target <- cbind(node_coords, Signal_mat_filtered[node_coords$Group, , drop = FALSE])
  signal_used <- colnames(Signal_mat_filtered)
  palette_size <- length(group_names) + length(signal_used)
  signal_color <- scPalette(palette_size)[(length(group_names) + 1):palette_size]
  names(signal_color) <- signal_used
  ggplot2::ggplot() +
    ggplot2::geom_point(data = meta[other_cells, ], ggplot2::aes(x = x, y = y), alpha = alpha_others, size = size_others, color = "lightgray") +
    ggnewscale::new_scale("color") +
    ggplot2::geom_point(data = Cellid, ggplot2::aes(x = x, y = y, color = Type), alpha = alpha_target, size = size_target) +
    ggplot2::scale_color_manual(values = group_color, name = "Group") +
    ggnewscale::new_scale("color") +
    scatterpie::geom_scatterpie(data = df_target, ggplot2::aes(x = x, y = y, r = pie_r), cols = signal_used) +
    ggplot2::scale_fill_manual(values = signal_color, name = ifelse(pie_disp == "signal", "Signal", "Target")) +
    ggplot2::coord_fixed() + ggplot2::theme_bw() + ggplot2::theme(text = ggplot2::element_text(size = 24)) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank()) + ggplot2::theme(axis.text.y = ggplot2::element_blank())
}

PlotXT_MultiCircularBar <- function(df, KeyFactors = NULL, topk = 5, label_max = NULL) {
  .need(c("ggplot2", "dplyr"))
  colnames(df) <- c("individual", "group", "Specificity")
  KeyFactors <- if (is.null(KeyFactors)) unique(df$group) else intersect(KeyFactors, df$group)
  df <- df[df$group %in% KeyFactors, ]
  data <- c()
  for (type in KeyFactors) {
    temp_df <- df[df$group == type, ]
    temp_df <- temp_df[order(temp_df$Specificity, decreasing = TRUE), ]
    data <- rbind(data, temp_df[1:topk, ])
  }
  colnames(data) <- c("individual", "group", "value")
  data$group <- as.factor(data$group)
  rownames(data) <- NULL
  empty_bar <- 3
  to_add <- data.frame(matrix(NA, empty_bar * nlevels(data$group), ncol(data)))
  colnames(to_add) <- colnames(data)
  to_add$group <- rep(levels(data$group), each = empty_bar)
  data <- rbind(data, to_add)
  data <- data[order(data$group), ]
  data$id <- seq(1, nrow(data))
  label_data <- data
  number_of_bar <- nrow(label_data)
  angle <- 90 - 360 * (label_data$id - 0.5) / number_of_bar
  label_data$hjust <- ifelse(angle < -90, 1, 0)
  label_data$angle <- ifelse(angle < -90, angle + 180, angle)
  base_data <- data |> dplyr::group_by(group) |> dplyr::summarize(start = min(id), end = max(id) - empty_bar) |>
    dplyr::rowwise() |> dplyr::mutate(title = mean(c(start, end)))
  if (is.null(label_max)) label_max <- signif(max(data$value, na.rm = TRUE) * 1.25, 2)
  seg <- function(level) ggplot2::geom_segment(data = base_data, ggplot2::aes(x = start, y = label_max * level, xend = end, yend = label_max * level),
                                               colour = "grey", alpha = 1, linewidth = 0.3, inherit.aes = FALSE)
  ggplot2::ggplot(data, ggplot2::aes(x = as.factor(id), y = value, fill = group)) +
    ggplot2::geom_bar(ggplot2::aes(x = as.factor(id), y = value, fill = group), stat = "identity") +
    seg(0.8) + seg(0.6) + seg(0.4) + seg(0.2) +
    ggplot2::annotate("text", x = rep(max(data$id), 4), y = c(label_max * 0.2, label_max * 0.4, label_max * 0.6, label_max * 0.8),
                      label = paste0("Spe=", label_max * c(0.2, 0.4, 0.6, 0.8)), color = "black", size = 7.5, angle = 0, fontface = "bold", hjust = 1) +
    ggplot2::geom_bar(ggplot2::aes(x = as.factor(id), y = value, fill = group), stat = "identity") +
    ggplot2::ylim(-0.8 * label_max, 1.1 * label_max) + ggplot2::theme_void() +
    ggplot2::theme(legend.position = "none", axis.text = ggplot2::element_blank(), axis.title = ggplot2::element_blank(), panel.grid = ggplot2::element_blank()) +
    ggplot2::coord_polar() +
    ggplot2::geom_text(data = label_data, ggplot2::aes(x = id, y = label_max, label = individual, hjust = hjust),
                       color = "black", fontface = "bold", alpha = 1, size = 12, angle = label_data$angle, inherit.aes = FALSE) +
    ggplot2::geom_segment(data = base_data, ggplot2::aes(x = start, y = -0.15 * label_max, xend = end, yend = -0.15 * label_max),
                          colour = "black", alpha = 1, linewidth = 0.6, inherit.aes = FALSE) +
    ggplot2::geom_text(data = base_data, ggplot2::aes(x = title, y = -0.5 * label_max, label = group),
                       hjust = 0.5, colour = "black", alpha = 1, size = 12, fontface = "bold", inherit.aes = FALSE)
}

PlotXT_Chord <- function(mat, orders = NULL, edge_colors = NULL) {
  .need("circlize")
  if (is.null(orders)) orders <- c(rownames(mat), colnames(mat))
  mat_transposed <- as.matrix(Matrix::t(mat))
  circlize::circos.clear()
  args <- list(mat_transposed, transparency = 0.25, order = orders, big.gap = 30, annotationTrack = "grid",
               annotationTrackHeight = 0.05, preAllocateTracks = 1)
  if (!is.null(edge_colors)) args$col <- edge_colors
  do.call(circlize::chordDiagram, args)
  circlize::circos.track(track.index = 1, panel.fun = function(x, y) {
    xlim <- circlize::get.cell.meta.data("xlim"); xplot <- circlize::get.cell.meta.data("xplot")
    ylim <- circlize::get.cell.meta.data("ylim"); sector.name <- circlize::get.cell.meta.data("sector.index")
    if (abs(xplot[2] - xplot[1]) < 15) {
      circlize::circos.text(mean(xlim), ylim[1], sector.name, facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), col = "blue", cex = 2.5)
    } else {
      circlize::circos.text(mean(xlim), ylim[1], sector.name, facing = "inside", niceFacing = TRUE, adj = c(0.5, 0), col = "blue", cex = 2.5)
    }
  }, bg.border = NA)
}

Plot_BubbleHeatmap <- function(results, thresh_quantile = 0.95, topk_Rec = 5) {
  .need(c("ggplot2", "dplyr"))
  colnames(results) <- c("varx", "vary", "varz", "value")
  cutoff <- stats::quantile(results$value, thresh_quantile, na.rm = TRUE)
  results_used <- results[results$value >= cutoff, ]
  df_pair <- results_used |> dplyr::group_by(varx, varz, vary) |> dplyr::summarise(v = sum(value), .groups = "drop")
  df_bubble <- df_pair |> dplyr::group_by(varx, varz) |>
    dplyr::summarise(total_value = sum(v), winner_vary = vary[which.max(v)], .groups = "drop")
  top_vary <- df_bubble |> dplyr::count(winner_vary, sort = TRUE) |> dplyr::slice_head(n = topk_Rec) |> dplyr::pull(winner_vary)
  varx_all <- sort(unique(df_bubble$varx))
  df_bubble2 <- df_bubble |> dplyr::mutate(
    winner_vary_collapsed = ifelse(winner_vary %in% top_vary, winner_vary, "Others"),
    winner_vary_collapsed = factor(winner_vary_collapsed, levels = c(top_vary, "Others")),
    varx = factor(varx, levels = rev(varx_all)))
  ggplot2::ggplot(df_bubble2, ggplot2::aes(x = varz, y = varx)) +
    ggplot2::geom_point(ggplot2::aes(size = total_value, color = winner_vary_collapsed), alpha = 0.8) +
    ggplot2::scale_size_continuous(range = c(3, 10)) + ggplot2::theme_bw() +
    ggplot2::theme(text = ggplot2::element_text(size = 18)) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1)) +
    ggplot2::theme(legend.text = ggplot2::element_text(size = 18, family = "Arial")) +
    ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 7))) +
    ggplot2::labs(x = "Target", y = "Signal", size = "Total Strength", color = "Dominant Receptor")
}

PlotSpa_Contour <- function(results, meta, target = NULL, logscale = TRUE, nlines = 10, pixel_um = NULL) {
  .need("ggplot2")
  target <- if (is.null(target)) colnames(results) else intersect(target, colnames(results))
  if (length(target) == 0) stop("No requested `target` columns were found in `results`.", call. = FALSE)
  results_filtered <- as.matrix(results[, target, drop = FALSE])
  values <- if (ncol(results_filtered) > 1) rowSums(results_filtered) else results_filtered[, 1]
  names(values) <- rownames(results_filtered)
  df <- meta
  df$Value <- 0
  cells <- intersect(names(values), rownames(df))
  df[cells, "Value"] <- values[cells]
  # geom_raster needs a regular lattice (binned units). Irregular single-cell coordinates are
  # summed into square pixels of pixel_um (default 20) before the optional log transform.
  on_lattice <- function(v) {
    u <- sort(unique(v)); if (length(u) < 2) return(TRUE)
    d <- min(diff(u)); all(abs((u - u[1]) / d - round((u - u[1]) / d)) < 1e-6)
  }
  if (!is.null(pixel_um) || !(on_lattice(df$x) && on_lattice(df$y))) {
    if (is.null(pixel_um)) pixel_um <- 20
    px <- (floor(df$x / pixel_um) + 0.5) * pixel_um; py <- (floor(df$y / pixel_um) + 0.5) * pixel_um
    df <- stats::aggregate(list(Value = df$Value), list(x = px, y = py), sum)
  }
  if (logscale) df$Value <- log1p(df$Value)
  df$Value[is.na(df$Value)] <- 0
  df$Value[is.infinite(df$Value)] <- 0
  ggplot2::ggplot(data = df) + ggplot2::geom_raster(ggplot2::aes(x = x, y = y, fill = Value)) +
    ggplot2::scale_fill_viridis_c() + ggplot2::theme_bw() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_line(color = "grey85"), panel.grid.minor.x = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_blank(), axis.title = ggplot2::element_blank(),
                   legend.position = "top", text = ggplot2::element_text(family = "Arial", size = 24))
}

Plot_MultiLayer_Singlecell <- function(XT_filtered, x_scale = 1.0, y_gap = 1.0, rect_width = 0.9, rect_height = 0.35,
                                       start_trim = 0.1, end_trim = 0.1, arrow_len_cm = 0.15, abs_value = TRUE,
                                       layer_fill_colors = NULL, border_darken_factor = 0.35, edge_width_range = c(0.4, 2.5),
                                       box_linewidth = 0.8, label_size = 6, label_face = "bold", show_layer_legend = TRUE) {
  .need(c("ggplot2", "scales", "colorspace"))
  layer_levels <- c("Target", "Receptor", "Ligand")
  if (isTRUE(abs_value)) {XT_filtered$Value <- abs(XT_filtered$Value); XT_filtered$beta <- abs(XT_filtered$beta)}
  edge1 <- data.frame(from_name = XT_filtered$Ligand, from_layer = "Ligand", to_name = XT_filtered$Receptor, to_layer = "Receptor",
                      weight_abs = XT_filtered$Value, weight = XT_filtered$Value / sum(XT_filtered$Value))
  edge1 <- edge1[!duplicated(edge1), ]
  edge2 <- data.frame(from_name = XT_filtered$Receptor, from_layer = "Receptor", to_name = XT_filtered$TF, to_layer = "Target",
                      weight_abs = XT_filtered$beta, weight = XT_filtered$beta / sum(XT_filtered$beta))
  edge2 <- edge2[!duplicated(edge2), ]
  edges <- rbind(edge1, edge2)
  nodes <- unique(rbind(data.frame(node_name = edges$from_name, layer = edges$from_layer),
                        data.frame(node_name = edges$to_name, layer = edges$to_layer)))
  nodes$layer <- factor(nodes$layer, levels = layer_levels)
  nodes$node_id <- paste(nodes$node_name, as.character(nodes$layer), sep = "__")
  nodes_pos <- do.call(rbind, lapply(split(nodes, nodes$layer), function(g) {
    g <- g[order(g$node_name), , drop = FALSE]
    if (!nrow(g)) return(g)
    g$x <- (seq_len(nrow(g)) - (nrow(g) + 1) / 2) * x_scale; g$y <- as.numeric(g$layer) * y_gap; g
  }))
  nodes_rect <- transform(nodes_pos, xmin = x - rect_width / 2, xmax = x + rect_width / 2,
                          ymin = y - rect_height / 2, ymax = y + rect_height / 2)
  edges$from_i <- as.numeric(factor(edges$from_layer, levels = layer_levels))
  edges$to_i <- as.numeric(factor(edges$to_layer, levels = layer_levels))
  edges$from_id <- paste(edges$from_name, edges$from_layer, sep = "__")
  edges$to_id <- paste(edges$to_name, edges$to_layer, sep = "__")
  edges <- edges[abs(edges$from_i - edges$to_i) == 1, ]
  pos <- nodes_pos[, c("node_id", "x", "y")]
  edges$x_from <- pos$x[match(edges$from_id, pos$node_id)]; edges$y_from <- pos$y[match(edges$from_id, pos$node_id)]
  edges$x_to <- pos$x[match(edges$to_id, pos$node_id)]; edges$y_to <- pos$y[match(edges$to_id, pos$node_id)]
  edges <- edges[stats::complete.cases(edges[, c("x_from", "y_from", "x_to", "y_to")]), ]
  going_down <- edges$y_from > edges$y_to
  edges$y_start <- ifelse(going_down, edges$y_from - start_trim, edges$y_from + start_trim)
  edges$y_end <- ifelse(going_down, edges$y_to + end_trim, edges$y_to - end_trim)
  edges$x_start <- edges$x_from; edges$x_end <- edges$x_to
  if (is.null(layer_fill_colors)) {
    layer_fill_colors <- stats::setNames(scales::hue_pal()(length(layer_levels)), layer_levels)
  } else if (is.null(names(layer_fill_colors))) {
    stop("layer_fill_colors must be a named vector, e.g. c(top='#...', middle='#...', bottom='#...').")
  }
  layer_border_colors <- colorspace::darken(layer_fill_colors, amount = border_darken_factor)
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = edges, ggplot2::aes(x = x_start, y = y_start, xend = x_end, yend = y_end, linewidth = weight),
                          arrow = grid::arrow(length = grid::unit(arrow_len_cm, "cm"), type = "closed"), lineend = "round") +
    ggplot2::geom_rect(data = nodes_rect, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = layer, color = layer),
                       linewidth = box_linewidth) +
    ggplot2::geom_text(data = nodes_pos, ggplot2::aes(x = x, y = y, label = node_name), size = label_size, fontface = label_face) +
    ggplot2::scale_fill_manual(values = layer_fill_colors, name = "Layer") +
    ggplot2::scale_color_manual(values = layer_border_colors, guide = "none") +
    ggplot2::scale_linewidth(range = edge_width_range, name = "Fidelity/Specificity") +
    ggplot2::scale_y_continuous(breaks = sort(unique(nodes_pos$y)), labels = layer_levels, expand = ggplot2::expansion(mult = 0.35)) +
    ggplot2::labs(x = NULL, y = NULL) + ggplot2::coord_cartesian() + ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.text.x = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   text = ggplot2::element_text(size = 24), legend.text = ggplot2::element_text(size = 24))
  if (!isTRUE(show_layer_legend)) p <- p + ggplot2::guides(fill = "none")
  p
}

Plot_Signaling_Radial <- function(CCC_mat, meta, receiver_name = NULL, node_size = 6, offset_step = 0.01, edge_trim = 0.1,
                                  arrow_len_mm = 3.5, width_range = c(0.8, 3.5), node_palette = NULL, no_communication_alpha = 0.45) {
  .need("ggplot2")
  # CCC_mat: LR x "sender=receiver" (spax_receiver_signals(spax_sender_ccc(...), receiver))
  if (!all(c("x", "y", "annotation") %in% colnames(meta))) stop("meta must contain x, y, and annotation columns.")
  CCC_mat <- as.matrix(CCC_mat)
  if (is.null(rownames(CCC_mat)) || is.null(colnames(CCC_mat))) stop("CCC_mat must have ligand=receptor rownames and sender=receiver colnames.")
  sender_receiver <- colnames(CCC_mat)
  has_receiver <- grepl("=", sender_receiver, fixed = TRUE)
  senders <- ifelse(has_receiver, sub("=.*", "", sender_receiver), sender_receiver)
  parsed_receivers <- ifelse(has_receiver, sub(".*=", "", sender_receiver), NA_character_)
  if (is.null(receiver_name)) {
    receiver_name <- unique(parsed_receivers[!is.na(parsed_receivers) & nzchar(parsed_receivers)])
    if (length(receiver_name) != 1) stop("receiver_name must be supplied when CCC_mat colnames do not contain one shared receiver.")
  }
  receiver_name <- as.character(receiver_name[1])
  node_names <- unique(c(senders, receiver_name))
  missing_nodes <- setdiff(node_names, rownames(meta))
  if (length(missing_nodes) > 0) stop("These sender/receiver cells are missing from meta rownames: ", paste(missing_nodes, collapse = ", "))
  signals <- as.data.frame(as.table(CCC_mat), stringsAsFactors = FALSE)
  colnames(signals) <- c("signal_type", "sender_receiver", "strength")
  signals$sender <- senders[match(signals$sender_receiver, sender_receiver)]
  signals$receiver <- receiver_name
  coords_std <- data.frame(node = node_names, x = as.numeric(meta[node_names, "x"]), y = as.numeric(meta[node_names, "y"]))
  coords_std <- coords_std[!is.na(coords_std$x) & !is.na(coords_std$y), ]
  types_std <- data.frame(node = node_names, cell_type = as.character(meta[node_names, "annotation"]))
  types_std$cell_type[is.na(types_std$cell_type) | !nzchar(types_std$cell_type)] <- "Unknown"
  edges <- signals[!is.na(signals$strength) & is.finite(signals$strength) & signals$strength > 0, c("sender", "receiver", "signal_type", "strength")]
  edges$x_s <- coords_std$x[match(edges$sender, coords_std$node)]; edges$y_s <- coords_std$y[match(edges$sender, coords_std$node)]
  edges$x_r <- coords_std$x[match(edges$receiver, coords_std$node)]; edges$y_r <- coords_std$y[match(edges$receiver, coords_std$node)]
  edges <- edges[stats::complete.cases(edges[, c("x_s", "y_s", "x_r", "y_r")]), ]
  diag_len <- sqrt(diff(range(coords_std$x))^2 + diff(range(coords_std$y))^2)
  if (!is.finite(diag_len) || diag_len == 0) diag_len <- 1
  offset_step <- offset_step * diag_len
  trim_start <- edge_trim * diag_len; trim_end <- edge_trim * diag_len
  if (nrow(edges) > 0) {
    grp <- paste(edges$sender, edges$receiver)
    k <- stats::ave(seq_len(nrow(edges)), grp, FUN = length); i <- stats::ave(seq_len(nrow(edges)), grp, FUN = seq_along)
    offset_dist <- (i - (k + 1) / 2) * offset_step
    dx <- edges$x_r - edges$x_s; dy <- edges$y_r - edges$y_s; len <- sqrt(dx^2 + dy^2)
    nx <- ifelse(len > 0, -dy / len, 0); ny <- ifelse(len > 0, dx / len, 0)
    x_s_off <- edges$x_s + nx * offset_dist; y_s_off <- edges$y_s + ny * offset_dist
    x_r_off <- edges$x_r + nx * offset_dist; y_r_off <- edges$y_r + ny * offset_dist
    dx2 <- x_r_off - x_s_off; dy2 <- y_r_off - y_s_off; L <- sqrt(dx2^2 + dy2^2)
    ux <- ifelse(L > 0, dx2 / L, 0); uy <- ifelse(L > 0, dy2 / L, 0)
    trim_total <- trim_start + trim_end
    trim_scale <- ifelse(L > 0 & trim_total >= L, 0.9 * L / trim_total, 1)
    edges$x_start <- x_s_off + trim_start * trim_scale * ux; edges$y_start <- y_s_off + trim_start * trim_scale * uy
    edges$x_end <- x_r_off - trim_end * trim_scale * ux; edges$y_end <- y_r_off - trim_end * trim_scale * uy
  } else {
    edges$x_start <- edges$y_start <- edges$x_end <- edges$y_end <- numeric(0)
  }
  edges$signal_type <- gsub("=", " - ", edges$signal_type)
  active_senders <- unique(edges$sender)
  nodes_plot <- merge(coords_std, types_std, by = "node", sort = FALSE)
  nodes_plot$role <- ifelse(nodes_plot$node == receiver_name, "receiver", "sender")
  nodes_plot$has_signal <- nodes_plot$node == receiver_name | nodes_plot$node %in% active_senders
  nodes_plot$node_group <- ifelse(nodes_plot$role == "sender" & !nodes_plot$has_signal, "No communication", nodes_plot$cell_type)
  nodes_plot$node_alpha <- ifelse(nodes_plot$node_group == "No communication", no_communication_alpha, 1)
  if (is.null(node_palette)) {
    node_groups <- unique(nodes_plot$node_group); cell_groups <- node_groups[node_groups != "No communication"]
    node_palette <- character(0)
    if (length(cell_groups) > 0) node_palette <- stats::setNames(scPalette(length(cell_groups)), cell_groups)
    if ("No communication" %in% node_groups) node_palette <- c(node_palette, "No communication" = "grey70")
  } else {
    if (is.null(names(node_palette))) names(node_palette) <- unique(nodes_plot$cell_type)[seq_along(node_palette)]
    missing_groups <- setdiff(unique(nodes_plot$node_group), names(node_palette))
    if ("No communication" %in% missing_groups) {node_palette <- c(node_palette, "No communication" = "grey70"); missing_groups <- setdiff(missing_groups, "No communication")}
    if (length(missing_groups) > 0) node_palette <- c(node_palette, stats::setNames(scPalette(length(missing_groups)), missing_groups))
  }
  ggplot2::ggplot() +
    ggplot2::geom_point(data = nodes_plot, ggplot2::aes(x = x, y = y, fill = node_group, alpha = node_alpha), size = node_size, shape = 21, color = "black", stroke = 1) +
    ggplot2::geom_segment(data = edges, ggplot2::aes(x = x_start, y = y_start, xend = x_end, yend = y_end, color = signal_type, linewidth = strength),
                          arrow = grid::arrow(length = grid::unit(arrow_len_mm, "mm"), type = "closed"), lineend = "round", alpha = 0.9) +
    ggplot2::scale_fill_manual(values = node_palette, name = "Sender cell type") + ggplot2::scale_alpha_identity() +
    ggplot2::scale_linewidth(range = width_range, name = "CCC Strength") + ggplot2::coord_equal() + ggplot2::theme_void(base_size = 14) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.text.x = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   text = ggplot2::element_text(family = "Arial", size = 18), legend.text = ggplot2::element_text(size = 18, family = "Arial")) +
    ggplot2::labs(color = "Ligand - Receptor", x = NULL, y = NULL)
}

Plot_GRNVolcano <- function(df1, df2, min_cells_per_group = 10, pseudocount = 1e-6, test = "wilcox", sig_lfc_cut = 1,
                            sig_p_cut = 0.05, label_lfc_cut = 5, label_fdr_cut = 0.01,
                            cols = c("Up-regulated" = "#D73027", "Down-regulated" = "#4575B4", "No change" = "grey70"),
                            label_size = 6, point_size = 1.5) {
  .need(c("ggplot2", "ggrepel"))
  # df1, df2: spax_grn_long() of two samples (Cell, Gene = receptor=TF edge, beta)
  prep <- function(d, s) {
    d <- d[, c("Cell", "Gene", "beta")]; colnames(d) <- c("Cell", "Gene", "Value")
    d$Value <- abs(d$Value); d$Spe <- d$Value / stats::ave(d$Value, d$Cell, FUN = sum); d$Sample <- s; d
  }
  x <- rbind(prep(df1, "S1"), prep(df2, "S2"))
  x$Cell <- as.character(x$Cell); x$Gene <- as.character(x$Gene); x$Value <- as.numeric(x$Value)
  res <- do.call(rbind, lapply(split(x, x$Gene), function(d) {
    v1 <- d$Value[d$Sample == "S1"]; v2 <- d$Value[d$Sample == "S2"]
    n1 <- sum(!is.na(v1)); n2 <- sum(!is.na(v2))
    mean1 <- mean(v1, na.rm = TRUE); mean2 <- mean(v2, na.rm = TRUE)
    if (n1 < min_cells_per_group || n2 < min_cells_per_group) {
      return(data.frame(Gene = d$Gene[1], n1 = n1, n2 = n2, mean1 = mean1, mean2 = mean2, log2FC = NA_real_, p_value = NA_real_))
    }
    p <- tryCatch(if (test == "wilcox") stats::wilcox.test(v2, v1)$p.value else stats::t.test(v2, v1)$p.value, error = function(e) NA_real_)
    data.frame(Gene = d$Gene[1], n1 = n1, n2 = n2, mean1 = mean1, mean2 = mean2,
               log2FC = log2((mean2 + pseudocount) / (mean1 + pseudocount)), p_value = p)
  }))
  res$padj <- stats::p.adjust(res$p_value, method = "BH")
  res$neglog10_p <- -log10(res$p_value); res$neglog10_padj <- -log10(res$padj)
  res$Gene <- gsub("=", "-", res$Gene)
  res$change <- ifelse(!is.na(res$p_value) & res$p_value < sig_p_cut & !is.na(res$log2FC) & res$log2FC > sig_lfc_cut, "Up-regulated",
                ifelse(!is.na(res$p_value) & res$p_value < sig_p_cut & !is.na(res$log2FC) & res$log2FC < -sig_lfc_cut, "Down-regulated", "No change"))
  res$change <- factor(res$change, levels = c("Up-regulated", "Down-regulated", "No change"))
  label_data <- res[!is.na(res$log2FC) & !is.na(res$padj) & abs(res$log2FC) >= label_lfc_cut & res$padj <= label_fdr_cut, ]
  ggplot2::ggplot(res, ggplot2::aes(x = log2FC, y = -log10(padj))) +
    ggplot2::geom_hline(yintercept = -log10(sig_p_cut), linetype = "dashed", color = "#999999") +
    ggplot2::geom_vline(xintercept = c(-sig_lfc_cut, sig_lfc_cut), linetype = "dashed", color = "#999999") +
    ggplot2::geom_point(ggplot2::aes(color = change), size = point_size) +
    ggrepel::geom_text_repel(data = label_data, ggplot2::aes(label = Gene, color = change), size = label_size,
                             max.overlaps = getOption("ggrepel.max.overlaps", default = 20)) +
    ggplot2::scale_color_manual(values = cols) + ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "top",
                   text = ggplot2::element_text(family = "Arial", size = 18), legend.text = ggplot2::element_text(size = 18, family = "Arial")) +
    ggplot2::xlab("Log2FC") + ggplot2::ylab("-Log10(FDR q-value)") + ggplot2::labs(color = "")
}

Plot_EdgeBundle <- function(df, source_color = "#0072B2", target_color = "#D55E00", edge_colors = c("lightgray", "yellow", "red"),
                            node_size = 4, text_size = 3, text_offset = 1.12, edge_width = 0.7, edge_alpha = 0.7,
                            edge_strength = 0.6, legend_position = "right") {
  .need(c("ggplot2", "ggraph", "igraph"))
  colnames(df) <- c("From", "To", "Value")
  sources <- sort(unique(df[["From"]])); targets <- sort(setdiff(unique(df[["To"]]), sources))
  nodes <- data.frame(name = c(sources, targets)); nodes$type <- ifelse(nodes$name %in% sources, "source", "target")
  edges <- data.frame(from = df$From, to = df$To, Value = df$Value)
  g <- igraph::graph_from_data_frame(edges, vertices = nodes, directed = TRUE)
  layout_df <- ggraph::create_layout(g, layout = "linear", circular = TRUE)
  ggraph::ggraph(layout_df) +
    ggraph::geom_edge_arc(ggplot2::aes(edge_colour = Value), alpha = edge_alpha, strength = edge_strength, width = edge_width) +
    ggraph::geom_node_point(ggplot2::aes(color = type), size = node_size) +
    ggraph::geom_node_text(ggplot2::aes(label = name, x = text_offset * x, y = text_offset * y), size = text_size) +
    ggraph::scale_edge_colour_gradientn(colors = edge_colors, name = "Value", guide = ggraph::guide_edge_colourbar()) +
    ggplot2::scale_color_manual(values = c(source = source_color, target = target_color), name = "Node type") +
    ggplot2::coord_fixed() + ggplot2::theme_void() + ggplot2::theme(legend.position = legend_position)
}

Plot_FidSpe <- function(Aggr_XT_results, feature, mode = "Spe", topk = 20) {
  .need("ggplot2")
  # Aggr_XT_results: spax_xt(paths, "aggregate") or any table with Ligand, Receptor, TF, Weight
  if (mode == "Spe") {
    result <- Aggr_XT_results[Aggr_XT_results$Ligand == feature, c("Receptor", "TF", "Weight")]
    result$Specificity <- result$Weight / sum(result$Weight)
    result <- utils::head(result[order(result$Specificity, decreasing = TRUE), ], min(nrow(result), topk))
    ggplot2::ggplot(result, ggplot2::aes(x = Receptor, y = TF, fill = Specificity)) + ggplot2::geom_tile(color = "black") +
      ggplot2::scale_fill_gradientn(colors = c("yellow", "blue")) + ggplot2::coord_fixed() + ggplot2::theme(text = ggplot2::element_text(size = 24))
  } else {
    result <- Aggr_XT_results[Aggr_XT_results$TF == feature, c("Ligand", "Receptor", "Weight")]
    result$Fidelity <- result$Weight / sum(result$Weight)
    result <- utils::head(result[order(result$Fidelity, decreasing = TRUE), ], min(nrow(result), topk))
    ggplot2::ggplot(result, ggplot2::aes(x = Ligand, y = Receptor, fill = Fidelity)) + ggplot2::geom_tile(color = "black") +
      ggplot2::scale_fill_gradientn(colors = c("yellow", "blue")) + ggplot2::coord_fixed() + ggplot2::theme(text = ggplot2::element_text(size = 24))
  }
}
