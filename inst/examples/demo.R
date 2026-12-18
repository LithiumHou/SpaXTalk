# SpaXTalk quick-start demo: MOSTA mouse embryo section E11.5_E1S1 (Stereo-seq bin50).
# Code for docs/demo.md.
# Usage:
#   python prep_mosta.py E11.5_E1S1.MOSTA.h5ad E11.5_E1S1 E11.5_E1S1   # h5ad -> counts, coordinates (µm), annotation
#   Rscript demo.R E11.5_E1S1 OUT_DIR [FIG_DIR] [THREADS]
library(SpaXTalk)
args <- commandArgs(TRUE); stopifnot(length(args) >= 2)
export_dir <- args[1]; out <- args[2]
fig <- if (length(args) >= 3) args[3] else file.path(out, "figures")
threads <- if (length(args) >= 4) as.integer(args[4]) else 8L
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
save_png <- function(p, name, w = 6, h = 5) {
  grDevices::png(file.path(fig, paste0(name, ".png")), width = w, height = h, units = "in", res = 150)
  on.exit(grDevices::dev.off()); if (inherits(p, "gg")) print(p)
}
save_gg <- function(p, name, size = attr(p, "size_mm")) {
  if (is.null(size)) size <- c(100, 80)
  ggplot2::ggsave(file.path(fig, paste0(name, ".png")), p, width = size[1], height = size[2], units = "mm", dpi = 200)
}

## Step 1: build the Rust engine
engine <- spax_build()

## Step 2: load the data
read_export <- function(dir) {
  genes <- readLines(file.path(dir, "genes.txt")); cells <- readLines(file.path(dir, "cells.txt"))
  m <- methods::as(Matrix::readMM(file.path(dir, "exp_data.mtx")), "CsparseMatrix")
  dimnames(m) <- list(genes, cells)
  meta <- utils::read.csv(file.path(dir, "meta.csv")); ct <- utils::read.csv(file.path(dir, "celltypes.csv"))
  stopifnot(identical(meta$cell, cells), identical(ct$cell, cells))
  list(exp_data = m, meta = data.frame(x = meta$x, y = meta$y, annotation = ct$celltype0, row.names = cells))
}
dat <- read_export(export_dir)
print(dim(dat$exp_data)); print(sort(table(dat$meta$annotation), decreasing = TRUE)[1:5])

## Steps 3-4: prepare the input with the bundled mouse databases
input <- spax_prepare(dat, out = file.path(out, "inputs"), source_unit_um = 1, bin_um = 0,
                      database = spax_database("mouse"))
rm(dat); invisible(gc())

## Step 5: CCC, receptor-TF regression and pathways
ccc   <- spax_ccc(input, out = file.path(out, "core"), radius_um = 50, decay_scale_um = 25,
                  engine = engine, threads = threads)
grn   <- spax_grn(ccc, ppr_top = 10)
paths <- spax_paths(grn, beta_thres = 0.005, cellwise = TRUE)

## Step 6: read the results
meta    <- spax_meta(ccc)
ccc_mat <- spax_read_matrix(ccc, "ccc")
xt      <- spax_xt(paths, "cell")
print(dim(ccc_mat)); print(dim(xt))
print(head(sort(Matrix::colSums(ccc_mat), decreasing = TRUE), 5))

## Step 7: visualize communication and crosstalk received by Brain bins
brain <- rownames(meta)[meta$annotation == "Brain"]
ccc_brain <- ccc_mat[brain, , drop = FALSE]
save_png(Plot_DominantLR(ccc_brain, flag = "LR", topk = 20), "dominant_lr", 7, 5)
top_lr <- names(sort(Matrix::colSums(ccc_brain), decreasing = TRUE))
for (lr in top_lr[1:2]) {
  sc <- spax_sender_ccc(ccc, lr = lr, receivers = brain)
  save_png(PlotSpa_SRVector(spax_aggregate_ccc(sc, "LR"), meta, threshold = 0.75),
           paste0("srvector_", sub("=", "_", lr)), 6, 5)
  cat("SRVector:", lr, "\n")
}
xb <- xt[xt$Cell %in% brain, ]
cell <- names(which.max(tapply(xb$Weight, xb$Cell, sum)))      # Brain bin with the largest total pathway score
cat("cell:", cell, "\n")
one_cell <- xt[xt$Cell == cell, ]
one_cell <- head(one_cell[order(one_cell$Weight, decreasing = TRUE), ], 6)
print(one_cell[, c("Ligand", "Receptor", "TF", "Weight")], row.names = FALSE)
save_png(Plot_MultiLayer_Singlecell(one_cell, start_trim = 0.3, end_trim = 0.3, arrow_len_cm = 0.25,
                                    x_scale = 3.25, rect_width = 3, rect_height = 0.3, label_size = 3,
                                    layer_fill_colors = c(Ligand = "aquamarine", Receptor = "bisque", Target = "pink")),
         "multilayer_singlecell", 10, 4.5)
lrt <- stats::aggregate(Weight ~ Ligand + Receptor + TF, data = xb, sum)
save_png(PlotXT_Alluvial(lrt, topk = 20, vertical = FALSE), "alluvial", 7, 5)
tf <- names(which.max(tapply(lrt$Weight, lrt$TF, sum)))         # TF with the largest pathway score in Brain
cat("TF:", tf, "\n")
per_cell <- stats::aggregate(Weight ~ Cell + TF, data = xt, sum)
per_cell$Spe <- per_cell$Weight / stats::ave(per_cell$Weight, per_cell$Cell, FUN = sum)
spe <- per_cell[per_cell$TF == tf, ]
save_png(PlotSpa_Scatter(stats::setNames(spe$Spe, spe$Cell), meta, pt_size = 0.3,
                         legend_name = paste(tf, "specificity")) + ggplot2::coord_equal() +
           ggplot2::theme(text = ggplot2::element_text(size = 11)), paste0("specificity_", tf), 6, 5)

## Step 8: joint-effect tests in Brain bins
res <- spax_interaction(ccc, cell_types = "Brain", sample = "E11.5_E1S1", condition = "E11.5")
tab <- utils::read.csv(file.path(res$interaction, "interaction_results.csv"))
sig <- tab[tab$significant %in% TRUE, ]
sig <- sig[order(sig$q_lrt), ]
cat("tested:", nrow(tab), " significant (q < 0.05):", nrow(sig), "\n")
print(head(sig[, c("label", "coactive", "g_mle", "ci_lo", "ci_hi", "q_lrt")], 8), row.names = FALSE)
save_gg(Plot_InteractionVolcano(res, y = "q"), "joint_volcano", c(100, 80))
eff <- spax_effects(res)
top <- sig[1, ]
d <- spax_effect_map_data(eff, "Brain", top$tf, top$lr1, top$lr2)
save_gg(Plot_InteractionEffectMap(d, title = top$label, trim = 0.005), "joint_effect_map")
save_gg(Plot_InteractionTFMap(d, title = paste(top$tf, "expression"), trim = 0.005), "joint_tf_map")
message("DEMO_DONE")
