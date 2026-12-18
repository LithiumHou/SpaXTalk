# Plots of the interaction analysis for one sample.
# Usage: Rscript plot_interaction.R <spax_interaction directory or state.rds> <output directory>
library(SpaXTalk)
args <- commandArgs(TRUE); stopifnot(length(args) == 2)
res <- if (dir.exists(args[1])) args[1] else readRDS(args[1])
dir.create(args[2], showWarnings = FALSE, recursive = TRUE)
for (y in c("p", "q")) {
  p <- Plot_InteractionVolcano(res, y = y)
  ggplot2::ggsave(file.path(args[2], paste0("interaction_volcano_", y, ".pdf")), p,
                  width = 60, height = 62, units = "mm", device = grDevices::cairo_pdf)
}
ggplot2::ggsave(file.path(args[2], "interaction_chord.pdf"), Plot_InteractionChord(res),
                width = 89, height = 92, units = "mm", device = grDevices::cairo_pdf)
# Effect and TF maps for the most significant pair, when spax_effects has been run.
eff_dir <- file.path(dirname(if (is.character(res)) res else res$interaction), "interaction_effects")
if (file.exists(file.path(eff_dir, "effects.csv"))) {
  eff <- readRDS(file.path(eff_dir, "state.rds")); e <- read.csv(file.path(eff_dir, "effects.csv"))
  e <- e[order(e$q_lrt), ][1, ]
  d <- spax_effect_map_data(eff, e$cell_type, e$tf, e$lr1, e$lr2)
  for (k in c("effect", "tf", "tissue", "signal", "sources")) {
    p <- switch(k, effect = Plot_InteractionEffectMap(d), tf = Plot_InteractionTFMap(d), tissue = Plot_InteractionTissueMap(d),
                signal = Plot_InteractionSignalMap(d), sources = Plot_InteractionSourceZoom(d))
    sz <- attr(p, "size_mm")
    ggplot2::ggsave(file.path(args[2], paste0("interaction_", k, "_map.pdf")), p, width = sz[1], height = sz[2],
                    units = "mm", device = grDevices::cairo_pdf)
  }
  nz <- spax_niche(d)
  for (k in c("dot", "dose")) {
    p <- if (k == "dot") Plot_InteractionNicheDot(nz) else Plot_InteractionNicheDose(nz)
    sz <- attr(p, "size_mm")
    ggplot2::ggsave(file.path(args[2], paste0("interaction_niche_", k, ".pdf")), p, width = sz[1], height = sz[2],
                    units = "mm", device = grDevices::cairo_pdf)
  }
}
# Arc diagram by CellChat pathway type: needs a CellChatDB .rda (not shipped), path in SPAX_CELLCHATDB.
ccdb <- Sys.getenv("SPAX_CELLCHATDB")
if (nzchar(ccdb) && file.exists(ccdb)) {
  syn <- spax_synergy_table(res, spax_cellchat_annotation(ccdb))
  ggplot2::ggsave(file.path(args[2], "interaction_arc.pdf"), Plot_InteractionArc(syn), width = 95, height = 160,
                  units = "mm", device = grDevices::cairo_pdf)
}
message("INTERACTION_PLOTS_DONE")
