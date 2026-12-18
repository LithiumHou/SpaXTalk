\name{spax_interaction_plots}
\alias{spax_interaction_plots}
\alias{Plot_InteractionVolcano}
\alias{Plot_InteractionChord}
\alias{Plot_InteractionEffectMap}
\alias{Plot_InteractionTFMap}
\alias{Plot_InteractionTissueMap}
\alias{spax_niche}
\alias{Plot_InteractionNicheDot}
\alias{Plot_InteractionNicheDose}
\alias{spax_cellchat_annotation}
\alias{spax_synergy_table}
\alias{Plot_InteractionArc}
\alias{Plot_InteractionSignalMap}
\alias{Plot_InteractionSourceZoom}
\alias{spax_effect_map_data}
\title{Plots of the Cell-Type-Stratified Interaction Analysis}
\description{Figures for the outputs of spax_interaction. Plotting packages are optional
(Suggests). See docs/API.md section 10.}
\usage{
Plot_InteractionVolcano(interaction, y = c("p", "q"), q = 0.05, highlight = 12,
                        colors = NULL, base_size = 8, base_family = "sans",
                        legend_title = "Receiver cell type")
Plot_InteractionChord(interaction, max_pairs = NULL, colors = NULL, base_size = 8,
                      base_family = "sans", gap_top = 0.5)
spax_effect_map_data(effects, cell_type, tf, lr1, lr2,
                     rotate = c("auto", "none", "clockwise"))
Plot_InteractionEffectMap(data, base_size = 9, base_family = "sans", pt_size = 0.45,
                          title = NULL, bg_size = pt_size * 0.4, bg_colour = "grey88",
                          xlim = NULL, ylim = NULL, trim = 0, width_mm = 120)
Plot_InteractionTFMap(data, base_size = 9, base_family = "sans", pt_size = 0.45,
                      title = NULL, bg_size = pt_size * 0.4, bg_colour = "grey88",
                      xlim = NULL, ylim = NULL, trim = 0, width_mm = 120)
Plot_InteractionTissueMap(data, groups = .default_compartments, colors = NULL,
                          base_size = 9, base_family = "sans", pt_size = 0.45,
                          bg_alpha = 0.28, title = NULL, bg_size = 0.32, xlim = NULL,
                          ylim = NULL, trim = 0, width_mm = 120)
spax_niche(data, radius_um = 50, top = 0.2, blocks = 40, boot = 500, seed = 7,
           sender_share = 0.15)
Plot_InteractionNicheDot(niche, base_size = 9, base_family = "sans", title = NULL)
Plot_InteractionNicheDose(niche, n_types = 6, colors = NULL, base_size = 9,
                          base_family = "sans", title = NULL)
spax_cellchat_annotation(cellchatdb)
spax_synergy_table(states, annotation)
Plot_InteractionArc(synergy, z_cut = 1.96, base_size = 8, base_family = "sans",
                    title = "Synergistic crosstalk between pathways", top_pathways = NULL,
                    min_hypotheses = 1, show_single = TRUE, single_alpha = 0.18,
                    label_size = base_size - 1, group_label_size = base_size + 1.5,
                    group_labels = NULL)
Plot_InteractionSignalMap(data, zoom = TRUE, half_width_um = 100, centre = NULL,
                          base_size = 9, base_family = "sans", title = NULL, bg_size = 0.08,
                          bg_colour = "grey94", none_size = 0.15, none_colour = "grey82",
                          one_size = 0.4, both_size = 0.7, xlim = NULL, ylim = NULL,
                          trim = 0, width_mm = 150, height_mm = 85)
Plot_InteractionSourceZoom(data, centre = NULL, half_width_um = 100, base_size = 9,
                           base_family = "sans", title = NULL, point_scale = 1,
                           link_width = c(0.2, 1.4), scale_um = 50, width_mm = 120,
                           height_mm = 100)
}
\arguments{
\item{interaction}{State returned by spax_interaction, or its directory.}
\item{y}{"p": uncorrected LRT p with lines at p = q (dashed) and at the BH cut-off
(dotted); "q": BH q with a line at q.}
\item{q}{Threshold for the reference lines; BH significance is taken from the results.}
\item{highlight}{Number of BH-significant pairs outlined in black, split evenly between
negative and positive g (most significant first).}
\item{colors}{Volcano: colours per receiver cell type (named or in types.csv order). Chord:
colours per receptor (named, or in the order of receptors by number of channels).}
\item{max_pairs}{Chord: keep only the most significant pairs (by q); NULL keeps all.}
\item{gap_top}{Chord: angle in radians left open at 12 o'clock for the ring titles.}
\item{effects}{State returned by spax_effects.}
\item{cell_type,tf,lr1,lr2}{One pair as written in effects.csv.}
\item{rotate}{"auto" rotates sections that are much taller than wide by 90 degrees
clockwise for display; "none" or "clockwise" force the choice.}
\item{data}{Data frame returned by spax_effect_map_data.}
\item{pt_size}{Point size of the coloured cells.}
\item{bg_size,bg_colour}{Effect / TF maps: size and colour of the receiver cells that are not
coloured (default 0.4 of pt_size, light grey). Tissue map: size of the background cells. Signal
map: size and colour of the cells of other types. Larger values help spot-based data (e.g. 25 um
bins), where the default single-cell sizes leave the background nearly invisible.}
\item{xlim,ylim}{Maps: displayed extent in display coordinates (micrometres, after rotation);
points outside are dropped. NULL uses the data range.}
\item{trim}{Maps: when xlim / ylim are NULL, use the trim and 1 - trim quantiles of the
coordinates (e.g. 0.001) so a few stray units far from the section do not stretch the extent.}
\item{width_mm,height_mm}{Suggested figure size stored in attr(p, "size_mm"); for the effect, TF
and tissue maps the height follows from the width and the extent.}
\item{title}{Plot title; NULL uses the pair label with g (effect and tissue maps) or
"<TF> expression".}
\item{groups}{Tissue map: named list grouping annotations into compartments (default:
Epithelium; Stroma = fibroblasts, pericytes, muscularis; Vascular = endothelium, lymphatics;
Lymphoid = T, B, plasma cells; Myeloid = macrophages, DCs, mast cells, neutrophils; Neural = glia,
neurons). NULL colours the annotations themselves; unlisted annotations become "Other".}
\item{bg_alpha}{Tissue map: opacity of the background cells.}
\item{radius_um}{Niche: neighbourhood radius in micrometres (composition and local mean effect).}
\item{top}{Niche: share of coactive cells with the strongest local mean effect called hotspots.}
\item{blocks,boot,seed}{Niche: spatial blocks (k-means of receiver coordinates), bootstrap
replicates and random seed for the 95\% confidence intervals.}
\item{sender_share}{Niche: minimum share of a ligand's counts for a cell type to be marked as
its sender.}
\item{niche}{List returned by spax_niche.}
\item{cellchatdb}{CellChatDB object (list with interaction and complex tables) or an .rda file
containing it, supplied by the user; it is not distributed with the package.}
\item{states}{One spax_interaction state, or a list of states, directories or state.rds files;
hypotheses are pooled over the supplied samples.}
\item{annotation}{Data frame with columns LR (ligand=receptor) and annotation, e.g. from
spax_cellchat_annotation.}
\item{synergy}{Data frame returned by spax_synergy_table.}
\item{zoom}{Signal map: outline the window shown by Plot_InteractionSourceZoom.}
\item{half_width_um}{Half width of the zoom window in micrometres.}
\item{none_size,none_colour,one_size,both_size}{Signal map: size (and colour) of receiver cells with
neither signal, one signal or both signals.}
\item{point_scale}{Source zoom: factor applied to all point sizes (e.g. 0.5 for a wide window on
spot data).}
\item{link_width}{Source zoom: range of the link line widths.}
\item{scale_um}{Source zoom: scale bar length in micrometres.}
\item{centre}{Zoom window centre (x, y in display coordinates); NULL uses the coactive cell with
the strongest mean effect of coactive cells within 60 um.}
\item{z_cut}{Arc plot: |z| = |g / se| threshold for strong promoting / inhibiting synergy.}
\item{top_pathways}{Arc plot: keep only the N pathways most often involved in strong hypotheses;
NULL keeps all.}
\item{min_hypotheses}{Arc plot: drop arcs (per direction) backed by fewer hypotheses, and
pathways left without arcs.}
\item{show_single,single_alpha}{Arc plot: draw the faint single-hypothesis arcs, and their
opacity.}
\item{label_size,group_label_size}{Arc plot: text size (pt) of the pathway names and of the
annotation bracket labels.}
\item{group_labels}{Arc plot: named character vector replacing bracket labels, e.g.
c("Non-protein Signaling" = "NP").}
\item{n_types}{Niche dose plot: number of cell types shown (largest change from the weakest to
the strongest quintile).}
\item{base_size,base_family}{Text size (pt) and font family; tick, legend and line labels
use 7/8 of base_size.}
\item{legend_title}{Title of the boxed legend.}
}
\value{A ggplot object.

Plot_InteractionVolcano: points are distinct hypotheses with stable estimates; colour is the
receiver cell type; the boxed legend is placed in the emptier upper corner. Designed for
60 x 62 mm, e.g. \code{ggsave("volcano.pdf", p, width = 60, height = 62, units = "mm",
device = cairo_pdf)}.

Plot_InteractionChord: the significant pairs of the sample. Inner ring: one segment per
channel (ligand -> receptor), labelled by the ligand; outer band: the receptor; ring titles in
the 12 o'clock gap. Each pair is a chord between its two channels that passes through the hub
of its TF inside the circle; chord colour and opacity give g. Designed for 89 x 92 mm.

spax_effect_map_data: spax_effect_cells output plus tf_expr (log1p counts per 10,000) and l2
(log2 effect), with display coordinates; attributes label, tf, g and rotated.

Plot_InteractionEffectMap and Plot_InteractionTFMap: single-panel maps of the per-cell effect
(coactive cells; yellow weak to blue strong when all effects share a sign, blue-red otherwise)
and of the TF's expression in the same cells, with the same orientation, extent and panel size;
scale bar instead of axes. The suggested size in mm is attached as attribute "size_mm"
(width 120).

Plot_InteractionTissueMap: the per-cell effect of the coactive receiver cells on a faint
background of every cell of the sample coloured by compartment (colours chosen to avoid the
effect scale); boxed vertical compartment legend and a short colour bar on the right.

spax_niche: list with enrichment (group, cell_type, frac, lfc, lo, hi, n), hot_vs_coactive
(log2 ratio of hotspot over coactive non-hotspot with CI), dose (composition by quintile of the
local mean effect, with non-coactive cells), groups (per receiver cell), senders, label and
settings. Plot_InteractionNicheDot (120 x 105 mm) and Plot_InteractionNicheDose (120 x 70 mm)
draw the enrichment dot plot and the dose-response curves.

spax_cellchat_annotation: data frame LR, annotation (complexes split into member genes).
spax_synergy_table: distinct stable hypotheses of all states with z, CellChat pathways and
annotations of both channels. Plot_InteractionArc: vertical arc diagram of pathway pairs with
strong synergy (95 x 160 mm). Plot_InteractionSignalMap: bivariate map of the graded scores
of both channels on all receiver cells (150 x 85 mm). Plot_InteractionSourceZoom: coactive
receivers, ligand sources and receiver-source links within the CCC radius in one window
(120 x 100 mm); when both channels share one ligand the sources are shown as that ligand.
Defaults are tuned for single-cell data (Xenium); for spot or bin data enlarge bg_size /
point_scale and use trim, and thin dense arc plots with top_pathways / min_hypotheses.}
\examples{
\dontrun{
p <- Plot_InteractionVolcano(res)            # res <- spax_interaction(...)
ggplot2::ggsave("volcano.pdf", p, width = 60, height = 62, units = "mm",
                device = grDevices::cairo_pdf)
ggplot2::ggsave("chord.pdf", Plot_InteractionChord(res), width = 89, height = 92,
                units = "mm", device = grDevices::cairo_pdf)
eff <- spax_effects(res)
d <- spax_effect_map_data(eff, "Macrophages", "MAF", "IL16=CD4", "HLA-DRA=CD4")
p <- Plot_InteractionEffectMap(d); sz <- attr(p, "size_mm")
ggplot2::ggsave("effect_map.pdf", p, width = sz[1], height = sz[2], units = "mm",
                device = grDevices::cairo_pdf)
ggplot2::ggsave("tf_map.pdf", Plot_InteractionTFMap(d), width = sz[1], height = sz[2],
                units = "mm", device = grDevices::cairo_pdf)
ggplot2::ggsave("tissue_map.pdf", Plot_InteractionTissueMap(d), width = sz[1], height = sz[2],
                units = "mm", device = grDevices::cairo_pdf)
nz <- spax_niche(d)
ggplot2::ggsave("niche_dot.pdf", Plot_InteractionNicheDot(nz), width = 120, height = 105,
                units = "mm", device = grDevices::cairo_pdf)
ggplot2::ggsave("niche_dose.pdf", Plot_InteractionNicheDose(nz), width = 120, height = 70,
                units = "mm", device = grDevices::cairo_pdf)
}
}
