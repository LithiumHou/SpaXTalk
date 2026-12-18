# R API reference

All computation is requested from R. Functions return a small state list, containing
absolute paths and inherited settings. Pass the returned state to the next stage;
do not edit its fields. A downstream state retains upstream fields. Functions
write numeric files and logs, not figures. `?spax_prepare` lists all signatures.

## 1. Input preparation

```r
spax_database(species=c("human", "mouse"))
spax_prepare(object, out, source_unit_um, bin_um=40,
             mode=c("sum", "mean", "normalized"), log1p=FALSE,
             assay_type="RNA", layer_type="counts", x="x", y="y",
             annotation="annotation", regions=NULL, database=spax_database())
```

`object`: Seurat object, a filename passed to `readRDS`, or a prepared list with
`exp_data` and `meta`. Expression is sparse or dense, genes × cells, with unique
row/column names and finite nonnegative integer raw counts. Metadata is a data
frame, row names = cell IDs, with numeric coordinate columns and nonmissing
annotation. Seurat reading follows original `Prepare_data`: requested assay or
RNA fallback; requested layer or counts fallback; `GetAssayData` and `@meta.data`.
This API chooses RNA/counts defaults because aggregation needs raw counts. It
does not accept already normalized/logged expression. Split Seurat layers must
be joined by the caller. All retained cells are receivers; no implicit receiver
subset or original mitochondrial/ribosomal filtering is applied.

`source_unit_um` is **required**: micrometres per source coordinate unit. `out`
must not exist. `bin_um=0` preserves cells and their coordinates. For positive
bin size, group by `(floor(x_um/bin_um), floor(y_um/bin_um))`, sort grid keys by
x then y, and locate each bin at its square's center. Only occupied bins exist.
Annotation is the most numerous label in each bin, ties broken by sorted label
order. Coordinates are exported in units of `bin_um` (source units for bin 0),
and the unit conversion is propagated to all Rust calls.

`mode="sum"`: sum counts within bin. `"mean"`: average counts within bin.
`"normalized"`: normalize each source cell to 10,000 total counts, then average
within bin. Zero-count cells are rejected in normalized mode. When log is enabled,
sum/mean are logged after aggregation; normalized mode logs per-cell normalized
expression before averaging. Default is no log. Normalization always uses all
input genes; the TF list must not be used to remove expression rows.

`regions`: optional named character vector, names = original cell IDs; majority
label exported to `regions.csv`. It is preserved input metadata only and is not
used by the interaction tests.

`database`: named list `lr`, `rt`, `tf` of filenames. Default is bundled human data
from the Xenium run; `spax_database("mouse")` returns the bundled mouse data (used for
MOSTA; see DATABASES.md). LRDB TSV starts `From, To, Pathway, LR`; RTDB starts
`From, To, PPR` and includes `Pathway, Category, Subcategory`; TF file has one gene
symbol per line. Use matching species/gene identifiers. Nonhuman data require
caller-supplied databases/TFs, not automatic species conversion.

Returns a `spax_input` state. All source cells and bin membership are saved for
later dataset-specific analyses, without embedding any visualization code.

## 2. Build and CCC

```r
spax_build(cache=file.path(tools::R_user_dir("SpaXTalk", "cache"),
                           "engine-0.4.0"), offline=TRUE)
spax_ccc(input, out, radius_um, decay_scale_um, engine,
          self_neighbor=FALSE, exp_thres=0.01, threads=20)
```

`spax_build` compiles the embedded workspace with its Cargo.lock and returns the
binary directory. With `offline=TRUE` (default) it uses the crate sources bundled in
`inst/rust/vendor.tar.xz` (rayon and its dependencies, unpacked into `cache`) and needs no
network; `offline=FALSE` downloads the same locked versions from crates.io. No Rcpp/shared-library ABI is used: R runs the executables with
`system2`, checks exit codes and writes command/log files.

`radius_um`, `decay_scale_um`, and `engine` are **required**. Radius and decay
must be positive physical distances. All cells within radius can send to a
receiver. Self-neighbor is off unless explicitly enabled; only the identical
analysis unit is excluded, not nearby cells of the same type. Empty neighborhoods
produce zero CCC. Weight is proportional to `exp(-(d_um/decay_scale_um)^2)`, row
normalized over retained senders. CCC is receiver receptor expression times the
neighbor-weighted ligand expression. `threads` is a positive integer. CCC records
`exp_thres` for GRN; this threshold does not filter the CCC matrix.

Writes cell × LR float64 arrays and name files; returns the state with core path,
physical parameters, threads and expression threshold. No parameter values are
silently inferred from a prior dataset.

## 3. TF-restricted GRN

```r
spax_grn(ccc, tf_list=file.path(ccc$inputs, "TF_names.txt"), ppr_top=10, lambda=1)
```

`tf_list` can be a filename or a character vector of TF symbols. Requested TFs
are intersected with expression and RTDB **To** before fitting; receptor genes
remain in expression. Expression prevalence `fraction(expression > 0) >
exp_thres` is applied to potential receptor/target genes. Remaining RTDB rows
are grouped by target, sorted descending by PPR, ties in original database order,
and restricted to `ppr_top` records. Records, rather than distinct receptors,
are counted. Default top 10 matches original R. `RTDB_used.tsv` records each
selected receptor, TF, PPR and source TSV line number (including its header).

Uses the inherited neighborhood graph and original spatially penalized receptor
to target-expression regression, with `lambda=1` by default. Solver status/ridge
are in `grn_diagnostics.tsv`; inspect these before interpretation. Binary alpha
is the target intercept repeated per associated edge/cell for compatibility.
A non-TF gene cannot become a fitted target simply because it is in RTDB.

## 4. Original path weights / fidelity / specificity

```r
spax_paths(grn, out=file.path(grn$root, "paths"), beta_thres=0.005,
            ccc_thres=1e-4, cellwise=FALSE)
```

Retain finite beta with `abs(beta) >= beta_thres * global_max_abs_beta`, CCC
strictly greater than `ccc_thres`; join by cell and receptor, deduplicate
identical joined rows, and calculate `abs(CCC*beta)`. Aggregate all cells and
separately each annotation. Identical LR columns are collapsed; unequal duplicate
LR columns are rejected. Nonfinite beta entries are excluded and counted.
This does not mark failed GRN fits as reliable; use solver diagnostics.

Outputs include LR, ligand, receptor, TF, LR pathway, weight, active-bin count,
fidelity, `specificity_lr` and `specificity_ligand`. Denominator groups are TF,
LR and ligand respectively, within each annotation for the annotation table.
Denominators precede disease/display filtering and include all fitted TFs, with
no transcriptome-wide non-TF denominator. Optional cellwise output can be very
large. This function is independent of the interaction tests: its weight or fidelity
is not a term in the interaction model.

## 5. Cell-type-stratified interaction tests (layers 1 and 2)

```r
spax_interaction(ccc, cell_types, out=file.path(ccc$root, "interaction"),
                 tf_list=file.path(ccc$inputs, "TF_names.txt"), ppr_top=10,
                 min_coactive=100, min_main_active=50, max_main=16,
                 min_tf_units=100, min_type_units=500, M0=30, knn=10, ridge=1,
                 sample=basename(ccc$root), condition=NA_character_, q=0.05)
```

Designed for single cells (`spax_prepare(..., bin_um=0)`) whose `annotation` is the
cell type. Uses the CCC matrix of `spax_ccc`; it does not need `spax_grn`. Each label in
`cell_types` is analysed separately with its own units (units with zero total counts are
dropped); types with fewer than `min_type_units` units are skipped and reported.

Edges per type follow the GRN rule: RTDB targets restricted to `tf_list`; receptor and
TF expressed (> 0) in more than `exp_thres` (from `spax_ccc`) of the type's units; at
most `ppr_top` records per TF by descending PPR, ties in database order
(`edges_used.csv`). LR channels are CCC columns (first occurrence of duplicate names).
A channel is **active** in a unit when CCC > 0 and CCC >= 1% of the type's 95th
percentile (linear interpolation). **Excluded**: homophilic channels (ligand = receptor
gene); pairs whose TF is one of the two receptors (self-loop edges); pairs whose TF is one
of the two ligands (neighbour transcript spillover / spatial autocorrelation of one gene).

Candidates per TF: both channels' receptors have an edge to the TF and at least
`min_coactive` units have both channels active. Main effects: channels with an edge to
the TF and at least `min_main_active` active units, the `max_main` most active (ties by
name), plus every candidate pair member. TFs need `min_tf_units` units with nonzero counts.

Model per (type, TF), quasi-Poisson log link, ridge `ridge` on non-intercept terms:

    null: log E[y] = log N + a + c*z(log N) + sum_l b_l A_l + sum_{m<=M0} f_m phi_m
    test: add g * A_A * A_B

`y` is the TF count, `N` the unit total count, `A_l` channel activity indicators and
`phi_m` the top `M0` Moran eigenvectors of the type's symmetric `knn`-nearest-neighbour
graph (computed by Lanczos; `types.csv` reports the largest Ritz residual). `g` is the log
fold change of the TF where both channels are active beyond the product of the single-
channel effects. Two analyses per pair: a score test on the null fit in the IRLS working
space (one-step `g_score`, `t_score`, `p_score`, and the share of the score carried by the
top 1 and 10 units, `infl_top1/10`), and a full refit warm-started from the null fit
(`g_mle`, quasi-Poisson Wald `se_mle`/`p_wald`, quasi-F likelihood-ratio `p_lrt`).
`obs_P`/`exp_P` are observed and null-expected TF counts in units with both channels active.

Pairs with the same receptor set and ligand set have near-identical columns; they share
one hypothesis (`hypothesis`, `is_duplicate`; represented by the first row in name order).
`label` names a pair by its two channels, each in parentheses, and the TF:
`(LAMA3->ITGB4) x (NRG1->ITGB4) -> MYB` (ASCII in the tables; layer 2 uses the label of the
group's first row, layer 3 the most frequent label among the samples' representative rows).
BH is applied per sample over distinct hypotheses (`q_score`, `q_wald`, `q_lrt`). A
result is **unstable** when the refit did not converge, no TF counts fall in units with both
channels active, or |g| > 5. **Significant** = representative row, stable, `q_lrt < q`.
`tf_is_marker`/`receptor_is_marker` flag genes among the type's 50 top marker genes
(`markers.csv`). R attaches LR pathways and receptor–TF KEGG assignments as before.

Outputs: `interaction_results.csv` (all pairs), `significant.csv`, `layer2_between_types.csv`
(same TF, receptor set and ligand set in two or more types: inverse-variance Cochran Q,
BH `q_het`), `summary.json`, plus Rust outputs `tests_raw.csv`, `fits.csv`, `types.csv`,
`untested.csv` (reasons: too few units, no pair with enough coactive units, low TF
prevalence), `edges_used.csv`, `markers.csv`.

## 6. Layer 3: across samples and conditions

```r
spax_cohort(states, out, min_samples=2, q=0.05)
```

`states`: `spax_interaction` states, their directories or `state.rds` files; sample
names must be unique and every sample needs a `condition`. Stable representative rows
are grouped by (cell type, TF, receptor set, ligand set). Per group: DerSimonian–Laird
random-effects mean over all samples (`all_g`, `all_se`, `all_p`, `all_I2`, BH `q_all`
over groups tested in at least `min_samples` samples) and per condition (`<cond>_g`,
`_se`, `_I2`, sample and significance counts). Conditions with at least `min_samples`
samples are compared by a Q test on their random-effects means (`p_between`, BH
`q_between`). Samples are treated as independent units; if one patient contributes
several samples, pooled evidence is overstated. Writes `layer3.csv`, `samples.csv`,
`summary.json`.

## 6a. Graded per-cell effects

```r
spax_effects(interaction, out=file.path(interaction$root, "interaction_effects"), cohort=NULL, q=0.05)
spax_effect_cells(effects, cell_type, tf, lr1, lr2, all_cells=TRUE)
```

Run after significance is decided; it does not change the tests above. Selected pairs: the
sample's layer-1 significant rows, plus, when `cohort` (the `spax_cohort` data frame, its
directory or `layer3.csv`) is given, the sample's stable representative rows of hypotheses with
`q_all < q`. For each pair, channel activity is replaced by a graded score
s = within-type percentile rank of CCC among active units (average ties; 0 if inactive), with
the same design otherwise (offset, z(log N), mains, Moran eigenvectors, ridge):

- graded model: mains s_l and interaction `g_graded * s1 * s2` (Wald SE, quasi-F LRT
  `p_lrt_graded`). The per-cell effect is `log_effect = g_graded * s1 * s2` on the log scale
  (multiplicative effect `exp(log_effect)`) in coactive units and 0 elsewhere; `g_graded` is
  the effect at the highest intensity of both channels (s1 = s2 = 1);
- intensity test: s1 * s2 added to the indicator model (indicator and graded mains, indicator
  interaction). `g_intensity`, `p_lrt_intensity` and BH `q_intensity` (over the pairs of the
  sample) test whether the effect scales with channel intensity beyond coactivity.

Writes `pairs.tsv`, `effects_raw.csv`, `effects.csv` (adds sample, condition, label, hypothesis,
`layer1_significant`, `in_layer3`, indicator `g_mle`/`se_mle`/`q_lrt`, `q_intensity`),
`effect_cells.csv` (cell_type, tf, lr1, lr2, cell, s1, s2, log_effect; coactive units only),
`summary.json`. `spax_effect_cells` returns one pair's units with coordinates in um
(`all_cells=TRUE` adds the non-coactive units of the type with log_effect 0) and
`effect = exp(log_effect)`. The model is not adjusted for within-type cell state; where
coactive units coincide with a differentiation state, the effect describes the total
association.

## 7. Optional calibration check

```r
spax_calibrate(interaction, out=file.path(interaction$root, "interaction_calibration"),
               npairs=200, null_reps=20, power_reps=5, effect=0.2, strong_tau=20, seed=3)
```

Not part of the default workflow. Draws `npairs` tested pairs and, from each fitted null
model, simulates Poisson counts: no spatial term; a multiplicative spatial field matched to
the median Moran's I of real Pearson residuals; and a strongly smoothed field
(`strong_tau`). Power scenarios add a log fold change `effect` in units with both channels
active (constant, sign switch across the tissue, or 100 um hotspot). Every simulated
response is refitted and tested. Writes `calibration.csv`, `calibration_noise.csv` and
`calibration_rejection_alpha05.csv`. Simulation covers only these noise models; it does not
reproduce segmentation errors or other artefacts of real data.

## 8. Read matrices and continue

```r
spax_read_matrix(state, what=c("ccc", "beta", "alpha"))
state <- readRDS("results/sample1/interaction/state.rds")
```

Reads little-endian float64, row-major files as named R matrices and checks the
expected byte count. CCC rows are units and columns LR; GRN rows edges and columns
units. This is a full RAM read.

Stage output directories must be new. The wrappers do not silently overwrite or
reuse stages. Paths stored in RDS are absolute; moving outputs requires rebuilding
state paths deliberately. The portable archive contains source and databases,
not precomputed biological output or a historical run cache.

## 9. Plotting (ported from the original SpaXTalk package)

The plotting functions of the original R package (`R/Visualization.R`, LithiumHou/SpaXTalk)
are included with the same names, arguments, defaults, colours, sizes and themes. Plotting
packages are Suggests (ggplot2, dplyr, tidyr, forcats, scales, colorspace, RColorBrewer,
ggrepel, ggforce, ggnewscale, ggraph, igraph, alluvial, scatterpie, circlize,
ComplexHeatmap); each function checks for the packages it needs. Data accessors turn
workflow outputs into the original input formats:

| Accessor | Returns | Source |
|---|---|---|
| `spax_meta(state)` | data frame `x`, `y` (um), `annotation`; row names = cells | `inputs/meta.csv` |
| `spax_xt(paths, "cell")` | original `Aggr_XT_results`: Cell, Ligand, Receptor, TF, Value, beta, Weight | `spax_paths(cellwise=TRUE)` |
| `spax_xt(paths, "aggregate" / "annotation")` | Ligand, Receptor, TF, Weight, Fidelity, Specificity_LR, Specificity_Ligand, ... | `all_TF_paths.csv` / `annotation_TF_paths.csv` |
| `spax_read_matrix(state, "ccc")` | receiver x LR CCC | `spax_ccc` |
| `spax_sender_ccc(state, lr, receivers)` | long table sender, receiver, lr, value | recomputed in R with the spax-ccc kernel (sums over senders equal `spax_ccc`) |
| `spax_aggregate_ccc(x, flag)` | original `Aggr_CCC_results`: "Receiver" sender x LR, "Sender" receiver x LR, "LR" sender x receiver | `spax_sender_ccc` |
| `spax_receiver_signals(x, receiver)` | LR x "sender=receiver" matrix for one receiver | `spax_sender_ccc` |
| `spax_grn_long(grn, beta_thres)` | original `Process_GRN`: Gene (receptor=TF), Cell, beta, Receptor, TF | `spax_grn` beta |
| `spax_group_signals(xt, meta, ...)` | original `Group_signals` (k-means spatial groups) | `spax_xt(..., "cell")` |

Input of each plot:

| Function | Input |
|---|---|
| `PlotSpa_Scatter`, `PlotSpa_Contour`, `PlotSpa_Comparison2`, `Plot_DominantLR` | columns of `spax_read_matrix(state, "ccc")` (or any named vector / cell x feature matrix) with `spax_meta` |
| `PlotSpa_neighbor` | `spax_meta` |
| `PlotSpa_SRVector` | `spax_aggregate_ccc(spax_sender_ccc(...), "LR")` |
| `PlotSpa_SenderLRCircle` | `spax_aggregate_ccc(spax_sender_ccc(...), "Receiver")` |
| `Plot_Signaling_Radial` | `spax_receiver_signals(spax_sender_ccc(...), receiver)` |
| `PlotXT_Alluvial`, `PlotXT_Heatmap`, `Plot_BubbleHeatmap` | four columns (e.g. Ligand, Receptor, TF, Weight) of `spax_xt` |
| `Plot_FidSpe` | `spax_xt(paths, "aggregate")` |
| `Plot_MultiLayer_Singlecell`, `PlotSpa_Comparison` | `spax_xt(paths, "cell")` (one cell / all cells) |
| `PlotSpa_Scatterpie` | `spax_group_signals` |
| `PlotXT_MultiCircularBar`, `PlotXT_Chord`, `Plot_EdgeBundle` | summaries of `spax_xt` (individual/group/value; matrix; from/to/value) |
| `Plot_GRNVolcano` | `spax_grn_long` of two samples |

Differences from the original code: `tidyfst` is not used (base-R reshaping with sorted
row/column labels); line widths use `linewidth` instead of the deprecated `size` (same
values); `PlotSpa_Scatterpie` names groups from the group list rather than row numbers;
`PlotSpa_Contour` gained `pixel_um`: irregular (single-cell) coordinates are summed into
square pixels (default 20 um) before `log1p`, because `geom_raster` needs a regular lattice
(binned inputs are unchanged). `inst/examples/plot_examples.R` renders every function from
one sample's outputs.

## 10. Plots of the interaction analysis

Code: `R/visualization_interaction.R` (also holds `spax_effect_cells`).

```r
Plot_InteractionVolcano(interaction, y=c("p","q"), q=0.05, highlight=12, colors=NULL,
                        base_size=8, base_family="sans", legend_title="Receiver cell type")
```

Volcano of one sample: distinct hypotheses with stable estimates (`interaction_results.csv`,
representative rows), x = interaction coefficient `g_mle`, colour = receiver cell type (boxed
vertical legend in the emptier upper corner). `y="p"` (default) plots the uncorrected LRT
p with a dashed line at p = `q` and a dotted line at the BH cut-off (largest p among
BH-significant pairs); points with p < `q` are drawn larger. `y="q"` plots the BH q with a line
at `q`. The `highlight` most significant BH-significant pairs (half negative, half positive g)
are outlined. Returns a ggplot; designed for 60 x 62 mm. Example:
`inst/examples/plot_interaction.R`.

```r
Plot_InteractionChord(interaction, max_pairs=NULL, colors=NULL, base_size=8, base_family="sans",
                      gap_top=0.5)
```

TF-hub chord diagram of the significant pairs (`significant.csv`; `max_pairs` keeps the most
significant by q). Inner ring: one segment per channel (ligand -> receptor) labelled by the
ligand, grouped by receptor; outer band: the receptor; ring titles ("Receptor", "Ligand") in the
gap at 12 o'clock. Each pair is a chord between its two channels that passes through the hub of
its TF inside the circle: hubs sit towards the circular mean of their channels and are pushed
apart by label width; chords are rounded V shapes with a white halo and cross a hub in separate
lanes. Chord colour (blue negative, red positive) and opacity give g. When one TF carries many
pairs, the two channels of a pair cannot be traced through that hub; use `max_pairs` to thin the
diagram. Returns a ggplot; designed for 89 x 92 mm.

```r
spax_effect_map_data(effects, cell_type, tf, lr1, lr2, rotate=c("auto","none","clockwise"))
Plot_InteractionEffectMap(data, base_size=9, base_family="sans", pt_size=0.45, title=NULL,
                          bg_size=pt_size*0.4, bg_colour="grey88", xlim=NULL, ylim=NULL, trim=0, width_mm=120)
Plot_InteractionTFMap(data, base_size=9, base_family="sans", pt_size=0.45, title=NULL,
                      bg_size=pt_size*0.4, bg_colour="grey88", xlim=NULL, ylim=NULL, trim=0, width_mm=120)
```

Spatial maps of one pair from `spax_effects`. `spax_effect_map_data` returns the cells of the
type from `spax_effect_cells` with `tf_expr` (log1p of the TF's counts per 10,000) and `l2`
(log2 effect), in display coordinates (`rotate="auto"` turns sections much taller than wide by
90 degrees clockwise; orientation carries no meaning). `Plot_InteractionEffectMap` colours
coactive cells by the per-cell effect (yellow weak to blue strong when all effects share a sign,
blue-red otherwise; other cells light grey); `Plot_InteractionTFMap` shows the TF's expression in
the same cells (green; non-expressing cells light grey). Both use the same extent, a scale bar
instead of axes, and a fixed right margin for the legend, so the two maps align when placed side
by side. The suggested size (mm, width 120) is attached as `attr(p, "size_mm")`. The per-cell
effect is descriptive (graded model); where coactive cells coincide with a differentiation state
the maps show the total association.

Display arguments (all maps): `pt_size` / `bg_size` / `bg_colour` set the coloured and background
points; `xlim` / `ylim` crop to an extent in display coordinates (um, after rotation); `trim` (e.g.
0.001) takes the extent from coordinate quantiles so a few stray units do not stretch it;
`width_mm` sets the suggested width. Defaults are tuned for single cells; spot or bin data
(e.g. 25 um Stereo-seq bins) need larger `bg_size` / `pt_size`.

```r
Plot_InteractionTissueMap(data, groups=<compartments>, colors=NULL, base_size=9, base_family="sans",
                          pt_size=0.45, bg_alpha=0.28, title=NULL, bg_size=0.32, xlim=NULL, ylim=NULL,
                          trim=0, width_mm=120)
```

Tissue context for the same pair: every cell of the sample (attribute `cells_all` of
`spax_effect_map_data`, same orientation and extent) on a faint background coloured by
compartment, with the coactive receiver cells coloured by the per-cell effect on top. Default
compartments: Epithelium; Stroma (fibroblasts, pericytes, muscularis); Vascular (endothelium,
lymphatics); Lymphoid (T, B, plasma cells); Myeloid (macrophages, DCs, mast cells, neutrophils);
Neural (glia, neurons); other annotations are "Other". `groups=NULL` colours the annotations
themselves. Background colours avoid the yellow-purple-blue effect scale. Boxed vertical
compartment legend and a 14 mm colour bar on the right; suggested size `attr(p, "size_mm")`.

```r
spax_niche(data, radius_um=50, top=0.2, blocks=40, boot=500, seed=7, sender_share=0.15)
Plot_InteractionNicheDot(niche, base_size=9, base_family="sans", title=NULL)
Plot_InteractionNicheDose(niche, n_types=6, colors=NULL, base_size=9, base_family="sans", title=NULL)
```

Neighbourhood composition of effect hotspots, from `spax_effect_map_data`. Receiver cells are
split into hotspot (coactive cells whose local mean effect, the mean log effect of coactive
receivers within `radius_um` including the cell itself, is among the strongest `top` share),
coactive non-hotspot and non-coactive. For each receiver cell the cell-type fractions of all cells
within `radius_um` (self excluded) are computed (grid search, R only). Enrichment = log2 of a
group's mean fraction over the non-coactive mean; hotspot versus coactive non-hotspot is reported
separately. 95% confidence intervals come from a bootstrap over `blocks` spatial blocks
(k-means of receiver coordinates; `boot` replicates, `seed`). `dose` gives the composition by
quintile of the local mean effect, with non-coactive cells as reference. Ligand senders are cell
types holding at least `sender_share` of a ligand's counts in the sample; their enrichment is
partly expected because channel activity depends on neighbouring ligand expression.
`Plot_InteractionNicheDot`: rows = neighbour cell types ordered by hotspot versus coactive
non-hotspot, columns = groups, size = mean fraction, fill = log2 enrichment over non-coactive,
black outline = CI excludes 0, senders marked in brackets (120 x 105 mm).
`Plot_InteractionNicheDose`: the `n_types` cell types that change most across the quintiles
(120 x 70 mm).

```r
spax_cellchat_annotation(cellchatdb)
spax_synergy_table(states, annotation)
Plot_InteractionArc(synergy, z_cut=1.96, base_size=8, base_family="sans",
                    title="Synergistic crosstalk between pathways", top_pathways=NULL,
                    min_hypotheses=1, show_single=TRUE, single_alpha=0.18,
                    label_size=base_size-1, group_label_size=base_size+1.5, group_labels=NULL)
```

Synergy by channel type across samples. `spax_cellchat_annotation` reads the CellChat annotation
(Secreted Signaling, ECM-Receptor, Cell-Cell Contact, Non-protein Signaling) from a CellChatDB
object or .rda supplied by the user (the database is not shipped; complexes are split into member
genes as in the frozen LRDB). `spax_synergy_table` collects the distinct, stable hypotheses of
one `spax_interaction` state or several (pooled) with z = g / se, the LRDB pathway and the annotation of both
channels. `Plot_InteractionArc` draws a vertical arc diagram: pathways (left) grouped by annotation
and ordered by involvement; arcs (right) join pathway pairs with hypotheses beyond `z_cut`
(red promoting, blue inhibiting), width = number of such hypotheses pooled over the supplied
samples, cell types and TFs; pairs with a single hypothesis are faint; loops are pairs within one pathway. Counts also
scale with how often a pathway pair was tested. Designed for 95 x 160 mm. For dense input (many
samples or hypotheses) `top_pathways` keeps the N most involved pathways, `min_hypotheses` drops
arcs backed by fewer hypotheses (and pathways left without arcs), `show_single=FALSE` hides the
faint single-hypothesis arcs; `label_size`, `group_label_size` and `group_labels` (named, e.g.
`c("Non-protein Signaling"="NP")`) adjust the text.

```r
Plot_InteractionSignalMap(data, zoom=TRUE, half_width_um=100, centre=NULL, base_size=9, base_family="sans", title=NULL,
                          bg_size=0.08, bg_colour="grey94", none_size=0.15, none_colour="grey82", one_size=0.4,
                          both_size=0.7, xlim=NULL, ylim=NULL, trim=0, width_mm=150, height_mm=85)
Plot_InteractionSourceZoom(data, centre=NULL, half_width_um=100, base_size=9, base_family="sans", title=NULL,
                           point_scale=1, link_width=c(0.2,1.4), scale_um=50, width_mm=120, height_mm=100)
```

Where the two signals of a pair meet, from `spax_effect_map_data` (which also returns `score1`,
`score2`: the graded scores of both channels for every receiver cell, computed from two CCC columns
streamed from `ccc_values.f64` with the definition of `spax_effects`, and the counts of both ligands
for every cell). `Plot_InteractionSignalMap`: receiver cells coloured with a 3 x 3 bivariate palette
(orange channel 1, teal channel 2, dark both high; bins 0 / <= 0.5 / > 0.5), other cells light grey,
inset key, and the zoom window outlined (150 x 85 mm). `Plot_InteractionSourceZoom`: one window
(default around the coactive cell with the strongest mean effect of coactive cells within 60 um):
coactive receivers filled by the effect, other receivers open, ligand-expressing cells as sources
(orange ligand 1, teal ligand 2, dark both; sources without a link faint), and lines from each
coactive receiver to sources within the CCC radius, width = ligand counts x exp(-(d / decay)^2)
with the radius and decay scale of `spax_ccc` (120 x 100 mm). When both channels use the same
ligand, sources are shown as that one ligand. Signal map: point sizes and colours per class
(`bg_*` other cell types, `none_*` receivers without signal, `one_size`, `both_size`) and the extent
arguments of the maps; source zoom: `point_scale` (all points), `link_width`, `scale_um`.

