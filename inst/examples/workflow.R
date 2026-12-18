# Run on your analysis computer, after installing SpaXTalk.
library(SpaXTalk)
engine <- spax_build()                      # First run compiles the embedded Rust source.
obj <- readRDS("data/my_seurat.rds")          # Seurat RNA/counts and cell metadata.

# Single cells (bin_um=0). The annotation column must hold the cell type.
# Coordinates in micrometres: source_unit_um=1. Set this explicitly for your data.
input <- spax_prepare(obj, out="results/sample1/inputs", source_unit_um=1,
                      bin_um=0, mode="sum", log1p=FALSE,
                      assay_type="RNA", layer_type="counts",
                      x="x", y="y", annotation="celltype")

# Example physical distances ONLY: choose these for your tissue/resolution.
# There are no default radius or decay scale values.
ccc <- spax_ccc(input, out="results/sample1/core", radius_um=25,
                decay_scale_um=10, engine=engine, threads=16)

# Optional: spatial GRN and original path summaries (not needed by spax_interaction).
# grn <- spax_grn(ccc, ppr_top=10)
# paths <- spax_paths(grn, beta_thres=0.005)

# Cell-type-stratified interaction tests: layer 1 (within type) and layer 2 (between types).
res <- spax_interaction(ccc, cell_types=c("Epithelium","Fibroblasts","Macrophages"),
                        sample="sample1", condition="HC")

# Layer 3 after all samples have been analysed (each with its own directory):
# cohort <- spax_cohort(list(res, res2, res3), out="results/cohort")

# Graded per-cell effects (g * s1 * s2) for significant pairs (plus pooled-significant hypotheses):
# eff <- spax_effects(res, cohort=cohort)
# cells <- spax_effect_cells(eff, "Epithelium", "MYB", "LAMA3=ITGB4", "LAMB3=ITGB4")

# Optional calibration check by simulation (not part of the default workflow):
# cal <- spax_calibrate(res, npairs=200)

# Read numerical arrays only when needed (can consume substantial RAM).
# ccc_matrix <- spax_read_matrix(res, "ccc")
# Each function saves state.rds; the prepared input saves input.rds.
# Reload with readRDS() when continuing in a later R session.
