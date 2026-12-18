\name{spax_workflow}
\alias{spax_workflow}
\alias{spax_build}
\alias{spax_database}
\alias{spax_prepare}
\alias{spax_ccc}
\alias{spax_grn}
\alias{spax_paths}
\alias{spax_interaction}
\alias{spax_cohort}
\alias{spax_calibrate}
\alias{spax_effects}
\alias{spax_effect_cells}
\alias{spax_read_matrix}
\title{R API for the SpaXTalk R and Rust Workflow}
\description{Prepare analysis units in R, then run CCC, TF-restricted GRN, original
path summaries and single-cell, cell-type-stratified crosstalk interaction tests
through Rust programs. No Python or plotting code is required. See the
docs/API.md and README.md in the source repository for a complete description and output inventory.}
\usage{
spax_database(species = c("human", "mouse"))
spax_build(cache = file.path(tools::R_user_dir("SpaXTalk", "cache"),
                            "engine-0.4.0"), offline = TRUE)
spax_prepare(object, out, source_unit_um, bin_um = 40,
             mode = c("sum", "mean", "normalized"), log1p = FALSE,
             assay_type = "RNA", layer_type = "counts", x = "x", y = "y",
             annotation = "annotation", regions = NULL,
             database = spax_database())
spax_ccc(input, out, radius_um, decay_scale_um, engine,
          self_neighbor = FALSE, exp_thres = 0.01, threads = 20)
spax_grn(ccc, tf_list = file.path(ccc$inputs, "TF_names.txt"),
          ppr_top = 10, lambda = 1)
spax_paths(grn, out = file.path(grn$root, "paths"), beta_thres = 0.005,
            ccc_thres = 1e-4, cellwise = FALSE)
spax_interaction(ccc, cell_types, out = file.path(ccc$root, "interaction"),
                 tf_list = file.path(ccc$inputs, "TF_names.txt"), ppr_top = 10,
                 min_coactive = 100, min_main_active = 50, max_main = 16,
                 min_tf_units = 100, min_type_units = 500, M0 = 30, knn = 10,
                 ridge = 1, sample = basename(ccc$root),
                 condition = NA_character_, q = 0.05)
spax_cohort(states, out, min_samples = 2, q = 0.05)
spax_calibrate(interaction,
               out = file.path(interaction$root, "interaction_calibration"),
               npairs = 200, null_reps = 20, power_reps = 5, effect = 0.2,
               strong_tau = 20, seed = 3)
spax_effects(interaction,
             out = file.path(interaction$root, "interaction_effects"),
             cohort = NULL, q = 0.05)
spax_effect_cells(effects, cell_type, tf, lr1, lr2, all_cells = TRUE)
spax_read_matrix(state, what = c("ccc", "beta", "alpha"))
}
\arguments{
\item{cache}{Writable Cargo build/cache directory.}
\item{offline}{If TRUE (default), build without network access from the crate sources
bundled in the package (\code{inst/rust/vendor.tar.xz}); if FALSE, Cargo downloads the
locked crates from crates.io.}
\item{object}{Seurat object, RDS filename, or list with gene-by-cell raw-count
matrix \code{exp_data} and metadata data frame \code{meta}. Names must match.}
\item{out}{New output directory. Existing stages are not silently overwritten.}
\item{source_unit_um}{Required micrometres per input coordinate unit.}
\item{bin_um}{Spatial grid width in micrometres; zero retains original cells
(required for spax_interaction, which works on single cells).}
\item{mode}{Sum, mean or per-cell total-count normalization to 10,000 followed
by bin averaging. Normalized mode requires nonzero source-cell totals.}
\item{log1p}{Whether to log-transform. Off by default.}
\item{assay_type,layer_type}{Preferred Seurat assay/layer; original RNA/counts
fallback logic. Raw counts are required despite the selectable layer.}
\item{x,y,annotation}{Metadata column names; numeric coordinates and nonmissing
annotation. For spax_interaction the annotation must be the cell type.}
\item{regions}{Optional named cell-to-region vector, majority-aggregated and
exported as metadata only.}
\item{database}{List of LR TSV, receptor-target TSV and TF text filenames named
\code{lr}, \code{rt} and \code{tf}. Default frozen human databases; use
\code{spax_database("mouse")} for the bundled mouse databases.}
\item{species}{Species of the bundled databases returned by spax_database: \code{"human"} or \code{"mouse"}.}
\item{input,ccc,grn,interaction,state}{State returned by the preceding workflow
step. Save/load with saveRDS/readRDS.}
\item{radius_um,decay_scale_um}{Required positive physical distances. The kernel
is exp(-(distance/decay_scale_um)^2), truncated at radius and row normalized.}
\item{engine}{Binary directory returned by spax_build.}
\item{self_neighbor}{Include the identical analysis unit in its neighborhood.}
\item{exp_thres}{Expression prevalence threshold (fraction strictly greater than
this value) for GRN edges; stored at the CCC call. Default 0.01.}
\item{threads}{Positive number of Rust worker threads.}
\item{tf_list}{Filename or TF symbol vector. RTDB targets are restricted to it.}
\item{ppr_top}{Maximum PPR records per TF, descending; default 10. Database
order breaks ties.}
\item{lambda}{Nonnegative spatial regularization strength for GRN, default 1.}
\item{beta_thres,ccc_thres,cellwise}{Path-summary settings (see docs/API.md).}
\item{cell_types}{Annotation labels analysed separately as receiver cell types.}
\item{min_coactive}{Minimum units of the type in which both channels are active.}
\item{min_main_active,max_main}{Main-effect channels: at least this many active
units, at most \code{max_main} by activity (pair members always added).}
\item{min_tf_units}{Minimum units of the type with nonzero TF counts.}
\item{min_type_units}{Cell types with fewer units are skipped and reported.}
\item{M0}{Moran eigenvectors of the type's kNN graph used as spatial intercept.}
\item{knn}{Neighbours per unit for that graph.}
\item{ridge}{Ridge penalty on non-intercept GLM coefficients, default 1.}
\item{sample,condition}{Labels carried into the outputs; condition is required
by spax_cohort.}
\item{q}{BH threshold, strict inequality, default 0.05.}
\item{states}{List of spax_interaction states, or their directories / state.rds.}
\item{min_samples}{Minimum samples for pooled tests and per-condition means.}
\item{npairs,null_reps,power_reps,effect,strong_tau,seed}{Calibration
simulation size, planted log fold change, strong spatial-noise smoothing and seed.}
\item{what}{Named binary array to read completely into memory.}
\item{cohort}{Optional spax_cohort data frame, directory or layer3.csv; adds the
sample's rows of pooled-significant hypotheses to the effect refits.}
\item{effects}{State returned by spax_effects.}
\item{cell_type,tf,lr1,lr2}{One pair as written in effects.csv.}
\item{all_cells}{Include non-coactive units of the cell type (effect 1).}
}
\value{spax_database returns filenames; spax_build returns the executable
directory. Stage functions return a small state list with absolute paths and
settings and save it on disk. spax_cohort returns the layer-3 data frame.
spax_read_matrix returns a named numeric matrix. spax_effect_cells returns a data
frame of units with s1, s2, log_effect, effect and coordinates in micrometres.}
\details{spax_interaction fits, for every receiver cell type and TF, a quasi-Poisson
log-link null model with log total counts as offset and covariate, main-effect
channel indicators and a spatial intercept, then tests each candidate channel pair
by adding the product of the two activity indicators. Reported are a score test on
the null fit and a full refit (MLE, Wald, quasi-F likelihood ratio). Significance
uses the likelihood-ratio BH q over distinct hypotheses within a sample and requires
a stable estimate. Homophilic channels and pairs whose TF is a receptor or ligand of
the pair are excluded. Layer 2 compares the same pair between cell types (Cochran Q);
spax_cohort pools samples by DerSimonian-Laird random effects within condition and
tests differences between conditions. spax_calibrate is optional and not part of the
default workflow; it simulates null and planted-signal data from fitted null models.
spax_effects refits selected pairs with graded channel scores (within-type percentile
ranks among active units) and reports the per-cell effect g * s1 * s2 and a test of
whether the effect scales with intensity beyond coactivity.
A smoke test establishes execution only, not biological validity.}
\examples{
\dontrun{
library(SpaXTalk)
engine <- spax_build()
input <- spax_prepare(readRDS("data/my_seurat.rds"), "results/sample1/inputs",
                      source_unit_um=1, bin_um=0, annotation="celltype")
# Choose these distances for your own data; they are example values.
ccc <- spax_ccc(input, "results/sample1/core", radius_um=25,
                decay_scale_um=10, engine=engine)
res <- spax_interaction(ccc, cell_types=c("Epithelium","Fibroblasts"),
                        sample="sample1", condition="HC")
# After several samples: spax_cohort(list(res, ...), "results/cohort")
}
}
