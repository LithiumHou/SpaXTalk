A Quick Start for SpaXTalk
================

- [Step 1: Load the package and build the engine](#step-1-load-the-package-and-build-the-engine)
- [Step 2: Load the spatial transcriptomics data](#step-2-load-the-spatial-transcriptomics-data)
- [Step 3: Prepare the SpaXTalk input](#step-3-prepare-the-spaxtalk-input)
- [Step 4: Load the prior knowledge](#step-4-load-the-prior-knowledge)
- [Step 5: Perform the SpaXTalk analysis](#step-5-perform-the-spaxtalk-analysis)
- [Step 6: Process the results](#step-6-process-the-results)
- [Step 7: Visualize the results](#step-7-visualize-the-results)
  - [Plot cell-cell communication](#plot-cell-cell-communication)
  - [Plot crosstalk](#plot-crosstalk)
- [Step 8: Test joint effects of two inputs](#step-8-test-joint-effects-of-two-inputs)

This tutorial analyzes one section of a mouse embryo at E11.5 from the
Mouse Organogenesis Spatiotemporal Transcriptomic Atlas
([MOSTA](https://db.cngb.org/stomics/mosta/), Stereo-seq bin50). The
code is collected in [`inst/examples/demo.R`](../inst/examples/demo.R):

``` bash
python prep_mosta.py E11.5_E1S1.MOSTA.h5ad E11.5_E1S1 E11.5_E1S1
Rscript demo.R E11.5_E1S1 demo_results docs/demo_files 8
```

The whole tutorial ran in about 5 minutes with 8 threads on a MacBook
(Apple silicon) and used at most 10 GB of memory. The figures below are
the output of that run.

## Step 1: Load the package and build the engine

SpaXTalk computes communication, the receptor–TF regression and the
joint-effect tests in a compiled Rust engine. `spax_build()` compiles it
the first time it is called (about 10 seconds) and reuses it afterwards.
Rust and Cargo must be installed; see the [README](../README.md).

``` r
library(SpaXTalk)
engine <- spax_build()
```

## Step 2: Load the spatial transcriptomics data

Download section E11.5_E1S1 (1.8 GB) from CNGB:

``` bash
curl -L -O https://ftp.cngb.org/pub/SciRAID/stomics/STDS0000058/stomics/E11.5_E1S1.MOSTA.h5ad
```

[`prep_mosta.py`](../inst/examples/prep_mosta.py) (needs numpy, pandas,
scipy and anndata) extracts the raw counts (`layers["count"]`), the
coordinates converted to µm (one bin50 unit is 25 µm) and the published
tissue annotation, and writes them to the folder `E11.5_E1S1`:

``` bash
python prep_mosta.py E11.5_E1S1.MOSTA.h5ad E11.5_E1S1 E11.5_E1S1
```

Read the folder into R:

``` r
read_export <- function(dir) {
  genes <- readLines(file.path(dir, "genes.txt"))
  cells <- readLines(file.path(dir, "cells.txt"))
  m <- methods::as(Matrix::readMM(file.path(dir, "exp_data.mtx")), "CsparseMatrix")
  dimnames(m) <- list(genes, cells)
  meta <- read.csv(file.path(dir, "meta.csv"))
  ct <- read.csv(file.path(dir, "celltypes.csv"))
  list(exp_data = m,
       meta = data.frame(x = meta$x, y = meta$y, annotation = ct$celltype0, row.names = cells))
}

dat <- read_export("E11.5_E1S1")
dim(dat$exp_data)
#> [1] 26854 30124
sort(table(dat$meta$annotation), decreasing = TRUE)[1:5]
#>            Brain       Sclerotome     Dermomyotome Surface ectoderm           Cavity
#>             5794             3068             2966             2392             2314
```

The section contains 30,124 bins of 25 µm and 19 annotated tissues. The
examples below focus on the 5,794 Brain bins.

## Step 3: Prepare the SpaXTalk input

SpaXTalk needs **raw counts**, spatial coordinates and an annotation of
each cell or spot. Normalized data are not accepted, because the
joint-effect test models the counts directly.

The input can be a list with a gene-by-cell count matrix (`exp_data`)
and a metadata table (`meta`) with the columns `x`, `y` and
`annotation`, as returned by `read_export()` above. A Seurat object can
also be passed directly, with `assay_type = "RNA"` and
`layer_type = "counts"`.

``` r
input <- spax_prepare(
  dat,
  out = "demo_results/inputs",
  source_unit_um = 1,      # coordinates are already in µm
  bin_um = 0,              # keep every bin as its own unit
  database = spax_database("mouse")
)
rm(dat) # Release the memory
```

Each stage writes its results to its own directory and returns a small
state object. The state is also saved as `state.rds`, so a later R
session can continue with `readRDS()`.

## Step 4: Load the prior knowledge

SpaXTalk includes ligand–receptor (LRDB), receptor–TF (RTDB) and TF
databases for human and mouse. `spax_database()` returns their paths,
which are passed to `spax_prepare()` above:

``` r
db <- spax_database("mouse")
db
#> $lr  ".../SpaXTalk/extdata/mouse/LRDB.tsv"
#> $rt  ".../SpaXTalk/extdata/mouse/RTDB.tsv"
#> $tf  ".../SpaXTalk/extdata/mouse/TF_names.txt"
```

The sources and versions of the databases are described in
[DATABASES.md](DATABASES.md). Custom databases can be supplied in the same
format.

## Step 5: Perform the SpaXTalk analysis

Distances are given in µm. Here, senders within 50 µm of a receiver
(the first two rings of bin50 neighbors) are included, and their weights
decay with a Gaussian scale of 25 µm. These values have no default,
because a suitable range depends on the tissue and the spatial
resolution.

``` r
# Cell-cell communication (CCC) for every receiver and LR pair
ccc <- spax_ccc(input, out = "demo_results/core",
                radius_um = 50, decay_scale_um = 25,
                engine = engine, threads = 8)

# Spatially varying receptor-TF regression (GLSVC):
# the ten RTDB edges with the highest PPR are kept for each TF
grn <- spax_grn(ccc, ppr_top = 10)

# Ligand-receptor-TF pathways, fidelity and specificity;
# cellwise = TRUE also writes the pathways of each bin
paths <- spax_paths(grn, beta_thres = 0.005, cellwise = TRUE)
```

## Step 6: Process the results

``` r
meta    <- spax_meta(ccc)               # coordinates (µm) and annotation
ccc_mat <- spax_read_matrix(ccc, "ccc") # receiver x LR pair, sparse
xt      <- spax_xt(paths, "cell")       # pathways in each bin
dim(ccc_mat)
#> [1] 30124  2355
dim(xt)
#> [1] 4201818       7
```

`ccc_mat` holds the incoming CCC of each bin for 2,355 LR pairs. `xt` has
one row for each bin, ligand, receptor and TF, with the CCC (`Value`),
the local receptor–TF coefficient (`beta`) and the pathway score
(`Weight`). With `cellwise = TRUE` this table is large (about 400 MB on
disk for this section).

## Step 7: Visualize the results

### Plot cell-cell communication

Plot the strongest signals received by Brain bins:

``` r
brain <- rownames(meta)[meta$annotation == "Brain"]
ccc_brain <- ccc_mat[brain, , drop = FALSE]
Plot_DominantLR(ccc_brain, flag = "LR", topk = 20)
```

![](demo_files/dominant_lr.png)

Plot communication in space. For a given LR pair, `spax_sender_ccc()`
splits the incoming CCC of each receiver among its senders, and
`PlotSpa_SRVector()` draws an arrow from each sender to the receiver that
receives most of its signal. Restricting the receivers to Brain bins
keeps the sender-by-receiver matrix small:

``` r
top_lr <- names(sort(Matrix::colSums(ccc_brain), decreasing = TRUE))[1:2]
for (lr in top_lr) {
  sc <- spax_sender_ccc(ccc, lr = lr, receivers = brain)
  print(PlotSpa_SRVector(spax_aggregate_ccc(sc, "LR"), meta, threshold = 0.75))
}
```

| Ppia=Bsg | Mdk=Ncl |
|:---:|:---:|
| ![](demo_files/srvector_Ppia_Bsg.png) | ![](demo_files/srvector_Mdk_Ncl.png) |

### Plot crosstalk

Crosstalk can be visualized at either the single-cell or cell-group
level. Plot the six strongest pathways of the Brain bin with the largest
total pathway score:

``` r
xb <- xt[xt$Cell %in% brain, ]
cell <- names(which.max(tapply(xb$Weight, xb$Cell, sum)))
one_cell <- xt[xt$Cell == cell, ]
one_cell <- head(one_cell[order(one_cell$Weight, decreasing = TRUE), ], 6)
Plot_MultiLayer_Singlecell(
  one_cell,
  start_trim = 0.3, end_trim = 0.3, arrow_len_cm = 0.25,
  x_scale = 3.25, rect_width = 3, rect_height = 0.3, label_size = 3,
  layer_fill_colors = c(Ligand = "aquamarine", Receptor = "bisque", Target = "pink")
)
```

![](demo_files/multilayer_singlecell.png)

Plot crosstalk summed over all Brain bins:

``` r
lrt <- aggregate(Weight ~ Ligand + Receptor + TF, data = xb, sum)
PlotXT_Alluvial(lrt, topk = 20, vertical = FALSE)
```

![](demo_files/alluvial.png)

In Brain, most of the pathway score runs from Notch ligands (Dlk1, Dll1,
Dll3) through Notch1–4 to Hes5 and Hes6, with smaller contributions from
Wnt7b through Fzd2/Fzd3, Mif through Cd44 and Fgf15 through Fgfr2.

Plot the spatial distribution of the specificity of the TF with the
largest pathway score in Brain (Hes6), here the share of each bin's
pathway score that reaches Hes6:

``` r
tf <- names(which.max(tapply(lrt$Weight, lrt$TF, sum)))
per_cell <- aggregate(Weight ~ Cell + TF, data = xt, sum)
per_cell$Spe <- per_cell$Weight / ave(per_cell$Weight, per_cell$Cell, FUN = sum)
spe <- per_cell[per_cell$TF == tf, ]
PlotSpa_Scatter(setNames(spe$Spe, spe$Cell), meta, pt_size = 0.3,
                legend_name = paste(tf, "specificity"))
```

![](demo_files/specificity_Hes6.png)

More plotting functions are shown in
[`inst/examples/plot_examples.R`](../inst/examples/plot_examples.R) and
listed in [API.md](API.md).

## Step 8: Test joint effects of two inputs

For every TF in a receiving population, `spax_interaction()` asks
whether receiving two inputs together is associated with TF counts
beyond what the two inputs explain separately. The joint coefficient *g*
is estimated from the counts with a Wald 95% confidence interval, and
each hypothesis gets a likelihood-ratio P value and a
Benjamini–Hochberg q value over all hypotheses tested in the section.
For each TF, the test uses the ten RTDB edges with the highest PPR and
the pairs of active LR inputs that reach the TF through these
receptors. It does not need `spax_grn()` or `spax_paths()`.

``` r
res <- spax_interaction(ccc, cell_types = "Brain",
                        sample = "E11.5_E1S1", condition = "E11.5")
tab <- read.csv(file.path(res$interaction, "interaction_results.csv"))
sig <- tab[tab$significant %in% TRUE, ]
sig <- sig[order(sig$q_lrt), ]
nrow(tab); nrow(sig)
#> [1] 19591
#> [1] 40
head(sig[, c("label", "coactive", "g_mle", "ci_lo", "ci_hi", "q_lrt")], 8)
#>                                    label coactive  g_mle  ci_lo  ci_hi    q_lrt
#>  (Dll1->Notch1) x (Dll1->Notch3) -> Hes5      604 -0.348 -0.454 -0.242 1.10e-05
#>  (Dlk1->Notch1) x (Dlk1->Notch3) -> Hes5      589 -0.323 -0.431 -0.215 8.45e-05
#>  (Dlk1->Notch1) x (Dll1->Notch3) -> Hes5      569 -0.322 -0.430 -0.214 8.45e-05
#>   (Fgf9->Fgfr2) x (Fgf15->Fgfr2) -> Sox2      720  0.559  0.371  0.747 8.64e-05
#>  (Dll3->Notch1) x (Dll3->Notch3) -> Hes5      538 -0.299 -0.409 -0.189 1.24e-03
#>   (Wnt7b->Fzd3) x (Wnt5b->Fzd3) -> Tead2     1504  0.385  0.239  0.531 1.24e-03
#>  (Dll1->Notch1) x (Dll3->Notch3) -> Hes5      519 -0.291 -0.401 -0.181 1.74e-03
#>   (Wnt3->Fzd3) x (Wnt8b->Fzd3) -> Tcf7l2      104  0.743  0.459  1.026 1.74e-03

Plot_InteractionVolcano(res, y = "q")
```

![](demo_files/joint_volcano.png)

Of 19,591 hypotheses, 40 reached q < 0.05. They include Notch inputs to
Hes5, FGF inputs to Sox2 and Wnt inputs to Tcf7l2 and Tead2. `coactive`
is the number of Brain bins in which both inputs are active. A negative
*g* means that TF counts in bins receiving both inputs are lower than
the two inputs predict separately; a positive *g* means they are higher.

`spax_effects()` refits the significant pairs with graded input scores
and returns the joint contribution in each coactive bin
(*g*<sub>graded</sub> × *s*<sub>1</sub> × *s*<sub>2</sub>, where *s* is the
percentile rank of each input among active bins):

``` r
eff <- spax_effects(res)
top <- sig[1, ]
d <- spax_effect_map_data(eff, "Brain", top$tf, top$lr1, top$lr2)
Plot_InteractionEffectMap(d, title = top$label, trim = 0.005)
Plot_InteractionTFMap(d, title = paste(top$tf, "expression"), trim = 0.005)
```

| Joint contribution | Hes5 expression |
|:---:|:---:|
| ![](demo_files/joint_effect_map.png) | ![](demo_files/joint_tf_map.png) |

In this section, the graded joint term of all 40 pairs had the same sign
as *g*, and 33 had P < 0.05. More maps (sources of the two
inputs, local niche composition) are drawn by
[`inst/examples/plot_interaction.R`](../inst/examples/plot_interaction.R).

When several sections or patients are available, analyze each in its
own `out` directory and pool the estimates of each hypothesis with a
random-effects model:

``` r
cohort <- spax_cohort(list(res1, res2, res3), out = "results/cohort")
eff1 <- spax_effects(res1, cohort = cohort)   # also maps pooled-significant pairs
```

For the input format, every stage and its outputs, see
[getting_started.md](getting_started.md).
