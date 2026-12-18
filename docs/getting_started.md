# Getting started

This guide takes one sample, then a cohort, through the workflow. Full argument
lists, model definitions and output columns are in [API.md](API.md).

## 0. Install and build the engine

```r
remotes::install_github("LithiumHou/SpaXTalk", ref = "rust-version")   # or R CMD INSTALL on a clone
library(SpaXTalk)
engine <- spax_build()
```

`spax_build()` compiles the Rust source bundled in the package and returns the
directory that holds the executables. It needs Rust/Cargo ≥ 1.78 (for example
`conda install -c conda-forge rust`), but no internet: the Rust dependencies are bundled. Run it once on each machine, and keep the
returned path for the stages below.

To check the installation, run the synthetic smoke test, which ends with `SMOKE_PASS`:

```bash
Rscript "$(Rscript -e 'cat(system.file("examples","smoke_test.R",package="SpaXTalk"))')" \
        /path/to/engine/release /tmp/spax_smoke
```

## 1. Input data

`spax_prepare()` accepts three kinds of input:

- a Seurat object;
- an `.rds` file containing a Seurat object;
- a plain list with two elements:
  - `exp_data`: genes × cells raw counts, sparse or dense. Values must be nonnegative integers, and row and column names must be unique.
  - `meta`: a data frame whose row names are the cell IDs. It needs numeric coordinate columns (default `x`, `y`) and a cell-type column.

Counts must be raw, not normalized or logged. You must state the coordinate unit
explicitly with `source_unit_um`, the number of micrometres per coordinate unit.
For example, use `1` for coordinates in µm and `10` for coordinates in units of
10 µm.

```r
input <- spax_prepare(obj, out = "results/sample1/inputs",
                      source_unit_um = 1, bin_um = 0, mode = "sum",
                      x = "x", y = "y", annotation = "celltype")
```

- `bin_um = 0` keeps single cells, which the interaction tests require. A positive
  value aggregates cells into square bins of that width.
- By default the bundled human databases are used. For mouse, use
  `database = spax_database("mouse")`. For other species or other databases, pass
  your own files:

  ```r
  spax_prepare(..., database = list(lr = "LRDB.tsv", rt = "RTDB.tsv", tf = "TFs.txt"))
  ```

  See [DATABASES.md](DATABASES.md) for the required columns.

## 2. Cell–cell communication

```r
ccc <- spax_ccc(input, out = "results/sample1/core",
                radius_um = 25, decay_scale_um = 10, engine = engine, threads = 16)
```

- **How CCC is computed.** For each receiving cell, CCC is the expression of its
  receptor multiplied by the ligand expression of its neighbours within
  `radius_um`. Each neighbour is weighted by `exp(-(d/decay_scale_um)^2)`.
- **No default distances.** `radius_um` and `decay_scale_um` have no defaults.
  Choose them for your tissue and platform; the values above are examples only.

## 3. Interaction tests within a sample

```r
res <- spax_interaction(ccc, cell_types = c("Epithelium", "Fibroblasts", "Macrophages"),
                        sample = "sample1", condition = "control")
```

The analysis runs separately for each receiver cell type and each TF.

- **Model.** A quasi-Poisson log-link model of TF counts is fitted once per
  receiver cell type and TF. It includes:
  - log total counts, as both an offset and a covariate;
  - main-effect indicators of channel activity;
  - a spatial intercept built from Moran eigenvectors of the cell type's kNN graph.
- **Test.** Each candidate pair of channels is then tested by adding the product
  of their two activity indicators (a 2 × 2 factorial interaction).
- **Edges.** Receptor → TF edges are restricted to TFs in the TF list. For each TF,
  the 10 records with the highest PPR are kept.
- **Activity.** A channel is active in a cell when its CCC is > 0 and at least 1%
  of the cell type's 95th percentile.
- **Exclusions.** Homophilic channels (ligand = receptor) are excluded. So are pairs
  whose TF is one of their own receptors or ligands, because these produce
  mechanical associations.
- **Significance.** The primary criterion is a likelihood-ratio BH q < 0.05 within
  the sample, with a stable estimate.

Main outputs, in `results/sample1/interaction/`:

| File | Contents |
|---|---|
| `interaction_results.csv` | all tested pairs |
| `significant.csv` | pairs passing the criterion |
| `layer2_between_types.csv` | the same pair compared between cell types |
| `untested.csv` | what was not tested and why |
| `summary.json` | counts and settings |

## 4. Across samples and conditions

Analyse every sample in its own directory (steps 1–3), then pool:

```r
cohort <- spax_cohort(list(res1, res2, res3), out = "results/cohort")
```

- **Pooling.** Random-effects pooling is done over all samples and within each
  condition. Conditions are then compared with a Q test.
- **Outputs.** The results are written to `layer3.csv`.
- **Independence.** Samples are treated as independent units. If one patient
  contributes several samples, pooled evidence is overstated.

## 5. Per-cell effects of significant pairs

```r
eff   <- spax_effects(res1, cohort = cohort)
cells <- spax_effect_cells(eff, "Epithelium", "MYB", "LAMA3=ITGB4", "LAMB3=ITGB4")
```

This step refits the selected pairs with graded channel scores. It gives a per-cell
effect and its coordinates for spatial maps. It does not change the significance
calls made in steps 3–4.

## 6. Optional stages

| Function | Purpose |
|---|---|
| `spax_grn(ccc)` then `spax_paths(grn)` | spatially varying receptor → TF regression and fidelity/specificity path summaries |
| `spax_calibrate(res)` | simulation check of the tests' calibration on your data; not run by default |
| `spax_read_matrix(state, "ccc")` | read a CCC or GRN matrix into R (full RAM read) |

## 7. Plots

Plotting functions take the stage states or their output directories. Two example
scripts render every plot type:

```bash
Rscript inst/examples/plot_examples.R    results/sample1/core results/sample1/paths plots/
Rscript inst/examples/plot_interaction.R results/sample1/interaction plots/interaction/
```

The `plot_examples.R` call needs `spax_paths(..., cellwise = TRUE)`. See
`?spax_plots` and `?spax_interaction_plots`.

## Working with stage directories

- Each stage writes to a new directory and refuses to overwrite an existing one.
- Each stage saves `state.rds`; reload it with `readRDS()` to continue.
- Paths stored in the state are absolute. If you move a results folder, rerun the
  later stages from the new location; do not edit the paths in the state by hand.
- Each stage directory also keeps the exact command and log of every Rust call
  (`*.log.command`, `*.log`).
