# SpaXTalk (Rust version, 0.4.0)

This branch (`rust-version`) holds the Rust-based rewrite of SpaXTalk. The R-only
version 0.1.1 remains on `main`.

R interface to the SpaXTalk analysis of spatial transcriptomics data. The package
infers cell–cell communication (CCC) and receptor-to-transcription-factor regulation
on single cells or spatial bins. It then tests, separately for each receiver cell
type, whether two signalling channels jointly regulate a transcription factor. The
tests run within samples and across samples and conditions.

R handles input, annotation and plotting. The computation is done by Rust
executables, which the package compiles from the bundled source on first use. No
Python is needed. The repository includes frozen human and mouse
ligand–receptor, receptor–target and TF databases (`spax_database("human")`,
`spax_database("mouse")`).

## Requirements

Used on macOS (arm64) and Linux (x86_64). Windows should work, since the code uses the
`.exe` executables and passes the thread count portably, but it has not been tested.

- R ≥ 4.3 with `Matrix` and `jsonlite`. `SeuratObject` is needed only for Seurat
  input.
- Rust and Cargo ≥ 1.78, with `cargo` on `PATH`, and a C/C++ linker. Install them with
  conda (`conda install -c conda-forge rust`) or with rustup (<https://rustup.rs>). Rust is
  only needed once, to compile the engine with `spax_build()`.
- Plotting functions use optional packages listed under `Suggests` in
  `DESCRIPTION`, such as ggplot2 and ComplexHeatmap.

A conda environment with R, the C compilers and Rust is provided in `environment.yml`:

```bash
conda env create -f environment.yml
conda activate spaxtalk-r
```

## Installation

From GitHub:

```r
# install.packages("remotes")
remotes::install_github("LithiumHou/SpaXTalk", ref = "rust-version")
```

or from a local clone:

```bash
git clone -b rust-version https://github.com/LithiumHou/SpaXTalk.git
R CMD INSTALL SpaXTalk
```

Then build the Rust engine once per machine:

```r
library(SpaXTalk)
engine <- spax_build()   # compiles the bundled Rust source; returns the binary directory
```

The build needs no internet access: the Rust dependencies (`rayon` and the crates it
uses) are bundled in the package as source, in `inst/rust/vendor.tar.xz`. It typically takes
under a minute. The binaries are cached in the R user cache directory, outside the installed
package.

## Check the installation

```r
script <- system.file("examples", "smoke_test.R", package = "SpaXTalk")
system2(file.path(R.home("bin"), "Rscript"),
        shQuote(c(script, engine, file.path(tempdir(), "spax_smoke"))))
```

The smoke test runs the whole workflow on 1,600 synthetic cells with a planted
interaction. When it succeeds it prints `SMOKE_PASS`.

## Quick start

```r
library(SpaXTalk)
engine <- spax_build()

obj   <- readRDS("my_sample_seurat.rds")   # raw counts + metadata with x, y and cell type
input <- spax_prepare(obj, out = "results/sample1/inputs",
                      source_unit_um = 1,        # micrometres per coordinate unit
                      bin_um = 0,                # keep single cells
                      annotation = "celltype")

# Distances have no defaults; choose them for your tissue and platform.
ccc <- spax_ccc(input, out = "results/sample1/core",
                radius_um = 25, decay_scale_um = 10, engine = engine, threads = 16)

res <- spax_interaction(ccc, cell_types = c("Epithelium", "Fibroblasts", "Macrophages"),
                        sample = "sample1", condition = "control")

# After every sample has been analysed in its own directory:
cohort <- spax_cohort(list(res, res2, res3), out = "results/cohort")
eff    <- spax_effects(res, cohort = cohort)
```

To run the spatial GRN and the fidelity/specificity path summaries, call
`spax_grn(ccc)` and then `spax_paths(grn)`. The interaction tests do not need these
two stages.

Every stage writes to a new directory and saves a `state.rds`. Existing output is
never overwritten. To continue in a later session, reload that file with
`readRDS()`.

## Documentation

| Document | Contents |
|---|---|
| [docs/demo.md](docs/demo.md) | Quick-start tutorial on a mouse embryo section (MOSTA E11.5), with figures |
| [docs/getting_started.md](docs/getting_started.md) | Step-by-step guide: input format, each stage, outputs, plots |
| [docs/API.md](docs/API.md) | Full reference: arguments, model definitions, output files |
| [inst/examples/](inst/examples) | Ready-to-run scripts (single sample, cohort, plots, smoke test) |
| [docs/DATABASES.md](docs/DATABASES.md) | Provenance of the bundled databases; hashes in [docs/database_manifest.tsv](docs/database_manifest.tsv) |
| [docs/VALIDATION.md](docs/VALIDATION.md) | Checks performed for this version, and their limits |

Help pages in R: `?spax_workflow`, `?spax_plots`, `?spax_interaction_plots`.

## Repository layout

```
R/                 R functions (preparation, stage wrappers, interaction, plotting)
man/               R help pages
inst/rust/         Rust source of the computation engine (compiled by spax_build)
inst/extdata/      bundled human databases (LRDB, RTDB, TF list) and reference snapshots
inst/examples/     example and test scripts
docs/              reference documentation
tools/             provenance script used to assemble the original archive (not needed at runtime)
environment.yml    optional conda environment
```

## License

The code is released under the MIT license (see `LICENSE.md`). The bundled database
content comes from CellChat and KEGG, whose usage and distribution terms apply
separately (see `docs/DATABASES.md`). The bundled Rust crates in
`inst/rust/vendor.tar.xz` (rayon, rayon-core, crossbeam-deque, crossbeam-epoch,
crossbeam-utils, either) are distributed under their own MIT or Apache-2.0 licenses.

## Citation

If you use SpaXTalk, please cite the SpaXTalk paper (citation to be added
on publication).
