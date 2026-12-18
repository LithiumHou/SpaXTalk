# Validation

## Version 0.4.0 (macOS arm64, 2026-12-18)

Renamed from SpaXtalkWorkflow 0.3.0 to SpaXTalk, as the Rust-based successor of SpaXTalk
0.1.1 (branch `rust-version`). There are no changes to the computation: the R and Rust
code are those of SpaXtalkWorkflow 0.3.0. Other changes:
- the package name used in `system.file()`;
- the engine cache directory (`engine-0.4.0`);
- `R/globals.R`, which declares the column names used in plotting so that R CMD check does
  not flag them;
- the argument list of `?spax_plots`;
- the LICENSE stub, with the full text moved to `LICENSE.md`;
- the documentation layout (`docs/`);
- `environment.yml` installs Rust (conda-forge `rust>=1.78`); the locked Rust dependencies are
  bundled as source (`inst/rust/vendor.tar.xz`, made with `cargo vendor --locked`), and
  `spax_build(offline=TRUE)` (default) compiles them without network access;
- Windows: the stage wrappers call `<bin>.exe` on Windows, and the Rust thread count
  (`RAYON_NUM_THREADS`) is set with `Sys.setenv()` around each call instead of `system2(env=)`,
  which on Windows is passed as a command-line argument. Untested on Windows;
- bundled mouse databases (`inst/extdata/mouse`, `spax_database("mouse")`). Their MD5 sums equal
  those recorded by the MOSTA analysis (`database_md5` in the stage state), and the two source
  `.rda` files are byte-identical to `data/` of SpaXTalk 0.1.1.

Platforms: run on macOS arm64 (this check) and, for the same computation code (0.3.0), on
Linux x86_64 for the Xenium 5K, CRC and MOSTA analyses. Windows has not been tested.

Checks: `R CMD check --no-manual` (result below), and `inst/examples/smoke_test.R` with an
engine built by `spax_build()` from the installed package (`SMOKE_PASS`). Session: R 4.5.3,
rustc/cargo 1.99.1, macOS 26.6.2.

## SpaXtalkWorkflow 0.3.0 (macOS arm64, 2026-11-06)

Changes from 0.2.0: the 40 um candidate survey, block-wild overall interaction test,
Model A spatial fields and spatial heterogeneity test (R `spax_survey`, `spax_effect`,
`spax_select`, `spax_fields`, `spax_spatial_test`, `spax_results`; Rust `combo-*`,
`field-*`, `power-probe`, `knn-check` and their modules) were removed. Added: Rust
`spax-interaction` and R `spax_interaction`, `spax_cohort`, `spax_calibrate`.

Checks performed:

- Rust unit tests: distribution tails against scipy (relative error <= 1e-8 down to
  1e-88), Cholesky and Jacobi eigen-decomposition.
- `inst/examples/smoke_test.R` (1,600 synthetic single cells, two cell types, two
  samples): Seurat-free list input -> single-cell preparation -> CCC -> TF-only GRN ->
  paths -> interaction -> calibration (small) -> cohort. The planted interaction in
  `type_A` (log fold change 0.8) was estimated at 0.62 and 0.74 (q < 1e-14); `type_B`
  (no interaction) at -0.03 and 0.00. Homophilic channels and too-small cell types were
  excluded/reported. Result: `SMOKE_PASS`.
- Real-data equivalence on Xenium 5K sample RUN1_SLIDE1_S3 (103,899 cells; Epithelium,
  Fibroblasts, Macrophages; radius 25 um, decay 10 um):
  - `spax-ccc` single-cell CCC equals an independent Python implementation (relative
    difference 3.7e-16).
  - `spax-interaction` equals a Python reference implementation of the same method using
    the same Moran eigenvectors: identical candidate sets (5,088 pairs, 143 type × TF
    fits), identical coactive counts and observed counts; relative differences <= 1.2e-8
    for all p values and <= 1.3e-9 for estimates; identical BH q < 0.05 calls (LRT 27,
    score 37).
  - Run time for the sample: 41 s for preparation + CCC + interaction (16 threads).

- Plotting (ported from the original SpaXTalk package): all 20 functions rendered by
  `inst/examples/plot_examples.R` on the synthetic smoke outputs and on Xenium 5K sample
  RUN2_SLIDE1_S8 (15,029 cells; GRN + cellwise paths 1.2 min; all plots 9 s). The
  sender-resolved CCC recomputed in R sums over senders to the `spax-ccc` matrix (max abs
  difference 3.6e-15 synthetic, 3.8e-12 real).
- Full cohort (19 samples) run with `inst/examples/xenium5k_singlecell.R` in about 8 min;
  a sample without any testable pair (RUN2_SLIDE1_S8) now yields empty tables instead of an
  error.

- Graded per-cell effects (`spax_effects`, Rust `spax-interaction --effects`): on all
  Xenium 5K samples (146 pairs: 66 layer-1 significant rows plus the samples' stable rows
  of the 7 pooled-significant layer-3 hypotheses) the Rust results equal an independent
  Python implementation of the same models (relative differences <= 6e-11 for estimates,
  <= 1.5e-9 for p values); the reproduced indicator estimates equal `g_mle` (<= 3e-13).
  The graded estimate has the sign of the indicator estimate for all 66 layer-1 rows
  (59 with graded LRT p < 0.05); the intensity term has BH q < 0.05 (within sample) for 6.
  Run time for the cohort: 2.5 min. Smoke test extended (`SMOKE_PASS` with graded effects).

Not established here: numerical equivalence of the Lanczos eigenvectors with ARPACK
(they are an approximate top-30 basis; `types.csv` reports the largest Ritz residual),
statistical calibration on other samples (`spax_calibrate` must be run explicitly), and
robustness to segmentation errors. The 0.2.0 assembly corresponds to project commit
`fb57de9`; 0.3.0 was modified in place from that archive (original archive:
`SpaXtalk_R_Rust_workflow_20261106.zip`).

Session of the 0.3.0 checks: R 4.5.3 (aarch64-apple-darwin20.0.0), SeuratObject 5.4.0,
Matrix 1.7.6, jsonlite 2.0.0, rustc/cargo 1.99.1, macOS 26.6.2.

## Version 0.2.0 (Ubuntu 22.04 x86_64, 2026-11-06)

Execution check of the then-included 40 um workflow on 400 synthetic cells
(`SMOKE_PASS`); see the original archive for its details. That workflow has been removed.
