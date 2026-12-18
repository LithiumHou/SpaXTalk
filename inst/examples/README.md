# Example scripts

After installation the scripts are also available at
`system.file("examples", package = "SpaXTalk")`.

| Script | What it does | Usage |
|---|---|---|
| `demo.R` | Quick-start tutorial ([docs/demo.md](../../docs/demo.md)) on the MOSTA mouse embryo section E11.5_E1S1: every stage, the plots and the joint-effect tests in Brain. About 5 minutes and 10 GB of memory. | `Rscript demo.R EXPORT_DIR OUT_DIR [FIG_DIR] [THREADS]` |
| `prep_mosta.py` | Converts a MOSTA `.h5ad` file (raw counts, coordinates, annotation) into the folder read by `demo.R`. Needs numpy, pandas, scipy and anndata. | `python prep_mosta.py FILE.h5ad OUT_DIR SAMPLE_NAME` |
| `smoke_test.R` | Runs every stage on 1,600 synthetic cells with a planted interaction and prints `SMOKE_PASS`. It is an execution check only. | `Rscript smoke_test.R ENGINE_DIR NEW_OUTPUT_DIR` |
| `workflow.R` | Template for one sample: preparation, CCC and interaction tests. Later stages are included as comments. | Edit the input path, column names, distances and cell types, then run it |
| `xenium5k_singlecell.R` | Cohort analysis for per-sample exports: every sample, then pooling across samples and conditions. Completed stages are reused when it is rerun. | `Rscript xenium5k_singlecell.R EXPORT_ROOT RESULTS_ROOT ENGINE_DIR [THREADS] [SAMPLE ...]` |
| `plot_examples.R` | Renders every ported SpaXTalk plot for one sample. Needs `spax_paths(..., cellwise = TRUE)`. | `Rscript plot_examples.R CCC_DIR PATHS_DIR OUT_DIR [CELL_TYPE]` |
| `plot_interaction.R` | Draws the volcano and chord plots of the interaction tests. If `spax_effects` has been run, it also draws effect maps of the top pair. | `Rscript plot_interaction.R INTERACTION_DIR OUT_DIR` |

`ENGINE_DIR` is the path returned by `spax_build()`.

The cohort script expects one directory per sample containing the following files:

- `genes.txt`
- `cells.txt`
- `exp_data.mtx`
- `meta.csv`, with `x`/`y` coordinates in units of 10 µm
- `celltypes.csv`
- `qc.json`, holding the condition

For other layouts, adapt its `read_export()` function.
