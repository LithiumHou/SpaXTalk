# Frozen database provenance

This package uses the same human database contents as the Xenium5K analysis,
without downloading an unpinned current database on first use.

- `inst/extdata/human/LRDB.tsv`: CellChat-derived ligand–receptor entries,
  exported as From, To, Pathway, LR. Pathway is the LR communication pathway.
- `inst/extdata/human/RTDB.tsv`: project KEGG PPR receptor–target table, including
  From, To, PPR, Pathway, Category and Subcategory. Category/Subcategory preserve
  the database KEGG hierarchy, rather than manually assigned immune/metabolic
  classes. These assignments are receptor–target annotations.
- `inst/extdata/human/TF_names.txt`: 1,639-symbol TF list from the existing
  `TF_names_v_1.01.txt` used by the Xenium workflow.
- `inst/extdata/reference/CellChat_human.rda` and `KEGG_PPR_human.rda`: original
  project serialized database snapshots, supplied for provenance. Runtime uses
  the frozen TSVs, not an installed version of another database package.

The TSV sources are the actual run inputs at
`outputs/xen5k_consensus_desc_2f7042e/RUN1_SLIDE2_S7/inputs/` on the computation
host. The TF snapshot is from
`outputs/xen5k_modelA_region_2f7042e_20261103/TF_names_v_1.01.txt`.
These are provenance identifiers, not paths required on a new computer.

Exact upstream CellChat/KEGG release/build timestamps cannot be verified from the
serialized project files. Do not infer a release from the download date. The
file hashes in `docs/database_manifest.tsv` identify the actual contents. The separate
code/database distinction matters: project MIT licensing does not replace
CellChat or KEGG usage/distribution terms. Consult those terms before downstream
redistribution; no broader database license is asserted here.

## Mouse databases

`spax_database("mouse")` returns the files in `inst/extdata/mouse/`, which were used for the
MOSTA mouse-embryo analysis. Their MD5 sums equal those recorded by that analysis.

- `LRDB.tsv` and `RTDB.tsv`: exported unchanged from `CellChat_mouse.rda` and
  `KEGG_PPR_mouse.rda` in `data/` of SpaXTalk 0.1.1, with the same recipe as the human TSVs.
  The recipe was first checked to reproduce the bundled human TSVs.
- `TF_names.txt`: every mouse gene that is an MGI ortholog of a symbol in the human TF list,
  one-to-many included. The ortholog table is `HOM_MouseHumanSequence.rpt` from
  <https://www.informatics.jax.org/downloads/reports/>. This gives 1,639 human → 1,417 mouse
  symbols.
- `inst/extdata/reference/CellChat_mouse.rda` and `KEGG_PPR_mouse.rda`: the source snapshots,
  byte-identical to those in SpaXTalk 0.1.1, included for provenance.

The build script is `tools/make_mouse_db.R`. The MGI table is not redistributed. Licensing is
as for the human files: CellChat and KEGG terms apply.

Supply alternative compatible databases with
`spax_prepare(..., database=list(lr="LRDB.tsv", rt="RTDB.tsv", tf="TFs.txt"))`.
Gene symbols must match expression and species. No online retrieval, identifier
conversion, Python preprocessing or manual classification is performed.

## Row counts (human)

- LR rows: 3228
- RT rows: 61157
- TF symbols: 1639

Mouse: LR rows 3361, RT rows 60582, TF symbols 1417.
