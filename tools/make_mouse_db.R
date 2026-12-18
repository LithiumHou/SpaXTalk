# Provenance: how inst/extdata/mouse/ was built (run in a folder with source/ holding the files below).
# source/: CellChat_{human,mouse}.rda and KEGG_PPR_{human,mouse}.rda from SpaXTalk 0.1.1 (data/),
# and HOM_MouseHumanSequence.rpt from https://www.informatics.jax.org/downloads/reports/.
# LRDB/RTDB: exported unchanged from LithiumHou/SpaXTalk data/{CellChat,KEGG_PPR}_mouse.rda,
# the same way the bundled human TSVs were exported from the human .rda (checked below).
# TF list: every MGI mouse ortholog (incl. one-to-many) of the bundled human TF_names_v_1.01 symbols.
src <- "source"; pkg <- system.file("extdata", "human", package = "SpaXTalk")
w <- function(x, f) utils::write.table(as.data.frame(x), f, sep = "\t", quote = FALSE, row.names = FALSE)
# 1 check the export recipe on human
e <- new.env(); load(file.path(src, "CellChat_human.rda"), e); load(file.path(src, "KEGG_PPR_human.rda"), e)
tmp <- tempfile(); w(e$LRDB, tmp); stopifnot(identical(readLines(tmp), readLines(file.path(pkg, "LRDB.tsv"))))
x <- utils::read.delim(file.path(pkg, "RTDB.tsv"), stringsAsFactors = FALSE)
stopifnot(all.equal(x, as.data.frame(e$RTDB), check.attributes = FALSE, tolerance = 1e-13))   # only float print digits differ
cat("human export recipe reproduces bundled TSVs\n")
# 2 mouse LRDB/RTDB
m <- new.env(); load(file.path(src, "CellChat_mouse.rda"), m); load(file.path(src, "KEGG_PPR_mouse.rda"), m)
w(m$LRDB, "LRDB.tsv"); r <- as.data.frame(m$RTDB); r$PPR <- format(r$PPR, digits = 15, trim = TRUE); w(r, "RTDB.tsv")
# 3 TF list via MGI orthologs
h <- utils::read.delim(file.path(src, "HOM_MouseHumanSequence.rpt"), check.names = FALSE, quote = "")
h <- h[, c("DB Class Key", "Common Organism Name", "Symbol")]; names(h) <- c("k", "org", "sym")
hs <- h[h$org == "human", ]; mm <- h[h$org == "mouse, laboratory", ]
tf_h <- readLines(file.path(pkg, "TF_names.txt")); tf_m <- sort(unique(mm$sym[mm$k %in% hs$k[hs$sym %in% tf_h]]))
writeLines(tf_m, "TF_names.txt")
cat(sprintf("LR %d, RT %d, TF human %d -> mouse %d (MGI orthologs)\n", nrow(m$LRDB), nrow(m$RTDB), length(tf_h), length(tf_m)))
rt_tf <- unique(m$RTDB$To); cat("RT targets that are TFs:", sum(rt_tf %in% tf_m), "of", length(rt_tf), "\n")
eh <- unique(e$RTDB$To); cat("human RT targets that are TFs:", sum(eh %in% tf_h), "of", length(eh), "\n")
