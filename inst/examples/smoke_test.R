# Small synthetic execution check only; never reads/recomputes biological data.
# Usage: Rscript smoke_test.R /absolute/path/to/engine/release /new/output/path
library(SpaXTalk)
args <- commandArgs(TRUE); stopifnot(length(args)==2)
engine <- normalizePath(args[1]); root <- args[2]; stopifnot(!dir.exists(root))
dir.create(root,recursive=TRUE)

# Single cells on a 10 um grid, two cell types; T1 responds to channels L1=R1 and L2=R2
# with a planted positive interaction in type_A (log fold change 0.8 when both are active).
simulate <- function(seed, interaction) {
  set.seed(seed); xy <- expand.grid(x=0:39,y=0:39)*10; n <- nrow(xy)
  bg <- paste0("BG",1:50); genes <- c("R1","R2","L1","L2","T1","NT1","H1",bg); cells <- paste0("cell",seq_len(n))
  type <- ifelse(xy$x<200,"type_A","type_B")
  m <- matrix(0,length(genes),n,dimnames=list(genes,cells))
  m["R1",] <- stats::rpois(n,0.9); m["R2",] <- stats::rpois(n,0.9)
  m["L1",] <- stats::rpois(n,0.7); m["L2",] <- stats::rpois(n,0.7); m["H1",] <- stats::rpois(n,1)
  m[bg,] <- stats::rpois(length(bg)*n,2)  # background genes: totals are not dominated by T1
  d2 <- as.matrix(stats::dist(xy))^2; w <- exp(-d2/10^2); w[d2>25^2] <- 0; diag(w) <- 0; w <- w/rowSums(w)
  a1 <- (m["R1",]*(w %*% m["L1",]))[,1]>0; a2 <- (m["R2",]*(w %*% m["L2",]))[,1]>0
  eff <- ifelse(type=="type_A",interaction,0)
  m["T1",] <- stats::rpois(n,3*exp(0.3*a1+0.3*a2+eff*a1*a2)); m["NT1",] <- stats::rpois(n,3)
  m <- m + 0  # keep integer-valued doubles
  list(exp_data=Matrix::Matrix(m,sparse=TRUE),meta=data.frame(x=xy$x/10,y=xy$y/10,celltype=type,row.names=cells))
}
dbdir <- file.path(root,"db"); dir.create(dbdir)
lr <- data.frame(From=c("L1","L2","H1"),To=c("R1","R2","H1"),Pathway=c("Test1","Test2","Homophilic"),LR=c("L1=R1","L2=R2","H1=H1"))
rt <- data.frame(From=c("R1","R2","R1","H1"),To=c("T1","T1","NT1","T1"),PPR=c(0.4,0.3,0.2,0.1))
rt$Pathway <- "Synthetic"; rt$Category <- "Organismal Systems"; rt$Subcategory <- "Immune system"
utils::write.table(lr,file.path(dbdir,"LRDB.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
utils::write.table(rt,file.path(dbdir,"RTDB.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
writeLines("T1",file.path(dbdir,"TF_names.txt"))
db <- list(lr=file.path(dbdir,"LRDB.tsv"),rt=file.path(dbdir,"RTDB.tsv"),tf=file.path(dbdir,"TF_names.txt"))

states <- list()
for(k in 1:2) {
  dir <- file.path(root,paste0("sample",k)); dir.create(dir)
  input <- spax_prepare(simulate(100+k,0.8),file.path(dir,"inputs"),source_unit_um=10,bin_um=0,
                        annotation="celltype",database=db)
  # Mandatory physical arguments must fail before creating a computation stage.
  if(k==1) stopifnot(inherits(try(spax_ccc(input,file.path(dir,"missing_distance"),engine=engine),silent=TRUE),"try-error"))
  ccc <- spax_ccc(input,file.path(dir,"core"),radius_um=25,decay_scale_um=10,engine=engine,threads=2)
  if(k==1) {
    grn <- spax_grn(ccc)
    stopifnot(all(endsWith(readLines(file.path(grn$core,"grn_names_edge.txt")),"=T1")))
    paths <- spax_paths(grn)
    f <- read.csv(file.path(paths$paths,"all_TF_paths.csv"))
    stopifnot(all(abs(tapply(f$fidelity,f$tf,sum)-1)<1e-10))
  }
  states[[k]] <- spax_interaction(ccc,cell_types=c("type_A","type_B","absent_type"),
                                  min_coactive=20,min_main_active=10,min_tf_units=20,min_type_units=200,M0=10,
                                  sample=paste0("sample",k),condition=c("cond1","cond2")[k])
}
r <- read.csv(file.path(states[[1]]$interaction,"interaction_results.csv"))
hit <- r[r$tf=="T1" & r$lr1=="L1=R1" & r$lr2=="L2=R2",]
stopifnot(nrow(hit)==2, all(r$tf=="T1"), !any(grepl("H1=H1",c(r$lr1,r$lr2))))
stopifnot(hit$g_mle[hit$cell_type=="type_A"]>0.4, hit$q_lrt[hit$cell_type=="type_A"]<0.05)
u <- read.csv(file.path(states[[1]]$interaction,"untested.csv"))
stopifnot("too_few_units" %in% u$reason)
cohort <- spax_cohort(states,file.path(root,"cohort"),min_samples=1)
stopifnot(nrow(cohort)>0, any(is.finite(cohort$p_between)))
eff <- spax_effects(states[[1]],cohort=cohort)
e <- read.csv(file.path(eff$interaction_effects,"effects.csv"))
ea <- e[e$cell_type=="type_A" & e$lr1=="L1=R1" & e$lr2=="L2=R2",]
stopifnot(nrow(ea)==1, ea$g_graded>0, sign(ea$g_graded)==sign(ea$g_mle))
ec <- spax_effect_cells(eff,"type_A","T1","L1=R1","L2=R2")
stopifnot(sum(ec$coactive)==ea$coactive, all(ec$log_effect[!ec$coactive]==0), all(abs(ec$effect[ec$coactive]-exp(ea$g_graded*ec$s1[ec$coactive]*ec$s2[ec$coactive]))<1e-8))
cal <- spax_calibrate(states[[1]],npairs=2,null_reps=2,power_reps=1)
stopifnot(file.exists(file.path(cal$interaction_calibration,"calibration_rejection_alpha05.csv")))
stopifnot(ncol(spax_read_matrix(states[[1]],"ccc"))==3)
# Unaggregated alternative preparation modes, without refitting.
for(mode in c("mean","normalized")) spax_prepare(simulate(7,0),file.path(root,paste0("prep_",mode)),source_unit_um=10,bin_um=0,mode=mode,log1p=TRUE,annotation="celltype",database=db)
cat("SMOKE_PASS: single-cell preparation -> CCC -> TF-only GRN -> paths -> cell-type interaction -> calibration -> cohort -> graded effects\n")
