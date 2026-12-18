# Single-cell, cell-type-stratified interaction analysis (layers 1-3) and optional calibration.

.tf_file <- function(tf_list, file) {
  if(is.character(tf_list) && length(tf_list)==1 && file.exists(tf_list)) tf_list <- readLines(tf_list,warn=FALSE)
  tf_list <- sort(unique(trimws(tf_list))); tf_list <- tf_list[nzchar(tf_list)]
  if(!length(tf_list) || anyNA(tf_list) || any(grepl("[\r\n=]",tf_list))) stop("Nonempty TF gene list required")
  writeLines(tf_list,file); file
}

.interaction_args <- function(s) {
  p <- s$interaction_settings
  c(.shared(s),"--coord-unit-um",s$unit,"--threads",s$threads,"--exp-thres",s$exp_thres,
    "--tf-list",p$tf_file,"--cell-types",paste(p$cell_types,collapse=","),"--ppr-top",p$ppr_top,
    "--min-coactive",p$min_coactive,"--min-main-active",p$min_main_active,"--max-main",p$max_main,
    "--min-tf-units",p$min_tf_units,"--min-type-units",p$min_type_units,"--m0",p$M0,"--knn",p$knn,
    "--ridge",p$ridge)
}

# Display label of a channel pair, "(L1->R1) x (L2->R2) -> TF" (lr names are "ligand=receptor").
# ASCII in tables; .pretty_label() (visualization_interaction.R) swaps in arrows for plotting.
.pair_label <- function(lr1, lr2, tf) {
  if(!length(lr1)) return(character())
  paste0("(",sub("=","->",lr1,fixed=TRUE),") x (",sub("=","->",lr2,fixed=TRUE),") -> ",tf)
}

# BH over the representative row of each hypothesis; duplicates inherit its q value.
.bh_by_hypothesis <- function(p, hypothesis, representative) {
  qr <- stats::p.adjust(p[representative],"BH")
  qr[match(hypothesis,hypothesis[representative])]
}

.interaction_tables <- function(s, q) {
  dir <- s$interaction; d <- .read(file.path(dir,"tests_raw.csv"))
  layer2 <- data.frame()
  if(nrow(d)) {
    d <- d[order(d$cell_type,d$tf,d$lr1,d$lr2),,drop=FALSE]
    split2 <- function(x,i) vapply(strsplit(x,"=",fixed=TRUE),`[`,character(1),i)
    rset <- mapply(function(a,b) paste(sort(unique(c(a,b))),collapse=" + "),split2(d$lr1,2),split2(d$lr2,2))
    lset <- mapply(function(a,b) paste(sort(unique(c(a,b))),collapse=" + "),split2(d$lr1,1),split2(d$lr2,1))
    d$receptors <- unname(rset); d$ligands <- unname(lset)
    d$hypothesis <- paste(d$cell_type,d$tf,d$receptors,d$ligands,sep="|")
    d$label <- .pair_label(d$lr1,d$lr2,d$tf)
    d$is_duplicate <- duplicated(d$hypothesis); representative <- !d$is_duplicate
    for(test in c("score","wald","lrt")) d[[paste0("q_",test)]] <- .bh_by_hypothesis(d[[paste0("p_",test)]],d$hypothesis,representative)
    d$unstable <- !d$refit_converged | d$obs_P==0 | abs(d$g_mle)>5
    d$unstable[is.na(d$unstable)] <- TRUE
    d$ci_lo <- d$g_mle-1.96*d$se_mle; d$ci_hi <- d$g_mle+1.96*d$se_mle
    d$significant <- !d$is_duplicate & !d$unstable & is.finite(d$q_lrt) & d$q_lrt<q
    mk <- .read(file.path(dir,"markers.csv")); mkey <- paste(mk$cell_type,mk$gene,sep="\034")
    d$tf_is_marker <- paste(d$cell_type,d$tf,sep="\034") %in% mkey
    d$receptor_is_marker <- vapply(seq_len(nrow(d)),function(i) any(paste(d$cell_type[i],strsplit(d$receptors[i]," + ",fixed=TRUE)[[1]],sep="\034") %in% mkey),logical(1))
    d <- .annotate(d,s)
    # layer 2: the same (TF, receptor set, ligand set) across cell types
    e <- d[!d$is_duplicate & !d$unstable & is.finite(d$se_mle) & d$se_mle>0,,drop=FALSE]
    key <- paste(e$tf,e$receptors,e$ligands,sep="|")
    groups <- split(seq_len(nrow(e)),key); groups <- groups[lengths(groups)>=2]
    if(length(groups)) {
      layer2 <- do.call(rbind,lapply(groups,function(ii) {
        g <- e$g_mle[ii]; w <- 1/e$se_mle[ii]^2; gbar <- sum(w*g)/sum(w); Q <- sum(w*(g-gbar)^2)
        data.frame(tf=e$tf[ii[1]],receptors=e$receptors[ii[1]],ligands=e$ligands[ii[1]],label=e$label[ii[1]],n_types=length(ii),
                   Q=Q,p_het=stats::pchisq(Q,length(ii)-1,lower.tail=FALSE),
                   g_by_type=paste(sprintf("%s:%+.3f",e$cell_type[ii],g),collapse=";"),
                   n_types_significant=sum(e$significant[ii]),opposite_signs=any(g>0)&&any(g<0))
      }))
      layer2$q_het <- stats::p.adjust(layer2$p_het,"BH"); layer2 <- layer2[order(layer2$p_het),,drop=FALSE]
    }
  } else {
    # no testable pair in any requested cell type: keep the full column set in empty tables
    for(col in c("receptors","ligands","hypothesis","label")) d[[col]] <- character()
    for(col in c("is_duplicate","unstable","significant","tf_is_marker","receptor_is_marker")) d[[col]] <- logical()
    for(col in c("q_score","q_wald","q_lrt","ci_lo","ci_hi")) d[[col]] <- numeric()
  }
  d <- cbind(sample=rep(s$sample,nrow(d)),condition=rep(s$condition,nrow(d)),d)
  .csv(d,file.path(dir,"interaction_results.csv"))
  .csv(d[d$significant %in% TRUE,,drop=FALSE],file.path(dir,"significant.csv"))
  .csv(layer2,file.path(dir,"layer2_between_types.csv"))
  types <- .read(file.path(dir,"types.csv"))
  jsonlite::write_json(list(sample=s$sample,condition=s$condition,q=q,cell_types=types,
    n_pairs=nrow(d),n_hypotheses=sum(!d$is_duplicate),n_significant=sum(d$significant %in% TRUE),
    n_unstable=sum(!d$is_duplicate & d$unstable %in% TRUE),n_layer2_tested=nrow(layer2),
    n_layer2_heterogeneous=if(nrow(layer2)) sum(layer2$q_het<q) else 0L,
    criterion="LRT BH q < q over distinct hypotheses within the sample, stable estimate"),
    file.path(dir,"summary.json"),pretty=TRUE,auto_unbox=TRUE)
  d
}

spax_interaction <- function(ccc, cell_types, out=file.path(ccc$root,"interaction"),
                             tf_list=file.path(ccc$inputs,"TF_names.txt"), ppr_top=10,
                             min_coactive=100, min_main_active=50, max_main=16,
                             min_tf_units=100, min_type_units=500, M0=30, knn=10, ridge=1,
                             sample=basename(ccc$root), condition=NA_character_, q=0.05) {
  if(is.null(ccc$core) || !file.exists(file.path(ccc$core,"ccc_values.f64"))) stop("Run spax_ccc first")
  if(!is.character(cell_types) || !length(cell_types) || anyNA(cell_types) || any(grepl("[,\r\n]",cell_types))) stop("cell_types: annotation labels without commas")
  for(nm in c("ppr_top","min_coactive","min_main_active","max_main","min_tf_units","min_type_units","M0","knn")) .integer(get(nm),nm)
  .nonnegative(ridge,"ridge"); .positive(q,"q"); if(q>1) stop("q must not exceed 1")
  stopifnot(is.character(sample),length(sample)==1,nzchar(sample),length(condition)==1)
  s <- .stage(ccc,"interaction",out); s$sample <- sample; s$condition <- as.character(condition)
  s$interaction_settings <- list(cell_types=cell_types,tf_file=.tf_file(tf_list,file.path(s$interaction,"TF_names_requested.txt")),
    ppr_top=ppr_top,min_coactive=min_coactive,min_main_active=min_main_active,max_main=max_main,
    min_tf_units=min_tf_units,min_type_units=min_type_units,M0=M0,knn=knn,ridge=ridge,q=q)
  .call(s,"spax-interaction",c(.interaction_args(s),"--out",s$interaction),s$interaction)
  .interaction_tables(s,q)
  .save(s,s$interaction)
}

spax_calibrate <- function(interaction, out=file.path(interaction$root,"interaction_calibration"),
                           npairs=200, null_reps=20, power_reps=5, effect=0.2, strong_tau=20, seed=3) {
  if(is.null(interaction$interaction_settings)) stop("Supply the state returned by spax_interaction")
  for(nm in c("npairs","null_reps","power_reps")) .integer(get(nm),nm)
  .positive(effect,"effect"); .positive(strong_tau,"strong_tau"); .integer(seed,"seed",0)
  s <- .stage(interaction,"interaction_calibration",out)
  .call(s,"spax-interaction",c(.interaction_args(s),"--out",s$interaction_calibration,"--calibrate",
    "--npairs",npairs,"--null-reps",null_reps,"--power-reps",power_reps,"--effect",effect,
    "--strong-tau",strong_tau,"--seed",seed),s$interaction_calibration)
  s$calibration <- list(npairs=npairs,null_reps=null_reps,power_reps=power_reps,effect=effect,strong_tau=strong_tau,seed=seed)
  .save(s,s$interaction_calibration)
}

# Graded per-cell effects for selected pairs: significant rows of the sample, plus (optionally) the
# sample's rows for hypotheses pooled-significant in spax_cohort.
spax_effects <- function(interaction, out=file.path(interaction$root,"interaction_effects"), cohort=NULL, q=0.05) {
  if(is.null(interaction$interaction_settings)) stop("Supply the state returned by spax_interaction")
  .positive(q,"q"); if(q>1) stop("q must not exceed 1")
  r <- .read(file.path(interaction$interaction,"interaction_results.csv"))
  l3 <- character()
  if(!is.null(cohort)) {
    if(is.character(cohort)) cohort <- .read(if(dir.exists(cohort)) file.path(cohort,"layer3.csv") else cohort)
    cohort <- cohort[is.finite(cohort$q_all) & cohort$q_all<q,,drop=FALSE]
    l3 <- paste(cohort$cell_type,cohort$tf,cohort$receptors,cohort$ligands,sep="|")
  }
  r$in_layer3 <- if(nrow(r)) !r$is_duplicate & !r$unstable & r$hypothesis %in% l3 else logical()
  tg <- r[r$significant %in% TRUE | r$in_layer3,,drop=FALSE]
  s <- .stage(interaction,"interaction_effects",out); dir <- s$interaction_effects
  s$effects_settings <- list(q=q,cohort_hypotheses=length(l3))
  if(!nrow(tg)) {
    jsonlite::write_json(list(sample=s$sample,n_pairs=0L,note="no significant or cohort-selected pairs"),
                         file.path(dir,"summary.json"),pretty=TRUE,auto_unbox=TRUE)
    return(.save(s,dir))
  }
  pf <- file.path(dir,"pairs.tsv")
  utils::write.table(tg[,c("cell_type","tf","lr1","lr2")],pf,sep="\t",quote=FALSE,row.names=FALSE)
  .call(s,"spax-interaction",c(.interaction_args(s),"--out",dir,"--effects",pf),dir)
  e <- .read(file.path(dir,"effects_raw.csv"))
  key <- function(x) paste(x$cell_type,x$tf,x$lr1,x$lr2,sep="|")
  m <- tg[match(key(e),key(tg)),c("sample","condition","label","receptors","ligands","hypothesis","same_receptor","significant","in_layer3","g_mle","se_mle","q_lrt"),drop=FALSE]
  names(m)[names(m)=="significant"] <- "layer1_significant"
  e <- cbind(m[,1:2],e[,1:4],label=m$label,e[,-(1:4)],m[,-(1:3)]); rownames(e) <- NULL
  e$q_intensity <- stats::p.adjust(e$p_lrt_intensity,"BH")
  .csv(e,file.path(dir,"effects.csv"))
  jsonlite::write_json(list(sample=s$sample,condition=s$condition,q=q,n_pairs=nrow(e),
    n_layer1_significant=sum(e$layer1_significant),n_layer3_selected=sum(e$in_layer3),
    n_same_sign=sum(sign(e$g_graded)==sign(e$g_mle),na.rm=TRUE),n_graded_p05=sum(e$p_lrt_graded<0.05,na.rm=TRUE),
    n_intensity_significant=sum(e$q_intensity<q,na.rm=TRUE),
    per_cell="log_effect = g_graded * s1 * s2 in coactive cells (effect_cells.csv); 0 elsewhere",
    intensity_test="s1*s2 added to the indicator model with graded mains; BH over the pairs of this sample"),
    file.path(dir,"summary.json"),pretty=TRUE,auto_unbox=TRUE)
  .save(s,dir)
}

# DerSimonian-Laird random-effects mean, SE and I^2.
.random_effects <- function(g, se) {
  w <- 1/se^2; fe <- sum(w*g)/sum(w); k <- length(g)
  if(k<2) return(c(mean=fe,se=sqrt(1/sum(w)),I2=0))
  Q <- sum(w*(g-fe)^2); tau2 <- max(0,(Q-(k-1))/(sum(w)-sum(w^2)/sum(w))); wr <- 1/(se^2+tau2)
  c(mean=sum(wr*g)/sum(wr),se=sqrt(1/sum(wr)),I2=if(Q>0) max(0,(Q-(k-1))/Q) else 0)
}

spax_cohort <- function(states, out, min_samples=2, q=0.05) {
  .integer(min_samples,"min_samples"); .positive(q,"q")
  states <- lapply(states,function(x) if(is.character(x)) readRDS(if(dir.exists(x)) file.path(x,"state.rds") else x) else x)
  if(!all(vapply(states,function(x) !is.null(x$interaction),logical(1)))) stop("Supply spax_interaction states or their directories")
  samples <- vapply(states,`[[`,character(1),"sample"); conditions <- vapply(states,function(x) as.character(x$condition),character(1))
  if(anyDuplicated(samples)) stop("Sample names must be unique")
  if(anyNA(conditions)) stop("Every sample needs a condition (set spax_interaction(condition=...))")
  out <- .newdir(out)
  d <- do.call(rbind,lapply(states,function(x) {
    r <- .read(file.path(x$interaction,"interaction_results.csv"))
    if(!nrow(r)) return(NULL)
    r <- r[!r$is_duplicate & !r$unstable & is.finite(r$se_mle) & r$se_mle>0,c("sample","condition","cell_type","tf","receptors","ligands","label","g_mle","se_mle","significant"),drop=FALSE]
    r
  }))
  if(is.null(d) || !nrow(d)) stop("No stable tested hypotheses in the supplied samples")
  key <- paste(d$cell_type,d$tf,d$receptors,d$ligands,sep="|")
  conds <- sort(unique(conditions))
  rows <- lapply(split(seq_len(nrow(d)),key),function(ii) {
    g <- d[ii,,drop=FALSE]; re <- .random_effects(g$g_mle,g$se_mle)
    tab <- sort(table(g$label),decreasing=TRUE)
    rec <- data.frame(cell_type=g$cell_type[1],tf=g$tf[1],receptors=g$receptors[1],ligands=g$ligands[1],label=names(tab)[1],
                      n_samples=nrow(g),n_significant=sum(g$significant),all_g=re[["mean"]],all_se=re[["se"]],
                      all_p=2*stats::pnorm(-abs(re[["mean"]]/re[["se"]])),all_I2=re[["I2"]])
    means <- list()
    for(cd in conds) {
      h <- g[g$condition==cd,,drop=FALSE]
      if(nrow(h)) {
        r <- .random_effects(h$g_mle,h$se_mle)
        rec[[paste0(cd,"_n")]] <- nrow(h); rec[[paste0(cd,"_sig")]] <- sum(h$significant)
        rec[[paste0(cd,"_sig_pos")]] <- sum(h$significant & h$g_mle>0); rec[[paste0(cd,"_sig_neg")]] <- sum(h$significant & h$g_mle<0)
        rec[[paste0(cd,"_g")]] <- r[["mean"]]; rec[[paste0(cd,"_se")]] <- r[["se"]]; rec[[paste0(cd,"_I2")]] <- r[["I2"]]
        if(nrow(h)>=min_samples) means[[cd]] <- r
      } else {
        for(f in c("_n","_sig","_sig_pos","_sig_neg")) rec[[paste0(cd,f)]] <- 0L
        for(f in c("_g","_se","_I2")) rec[[paste0(cd,f)]] <- NA_real_
      }
    }
    rec$states_compared <- NA_character_; rec$Q_between <- NA_real_; rec$p_between <- NA_real_
    if(length(means)>=2) {
      mu <- vapply(means,`[[`,numeric(1),"mean"); w <- 1/vapply(means,`[[`,numeric(1),"se")^2
      Qb <- sum(w*(mu-sum(w*mu)/sum(w))^2)
      rec$states_compared <- paste(names(means),collapse=";"); rec$Q_between <- Qb
      rec$p_between <- stats::pchisq(Qb,length(means)-1,lower.tail=FALSE)
    }
    rec
  })
  L3 <- do.call(rbind,rows); rownames(L3) <- NULL
  replicated <- L3$n_samples>=min_samples
  L3$q_all <- NA_real_; L3$q_all[replicated] <- stats::p.adjust(L3$all_p[replicated],"BH")
  L3$q_between <- stats::p.adjust(L3$p_between,"BH")
  L3 <- L3[order(L3$all_p),,drop=FALSE]
  .csv(L3,file.path(out,"layer3.csv"))
  .csv(data.frame(sample=samples,condition=conditions,interaction=vapply(states,`[[`,character(1),"interaction")),file.path(out,"samples.csv"))
  jsonlite::write_json(list(n_samples=length(samples),conditions=as.list(table(conditions)),min_samples=min_samples,q=q,
    n_hypotheses=nrow(L3),n_tested_min_samples=sum(replicated),n_pooled_significant=sum(L3$q_all<q,na.rm=TRUE),
    n_significant_in_two_or_more=sum(L3$n_significant>=2),n_condition_comparisons=sum(is.finite(L3$p_between)),
    n_condition_differences=sum(L3$q_between<q,na.rm=TRUE),
    note="Samples are treated as independent units; random-effects (DerSimonian-Laird) pooling within condition."),
    file.path(out,"summary.json"),pretty=TRUE,auto_unbox=TRUE)
  L3
}
