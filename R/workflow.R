.positive <- function(x,n) {if(length(x)!=1 || !is.numeric(x) || !is.finite(x) || x<=0) stop(n," must be a finite positive number")}
.nonnegative <- function(x,n) {if(length(x)!=1 || !is.numeric(x) || !is.finite(x) || x<0) stop(n," must be finite and nonnegative")}
.integer <- function(x,n,min=1) { .nonnegative(x,n); if(x<min || x!=floor(x)) stop(n," must be an integer >= ",min) }
.csv <- function(x,file) utils::write.csv(x,file,row.names=FALSE,na="")
.read <- function(file) utils::read.csv(file,check.names=FALSE,stringsAsFactors=FALSE)
.newdir <- function(path) {if(dir.exists(path)) stop("Refusing to overwrite stage: ",path); dir.create(path,recursive=TRUE); normalizePath(path)}
.stage <- function(state,stage,out) {state[[stage]] <- .newdir(out); state}
.shared <- function(s) c("--inputs",s$inputs,"--rust-all",s$core)
.physical <- function(s) c("--coord-unit-um",s$unit,"--radius-um",s$radius_um,"--decay-scale-um",s$decay_scale_um,if(s$self_neighbor) "--self-neighbor")
.call <- function(s,bin,args,out) {
  exe <- file.path(s$engine,bin); if(.Platform$OS.type=="windows") exe <- paste0(exe,".exe")  # Windows support is untested
  if(!file.exists(exe)) stop("Missing executable: ",exe,"; run spax_build()")
  log <- file.path(out,paste0(bin,".log")); writeLines(paste(bin,paste(shQuote(as.character(args)),collapse=" ")),paste0(log,".command"))
  # Thread count via the environment of the child process (system2(env=) is not portable to Windows).
  old <- Sys.getenv("RAYON_NUM_THREADS",unset=NA); Sys.setenv(RAYON_NUM_THREADS=s$threads)
  on.exit(if(is.na(old)) Sys.unsetenv("RAYON_NUM_THREADS") else Sys.setenv(RAYON_NUM_THREADS=old),add=TRUE)
  status <- system2(exe,shQuote(as.character(args)),stdout=log,stderr=log)
  if(status!=0L) stop(bin," failed (status ",status,"); inspect ",log)
}
.save <- function(s,dir) {saveRDS(s,file.path(dir,"state.rds")); s}

spax_build <- function(cache=file.path(tools::R_user_dir("SpaXTalk","cache"),"engine-0.4.0"), offline=TRUE) {
  if(!nzchar(Sys.which("cargo"))) stop("Install Rust/Cargo (conda install -c conda-forge rust, or https://rustup.rs) and put cargo on PATH")
  stopifnot(is.logical(offline), length(offline)==1, !is.na(offline))
  src <- system.file("rust",package="SpaXTalk")
  if(!nzchar(src)) stop("Embedded Rust source missing")
  dir.create(cache,recursive=TRUE,showWarnings=FALSE); cache <- normalizePath(cache)
  bins <- c("spax-ccc","spax-grn","spax-paths","spax-interaction")
  args <- c("build","--workspace","--release","--locked","--manifest-path",file.path(src,"Cargo.toml"),"--target-dir",cache,unlist(lapply(bins,function(x)c("--bin",x))))
  # Offline build from the bundled crate sources (inst/rust/vendor.tar.xz); offline=FALSE uses crates.io.
  vendor <- file.path(src,"vendor.tar.xz")
  if(offline) {
    if(!file.exists(vendor)) stop("Bundled crate sources missing; use offline=FALSE")
    vdir <- file.path(cache,"vendor")
    if(!dir.exists(vdir)) {
      tmp <- tempfile("vendor",tmpdir=cache); dir.create(tmp)
      if(utils::untar(vendor,exdir=tmp,tar="internal")!=0L || !dir.exists(file.path(tmp,"vendor"))) stop("Could not unpack ",vendor)
      if(!file.rename(file.path(tmp,"vendor"),vdir)) stop("Could not create ",vdir)
      unlink(tmp,recursive=TRUE)
    }
    vdir <- normalizePath(vdir,winslash="/")
    args <- c(args,"--offline","--config",'source.crates-io.replace-with="vendored-sources"',
              "--config",paste0('source.vendored-sources.directory="',vdir,'"'))
  }
  status <- system2(Sys.which("cargo"),shQuote(args))
  if(status!=0L) stop("Rust build failed")
  normalizePath(file.path(cache,"release"))
}

spax_ccc <- function(input, out, radius_um, decay_scale_um, engine,
                     self_neighbor=FALSE, exp_thres=0.01, threads=20) {
  stopifnot(inherits(input,"spax_input"),is.logical(self_neighbor),length(self_neighbor)==1,!is.na(self_neighbor))
  .positive(radius_um,"radius_um"); .positive(decay_scale_um,"decay_scale_um"); .integer(threads,"threads")
  if(!is.finite(exp_thres) || length(exp_thres)!=1 || exp_thres<0 || exp_thres>1) stop("exp_thres must lie in [0,1]")
  s <- input; s$core <- .newdir(out); s$root <- dirname(s$core); s$engine <- normalizePath(engine,mustWork=TRUE)
  s$radius_um <- radius_um; s$decay_scale_um <- decay_scale_um; s$self_neighbor <- self_neighbor; s$exp_thres <- exp_thres; s$threads <- threads
  .call(s,"spax-ccc",c("--inputs",s$inputs,"--out",s$core,.physical(s),"--threads",threads,"--exp-thres",exp_thres),s$core)
  .save(s,s$core)
}

spax_grn <- function(ccc, tf_list=file.path(ccc$inputs,"TF_names.txt"), ppr_top=10, lambda=1) {
  .integer(ppr_top,"ppr_top"); .nonnegative(lambda,"lambda"); s <- ccc
  if(file.exists(file.path(s$core,"grn_names_edge.txt"))) stop("GRN outputs already exist")
  if(is.character(tf_list) && length(tf_list)==1 && file.exists(tf_list)) tf_list <- readLines(tf_list,warn=FALSE)
  tf_list <- sort(unique(trimws(tf_list))); tf_list <- tf_list[nzchar(tf_list)]
  if(!length(tf_list) || anyNA(tf_list) || any(grepl("[\r\n=]",tf_list))) stop("Nonempty TF gene list required")
  # Restrict RTDB To before any target fitting. Keep all receptor expression rows.
  genes <- readLines(file.path(s$inputs,"genes.txt")); rt <- utils::read.delim(file.path(s$inputs,"RTDB.tsv"))
  if(!any(rt$To %in% intersect(genes,tf_list))) stop("No requested TF is present in expression and RTDB")
  tf_file <- file.path(s$core,"TF_targets.txt"); writeLines(tf_list,tf_file)
  .call(s,"spax-grn",c("--inputs",s$inputs,"--out",s$core,.physical(s),"--threads",s$threads,"--exp-thres",s$exp_thres,"--ppr-top",ppr_top,"--lambda",lambda,"--tf-list",tf_file),s$core)
  s$ppr_top <- ppr_top; s$grn_lambda <- lambda; .save(s,s$core)
}

spax_paths <- function(grn, out=file.path(grn$root,"paths"), beta_thres=0.005, ccc_thres=1e-4, cellwise=FALSE) {
  .nonnegative(beta_thres,"beta_thres"); .nonnegative(ccc_thres,"ccc_thres")
  s <- .stage(grn,"paths",out)
  .call(s,"spax-paths",c(.shared(s),"--out",s$paths,"--beta-thres",beta_thres,"--ccc-thres",ccc_thres,if(cellwise)"--cellwise"),s$paths)
  .save(s,s$paths)
}

# Preserve all maximum-PPR KEGG assignments, including ties; no hand-made categories.
.annotate <- function(d,s) {
  rt <- utils::read.delim(file.path(s$inputs,"RTDB.tsv"),stringsAsFactors=FALSE,check.names=FALSE)
  lr <- utils::read.delim(file.path(s$inputs,"LRDB.tsv"),stringsAsFactors=FALSE)
  lrkey <- paste(lr$From,lr$To,sep="=")
  lrmap <- vapply(split(lr$Pathway,lrkey),function(z)paste(sort(unique(z)),collapse=" | "),character(1))
  rkey <- paste(rt$From,rt$To,sep="\034")
  assignments <- vapply(split(seq_len(nrow(rt)),rkey),function(ii) {
    a <- rt[ii,,drop=FALSE]; a <- a[is.finite(a$PPR),,drop=FALSE]
    if(!nrow(a)) return("[]")
    a <- unique(a[a$PPR==max(a$PPR),c("Pathway","Category","Subcategory"),drop=FALSE])
    as.character(jsonlite::toJSON(a,auto_unbox=TRUE))
  },character(1))
  for(j in 1:2) {
    channel <- d[[paste0("lr",j)]]; receptor <- sub("^[^=]*=","",channel)
    d[[paste0("pathway",j)]] <- unname(lrmap[channel])
    ann <- unname(assignments[paste(receptor,d$tf,sep="\034")]); ann[is.na(ann)] <- "[]"
    d[[paste0("kegg_assignments",j)]] <- ann
  }
  d
}

spax_read_matrix <- function(state, what=c("ccc","beta","alpha")) {
  what <- match.arg(what); cells <- readLines(file.path(state$inputs,"cells.txt"))
  if(what=="ccc") {file <- file.path(state$core,"ccc_values.f64"); rows <- cells; cols <- readLines(file.path(state$core,"ccc_names_lr.txt"))}
  else {file <- file.path(state$core,paste0("grn_",what,"_values.f64")); rows <- readLines(file.path(state$core,"grn_names_edge.txt")); cols <- cells}
  con <- file(file,"rb"); on.exit(close(con)); n <- length(rows)*length(cols)
  if(file.info(file)$size!=n*8) stop("Binary dimensions do not match names")
  matrix(readBin(con,"double",n=n,size=8,endian="little"),nrow=length(rows),ncol=length(cols),byrow=TRUE,dimnames=list(rows,cols))
}
