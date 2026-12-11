#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(BioGeoBEARS); library(ape)})
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
models <- c("DEC","DECJ","DIVALIKE","DIVALIKEJ","BAYAREALIKE","BAYAREALIKEJ")
model <- args[1]; start <- as.integer(args[2]); stopifnot(model %in% models,start %in% 1:3)
base <- normalizePath(Sys.getenv("CH4_BASE_DIR","."),mustWork=TRUE)
out <- Sys.getenv("BIOGEO_RUN_DIR",file.path(base,"herodotools/biogeobears_23tips_AD_single_region_20261027"))
inp <- file.path(out,"inputs"); dir.create(inp,recursive=TRUE,showWarnings=FALSE)
max_range <- if(file.exists(file.path(inp,"max_range_size.txt"))) as.integer(readLines(file.path(inp,"max_range_size.txt"),n=1)) else 2L
stopifnot(max_range %in% c(1L,2L))
if(max_range==1L) source(file.path(base,"scripts/906_max1_cladogenesis_reference_kernel.R"))
src <- inp
trfn <- file.path(src,"tree.nwk")
geofn <- file.path(src,"geography.data")
stopifnot(file.exists(file.path(inp,"four_evoregions.txt")))
tipcheck <- read.delim(file.path(inp,"tip_ranges.tsv"),row.names=1,check.names=FALSE)
stopifnot(identical(names(tipcheck),c("A","B","C","D")),all(rowSums(tipcheck)==1L))
tr <- read.tree(trfn)
stopifnot(Ntip(tr)==22L,is.binary(tr),is.ultrametric(tr),all(tr$edge.length>0))
lines <- readLines(geofn); bits <- strsplit(trimws(lines[-1]),"[[:space:]]+")
stopifnot(all(vapply(bits,function(z) sum(strsplit(tail(z,1),"")[[1]]=="1")<=2L,logical(1))))
if(file.exists(file.path(inp,"coding_mode.txt"))) {
 stopifnot(all(vapply(bits,function(z) sum(strsplit(tail(z,1),"")[[1]]=="1")==1L,logical(1))))
}
dest <- file.path(out,"runs",model,paste0("start",start)); dir.create(dest,recursive=TRUE,showWarnings=FALSE)
set.seed(20261108L+max_range*100L+match(model,models)*10L+start)
run <- define_BioGeoBEARS_run()
run$trfn <- trfn; run$geogfn <- geofn; run$max_range_size <- max_range
run$min_branchlength <- 1e-6; run$include_null_range <- TRUE; run$on_NaN_error <- -1e50
run$speedup <- TRUE; run$use_optimx <- TRUE; run$num_cores_to_use <- 1L; run$force_sparse <- FALSE
run <- readfiles_BioGeoBEARS_run(run)
run$return_condlikes_table <- TRUE; run$calc_TTL_loglike_from_condlikes_table <- TRUE; run$calc_ancprobs <- TRUE
p <- run$BioGeoBEARS_model_object@params_table
if(grepl("DIVALIKE",model)) {
 p["s",c("type","init","est")] <- list("fixed",0,0)
 p["ysv","type"] <- "2-j"; p["ys","type"] <- "ysv*1/2"; p["y","type"] <- "ysv*1/2"; p["v","type"] <- "ysv*1/2"
 p["mx01v",c("type","init","est")] <- list("fixed",.5,.5)
}
if(grepl("BAYAREALIKE",model)) {
 p["s",c("type","init","est")] <- list("fixed",0,0); p["v",c("type","init","est")] <- list("fixed",0,0)
 p["ysv","type"] <- "1-j"; p["ys","type"] <- "ysv*1/1"; p["y","type"] <- "1-j"
 p["mx01y",c("type","init","est")] <- list("fixed",.9999,.9999)
}
if(grepl("J$",model)) {
 p["j",c("type","init","est")] <- list("free",c(.0001,.05,.2)[start],c(.0001,.05,.2)[start])
 p["j","min"] <- 0; p["j","max"] <- if(grepl("DIVALIKE",model)) 1.99999 else .99999
}
# Rates are per million years on the frozen posterior-median tree; retain package bounds.
p[c("d","e"),"init"] <- c(.01,.1,1)[start]
p[c("d","e"),"est"] <- c(.01,.1,1)[start]
run$BioGeoBEARS_model_object@params_table <- p
write.table(p,file.path(dest,"parameter_settings.tsv"),sep="\t",quote=FALSE,col.names=NA)
check_BioGeoBEARS_run(run)
t0 <- proc.time()[3]
res <- bears_optim_run(run)
stopifnot(is.finite(res$total_loglikelihood),res$total_loglikelihood > -1e40)
saveRDS(res,file.path(dest,"result.rds"))
pt <- res$outputs@params_table
free <- pt[pt$type=="free",,drop=FALSE]
tab <- data.frame(model=model,start=start,log_likelihood=res$total_loglikelihood,
 n_parameters=sum(pt$type=="free"),d=as.numeric(pt["d","est"]),e=as.numeric(pt["e","est"]),j=as.numeric(pt["j","est"]),
 n_tips=Ntip(tr),max_range_size=max_range,elapsed_seconds=proc.time()[3]-t0,
 at_lower_bound=any(free$est<=free$min+1e-7),at_upper_bound=any(free$est>=free$max-1e-7),
 optimizer_convcode=if(!is.null(res$optim_result$convcode)) res$optim_result$convcode[1] else NA_integer_,
 kkt1=if(!is.null(res$optim_result$kkt1)) res$optim_result$kkt1[1] else NA,
 kkt2=if(!is.null(res$optim_result$kkt2)) res$optim_result$kkt2[1] else NA)
write.table(tab,file.path(dest,"summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
capture.output(str(res$optim_result),file=file.path(dest,"optimizer_details.txt"))
capture.output(sessionInfo(),file=file.path(dest,"R_sessionInfo.txt"))
