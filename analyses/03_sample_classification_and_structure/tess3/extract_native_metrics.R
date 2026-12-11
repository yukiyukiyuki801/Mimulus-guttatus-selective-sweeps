#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(args[1])
.libPaths(c(file.path(root,'software/R_library'),.libPaths()))
suppressPackageStartupMessages(library(tess3r))
metrics <- do.call(rbind,lapply(1:10,function(i) {
  fit <- readRDS(file.path(root,'runs',sprintf('fit_%04d',i),'selected_native_fit.rds'))
  data.frame(case_id=i,rmse=fit$rmse,crossentropy=fit$crossentropy)
}))
stopifnot(nrow(metrics)==10,all(is.finite(as.matrix(metrics))))
options(digits=17)
write.table(metrics,file.path(root,'results/native_metrics_full_precision.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
