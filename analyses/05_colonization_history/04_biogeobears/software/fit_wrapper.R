#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
out <- Sys.getenv("BIOGEO_RUN_DIR")
max_range <- as.integer(readLines(file.path(out, "inputs/max_range_size.txt"), n = 1))
dest <- file.path(out, "runs", args[1], paste0("start", args[2]))
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
tryCatch(source(file.path(dirname(out), "software/fit.R"), local = .GlobalEnv),
 error = function(e) {
   msg <- conditionMessage(e)
   # Only retain the known impossible likelihood of constrained max1/no-J
   # models as unsupported; all other exceptions remain execution failures.
   if (max_range == 1L && !grepl("J$", args[1]) &&
       grepl("STOP ERROR #5.*not a valid starting likelihood", msg)) {
     write.table(data.frame(model = args[1], start = as.integer(args[2]),
       max_range_size = 1L, status = "unsupported_state_space",
       reason = gsub("[\r\n\t]", " ", msg)), file.path(dest, "failure.tsv"),
       sep = "\t", quote = FALSE, row.names = FALSE)
   } else stop(e)
 })
