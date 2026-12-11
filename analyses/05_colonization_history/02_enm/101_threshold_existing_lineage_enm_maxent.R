#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(raster)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[[1]] else "/home/ps2327/ycga_work/mimulus/ch4"

clade_file <- file.path(root, "enm", "occurrences_lineage_no_thin", "lineage_enm_parallel_clades_min7.txt")
model_root <- file.path(root, "enm", "sdm_modeling_lineages_no_thin_current_maxent", "by_clade")
combined_dir <- file.path(root, "enm", "sdm_modeling_lineages_no_thin_current_maxent", "combined")
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)

max_sens_spec_threshold <- function(values, labels) {
  if (is.list(values)) values <- unlist(values, use.names = FALSE)
  if (is.data.frame(values)) values <- values[, 1]
  values <- as.numeric(values)
  ok <- is.finite(values) & !is.na(labels)
  values <- values[ok]
  labels <- labels[ok]
  candidates <- sort(unique(values))
  if (length(candidates) == 0) stop("No finite prediction values available for thresholding", call. = FALSE)
  stats <- vapply(candidates, function(th) {
    pred <- values >= th
    sens <- sum(pred & labels == 1) / sum(labels == 1)
    spec <- sum(!pred & labels == 0) / sum(labels == 0)
    sens + spec
  }, numeric(1))
  candidates[which.max(stats)]
}

clades <- readLines(clade_file, warn = FALSE)
clades <- clades[nzchar(clades)]
all_qc <- data.frame()

for (clade in clades) {
  message("Thresholding ", clade)
  d <- file.path(model_root, clade)
  continuous_file <- file.path(d, paste0(clade, "_current_ensemble_tss_weighted_continuous.tif"))
  train_file <- file.path(d, paste0(clade, "_presence_background_training_points.csv"))
  if (!file.exists(continuous_file)) stop("Missing continuous raster: ", continuous_file, call. = FALSE)
  if (!file.exists(train_file)) stop("Missing training points: ", train_file, call. = FALSE)

  r <- raster(continuous_file)
  train <- read.csv(train_file, check.names = FALSE)
  vals_train <- extract(r, train[, c("Long", "Lat")])
  threshold <- max_sens_spec_threshold(vals_train, train$Occurrence)

  binary_file <- file.path(d, paste0(clade, "_current_ensemble_tss_weighted_binary_maxsensspec.tif"))
  presence_file <- file.path(d, paste0(clade, "_current_ensemble_tss_weighted_binary_maxsensspec_presence_only.tif"))

  binary <- calc(r, fun = function(x) {
    y <- rep(NA_real_, length(x))
    ok <- is.finite(x)
    y[ok] <- as.numeric(x[ok] >= threshold)
    y
  })
  writeRaster(binary, binary_file, datatype = "INT1U", overwrite = TRUE)

  presence_only <- calc(binary, fun = function(x) {
    y <- x
    y[!is.na(y) & y < 1] <- NA
    y
  })
  writeRaster(presence_only, presence_file, datatype = "INT1U", overwrite = TRUE)

  vals <- getValues(binary)
  qc <- data.frame(
    clade = clade,
    period = "current",
    threshold = threshold,
    n_cells_nonmissing = sum(!is.na(vals)),
    n_cells_predicted_present = sum(vals == 1, na.rm = TRUE),
    n_cells_predicted_absent = sum(vals == 0, na.rm = TRUE),
    binary_raster = binary_file,
    presence_only_raster = presence_file,
    stringsAsFactors = FALSE
  )
  write.table(qc, file.path(d, "manual_binary_maxsensspec_threshold_qc.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  all_qc <- rbind(all_qc, qc)

  file.copy(list.files(d, pattern = paste0("^", clade, "_"), full.names = TRUE),
            combined_dir, overwrite = TRUE)
}

write.table(all_qc, file.path(combined_dir, "manual_binary_maxsensspec_threshold_qc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
file.copy(file.path(model_root, clades[[1]], "sdm_methods_used.txt"), combined_dir, overwrite = TRUE)
file.copy(file.path(model_root, clades[[1]], "pseudo_absence_background_n10000_seed20260525.csv"),
          combined_dir, overwrite = TRUE)

message("Wrote thresholded rasters and combined outputs to ", combined_dir)
