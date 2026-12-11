#!/usr/bin/env Rscript

local_lib <- Sys.getenv("ENM_R_LIB", "/home/ps2327/ycga_work/mimulus/ch4/enm/Rlib")
dir.create(local_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(local_lib, .libPaths()))

if (!requireNamespace("sdm", quietly = TRUE)) {
  install.packages("sdm", repos = "https://cloud.r-project.org", lib = local_lib)
}

suppressPackageStartupMessages({
  library(sdm)
  library(raster)
  library(sp)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[[1]] else "/home/ps2327/ycga_work/mimulus/ch4"

set.seed(as.integer(Sys.getenv("ENM_SEED", "20260525")))
bg_n <- as.integer(Sys.getenv("ENM_BACKGROUND_N", "10000"))
cv_folds <- as.integer(Sys.getenv("ENM_CV_FOLDS", "5"))
rep_n <- as.integer(Sys.getenv("ENM_REPLICATES", "10"))
replication_mode <- Sys.getenv("ENM_REPLICATION", "cv")

occ_file <- Sys.getenv(
  "ENM_OCC_FILE",
  file.path(root, "enm", "occurrences", "enm_occurrences_spthin_10km_climate_snapped.csv")
)
selected_file <- file.path(root, "enm", "variable_selection", "selected_bio_variables_spearman_lt0p7.tsv")
derived_dir <- file.path(root, "enm", "climate", "worldclim_5m", "derived")
out_dir <- Sys.getenv("ENM_MODEL_DIR", file.path(root, "enm", "sdm_modeling"))
plot_dir <- Sys.getenv("ENM_PLOT_DIR", file.path(root, "enm", "plots"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

period_files <- c(
  current = file.path(derived_dir, "current_bio1_19_5m.tif"),
  midholocene = file.path(derived_dir, "midholocene_CCSM4_MIROC-ESM_MPI-ESM-P_mean_bio1_19_5m.tif"),
  lgm = file.path(derived_dir, "lgm_CCSM4_MIROC-ESM_MPI-ESM-P_mean_bio1_19_5m.tif"),
  lig = file.path(derived_dir, "lig_resampled_to_current_5m_bio1_19.tif")
)
periods_requested <- Sys.getenv("ENM_PERIODS", "")
if (nzchar(periods_requested)) {
  periods_requested <- trimws(strsplit(periods_requested, ",", fixed = TRUE)[[1]])
  missing_periods <- setdiff(periods_requested, names(period_files))
  if (length(missing_periods) > 0) {
    stop("Unknown ENM_PERIODS: ", paste(missing_periods, collapse = ", "),
         ". Valid periods: ", paste(names(period_files), collapse = ", "), call. = FALSE)
  }
  period_files <- period_files[periods_requested]
}

stop_if_missing <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path, call. = FALSE)
}
invisible(lapply(c(occ_file, selected_file, period_files), stop_if_missing))

selected <- read.delim(selected_file, stringsAsFactors = FALSE)$variable
occ <- read.csv(occ_file, check.names = FALSE)
target_clades_env <- Sys.getenv("ENM_TARGET_CLADES", "")
if (nzchar(target_clades_env)) {
  target_clades <- trimws(strsplit(target_clades_env, ",", fixed = TRUE)[[1]])
} else {
  target_clades <- c("southern", "northern")
}
occ <- occ[occ$clade %in% target_clades, ]
target_clades <- target_clades[target_clades %in% unique(occ$clade)]
if (length(target_clades) == 0) stop("No requested target clades found in occurrence file", call. = FALSE)

load_selected_stack <- function(path) {
  s <- stack(path)
  nm <- tolower(names(s))
  parsed <- paste0("bio", as.integer(gsub("[^0-9]", "", nm)))
  if (any(is.na(parsed)) || !all(selected %in% parsed)) {
    stop("Could not identify selected BIO layers in ", path, ": ", paste(names(s), collapse = ","), call. = FALSE)
  }
  names(s) <- parsed
  s[[selected]]
}

stacks <- lapply(period_files, load_selected_stack)
current <- stacks$current

mask <- current[[1]]
all_presence_cells <- unique(na.omit(cellFromXY(mask, occ[, c("Long", "Lat")])))
mask[all_presence_cells] <- NA
bg <- sampleRandom(mask, size = bg_n, xy = TRUE, na.rm = TRUE, sp = FALSE)
background <- data.frame(
  SequenceNa = NA_character_,
  PopID = NA_character_,
  PopCode = "background",
  Long = bg[, "x"],
  Lat = bg[, "y"],
  clade = "background",
  Occurrence = 0L
)
write.csv(background, file.path(out_dir, sprintf("pseudo_absence_background_n%s_seed%s.csv", bg_n, Sys.getenv("ENM_SEED", "20260525"))), row.names = FALSE)

available_methods <- rownames(getmethodNames())
method_env <- Sys.getenv("ENM_METHODS", "")
if (nzchar(method_env)) {
  desired_methods <- trimws(strsplit(method_env, ",", fixed = TRUE)[[1]])
} else {
  desired_methods <- c("glm", "gam", "brt", "svm", "rf", "maxent", "maxNet")
}
methods <- desired_methods[desired_methods %in% available_methods]
missing_methods <- setdiff(desired_methods, available_methods)
if (length(missing_methods) > 0) {
  stop("Requested sdm methods are not available: ", paste(missing_methods, collapse = ", "),
       ". Available methods: ", paste(available_methods, collapse = ", "), call. = FALSE)
}
writeLines(methods, file.path(out_dir, "sdm_methods_used.txt"))

successful_ids <- function(model) {
  info <- as.data.frame(getModelInfo(model))
  if ("success" %in% names(info)) {
    ids <- info$modelID[isTRUE(info$success) | info$success %in% c(TRUE, "TRUE", "success", "Success")]
  } else if ("status" %in% names(info)) {
    ids <- info$modelID[grepl("success|TRUE", info$status, ignore.case = TRUE)]
  } else {
    ids <- info$modelID
  }
  ids[!is.na(ids)]
}

make_spdf <- function(df, crs_string) {
  spdf <- df[, c("Occurrence", "Long", "Lat")]
  coordinates(spdf) <- ~ Long + Lat
  proj4string(spdf) <- CRS(crs_string)
  spdf
}

preflight_methods <- function(methods, occ, background, current, target_clades) {
  message("Preflight testing requested sdm methods: ", paste(methods, collapse = ", "))
  preflight_dir <- file.path(out_dir, "method_preflight")
  dir.create(preflight_dir, recursive = TRUE, showWarnings = FALSE)
  pres <- occ[occ$clade %in% target_clades, ]
  pres <- pres[seq_len(min(60, nrow(pres))), ]
  bg_small <- background[seq_len(min(300, nrow(background))), ]
  test_df <- rbind(
    pres[, c("SequenceNa", "PopID", "PopCode", "Long", "Lat", "clade", "Occurrence")],
    bg_small[, c("SequenceNa", "PopID", "PopCode", "Long", "Lat", "clade", "Occurrence")]
  )
  spdf <- make_spdf(test_df, projection(current))
  d <- sdmData(Occurrence ~ ., train = spdf, predictors = current)
  results <- data.frame(method = methods, status = NA_character_, message = NA_character_)
  for (i in seq_along(methods)) {
    m <- methods[[i]]
    message("Preflight method: ", m)
    if (tolower(replication_mode) %in% c("none", "false", "no", "0")) {
      res <- try(sdm(Occurrence ~ ., data = d, methods = m), silent = TRUE)
    } else {
      res <- try(
        sdm(Occurrence ~ ., data = d, methods = m, replication = "cv", cv.folds = 2, n = 1),
        silent = TRUE
      )
    }
    if (inherits(res, "try-error")) {
      results$status[[i]] <- "failed"
      results$message[[i]] <- paste(as.character(res), collapse = " ")
    } else {
      info <- try(as.data.frame(getModelInfo(res)), silent = TRUE)
      eval <- try(as.data.frame(getEvaluation(res)), silent = TRUE)
      saveRDS(res, file.path(preflight_dir, paste0("preflight_", m, ".rds")))
      if (!inherits(info, "try-error")) {
        write.table(info, file.path(preflight_dir, paste0("preflight_", m, "_model_info.tsv")),
                    sep = "\t", row.names = FALSE, quote = FALSE)
      }
      if (!inherits(eval, "try-error")) {
        write.table(eval, file.path(preflight_dir, paste0("preflight_", m, "_evaluation.tsv")),
                    sep = "\t", row.names = FALSE, quote = FALSE)
      }
      results$status[[i]] <- "ok"
      results$message[[i]] <- "fit completed"
    }
  }
  write.table(results, file.path(out_dir, "sdm_method_preflight.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  failed <- results$method[results$status != "ok"]
  if (length(failed) > 0) {
    stop("Preflight failed for requested methods: ", paste(failed, collapse = ", "),
         ". See ", file.path(out_dir, "sdm_method_preflight.tsv"), call. = FALSE)
  }
  invisible(results)
}

plot_response_curves <- function(model, ids, clade) {
  pdf(file.path(plot_dir, paste0(clade, "_sdm_response_curves.pdf")), width = 11, height = 8.5)
  try(rcurve(model, id = ids), silent = TRUE)
  dev.off()
}

plot_variable_importance <- function(model, ids, clade) {
  vi <- try(getVarImp(model, id = ids, wtest = "test.dep"), silent = TRUE)
  if (!inherits(vi, "try-error")) {
    saveRDS(vi, file.path(out_dir, paste0(clade, "_variable_importance.rds")))
    pdf(file.path(plot_dir, paste0(clade, "_variable_importance_auc.pdf")), width = 7, height = 6)
    try(plot(vi, "auc", main = paste(clade, "variable importance")), silent = TRUE)
    dev.off()
  }
}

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

write_manual_binary <- function(continuous, train, clade, period, threshold) {
  binary_file <- file.path(out_dir, paste0(clade, "_", period, "_ensemble_tss_weighted_binary_maxsensspec.tif"))
  presence_file <- file.path(out_dir, paste0(clade, "_", period, "_ensemble_tss_weighted_binary_maxsensspec_presence_only.tif"))
  binary <- calc(continuous, fun = function(x) {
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
  data.frame(
    clade = clade,
    period = period,
    threshold = threshold,
    n_cells_nonmissing = sum(!is.na(vals)),
    n_cells_predicted_present = sum(vals == 1, na.rm = TRUE),
    n_cells_predicted_absent = sum(vals == 0, na.rm = TRUE),
    binary_raster = binary_file,
    presence_only_raster = presence_file,
    stringsAsFactors = FALSE
  )
}

predict_ensemble <- function(model, newdata, clade, period, train, threshold = NULL) {
  base <- file.path(out_dir, paste0(clade, "_", period))
  n_model_rows <- nrow(as.data.frame(getModelInfo(model)))
  if (n_model_rows == 1) {
    continuous <- predict(
      model,
      newdata = newdata,
      filename = paste0(base, "_ensemble_tss_weighted_continuous.tif"),
      overwrite = TRUE
    )
    sdm_opt2 <- NULL
  } else {
    continuous <- ensemble(
      model,
      newdata = newdata,
      filename = paste0(base, "_ensemble_tss_weighted_continuous.tif"),
      setting = list(method = "weighted", stat = "TSS"),
      overwrite = TRUE
    )
    sdm_opt2 <- try(
      ensemble(
        model,
        newdata = newdata,
        filename = paste0(base, "_ensemble_tss_weighted_binary_opt2.tif"),
        setting = list(method = "weighted", stat = "TSS", opt = 2),
        overwrite = TRUE
      ),
      silent = TRUE
    )
  }
  if (is.null(threshold)) {
    train_vals <- raster::extract(continuous, train[, c("Long", "Lat")])
    threshold <- max_sens_spec_threshold(train_vals, train$Occurrence)
  }
  qc <- write_manual_binary(continuous, train, clade, period, threshold)
  invisible(list(continuous = continuous, sdm_opt2 = sdm_opt2, threshold = threshold, qc = qc))
}

if (tolower(Sys.getenv("ENM_SKIP_PREFLIGHT", "false")) %in% c("1", "true", "yes")) {
  message("Skipping ENM method preflight because ENM_SKIP_PREFLIGHT is true")
} else {
  preflight_methods(methods, occ, background, current, target_clades)
}

threshold_qc <- data.frame()

for (clade in target_clades) {
  message("Running ENM for ", clade)
  pres <- occ[occ$clade == clade, ]
  train <- rbind(
    pres[, c("SequenceNa", "PopID", "PopCode", "Long", "Lat", "clade", "Occurrence")],
    background[, c("SequenceNa", "PopID", "PopCode", "Long", "Lat", "clade", "Occurrence")]
  )
  write.csv(train, file.path(out_dir, paste0(clade, "_presence_background_training_points.csv")), row.names = FALSE)

  spdf <- make_spdf(train, projection(current))
  d <- sdmData(Occurrence ~ ., train = spdf, predictors = current)
  saveRDS(d, file.path(out_dir, paste0(clade, "_sdmData.rds")))

  if (tolower(replication_mode) %in% c("none", "false", "no", "0")) {
    model <- sdm(
      Occurrence ~ .,
      data = d,
      methods = methods
    )
  } else {
    model <- sdm(
      Occurrence ~ .,
      data = d,
      methods = methods,
      replication = "cv",
      cv.folds = cv_folds,
      n = rep_n
    )
  }
  saveRDS(model, file.path(out_dir, paste0(clade, "_sdm_model.rds")))

  info <- as.data.frame(getModelInfo(model))
  write.table(info, file.path(out_dir, paste0(clade, "_model_info.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
  eval <- as.data.frame(getEvaluation(model))
  write.table(eval, file.path(out_dir, paste0(clade, "_model_evaluation.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)

  ids <- successful_ids(model)
  writeLines(as.character(ids), file.path(out_dir, paste0(clade, "_successful_model_ids.txt")))
  plot_response_curves(model, ids, clade)
  plot_variable_importance(model, ids, clade)

  current_threshold <- NULL
  for (period in names(stacks)) {
    message("Predicting ", clade, " to ", period)
    pred <- predict_ensemble(model, stacks[[period]], clade, period, train, current_threshold)
    if (is.null(current_threshold)) current_threshold <- pred$threshold
    threshold_qc <- rbind(threshold_qc, pred$qc)
  }
}

write.table(threshold_qc, file.path(out_dir, "manual_binary_maxsensspec_threshold_qc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sessionInfo_out <- capture.output(sessionInfo())
writeLines(sessionInfo_out, file.path(out_dir, "sdm_session_info.txt"))
message("Finished ENM sdm modeling outputs under: ", out_dir)
