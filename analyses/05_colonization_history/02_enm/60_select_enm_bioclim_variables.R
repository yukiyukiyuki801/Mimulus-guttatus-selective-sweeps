#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(terra)
  library(spThin)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[[1]] else "/home/ps2327/ycga_work/mimulus/ch4"

annotation_file <- file.path(
  root,
  "iqtree_plus_porch",
  "clade_annotation",
  "939_with_population_names_with_iqtree_porch_clades.csv"
)
climate_dir <- file.path(root, "enm", "climate", "worldclim_5m")
occ_dir <- file.path(root, "enm", "occurrences")
var_dir <- file.path(root, "enm", "variable_selection")
derived_dir <- file.path(climate_dir, "derived")
dir.create(occ_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(var_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)

thin_km <- as.numeric(Sys.getenv("ENM_THIN_KM", "10"))
cor_cutoff <- as.numeric(Sys.getenv("ENM_COR_CUTOFF", "0.7"))
seed <- as.integer(Sys.getenv("ENM_SEED", "20260525"))
set.seed(seed)

bio_names <- paste0("bio", 1:19)

# Preference order used only when two variables are strongly correlated.
# Extreme variables are deliberately early: BIO5/BIO6 for max/min temperature
# and BIO13/BIO14/BIO16/BIO17 for wet/dry precipitation extremes.
bio_priority <- c(
  "bio5", "bio6", "bio12", "bio13", "bio14", "bio16", "bio17",
  "bio1", "bio4", "bio7", "bio10", "bio11", "bio15",
  "bio2", "bio3", "bio8", "bio9", "bio18", "bio19"
)

stop_if_missing <- function(path, label) {
  if (!file.exists(path)) {
    stop(label, " not found: ", path, call. = FALSE)
  }
}

normalize_bio_names <- function(r) {
  nm <- tolower(names(r))
  parsed <- rep(NA_character_, length(nm))
  for (i in seq_along(nm)) {
    x <- nm[[i]]
    m <- regmatches(x, regexpr("bio[_-]?[0-9]{1,2}", x, perl = TRUE))
    if (length(m) == 1 && nchar(m) > 0) {
      parsed[[i]] <- paste0("bio", as.integer(gsub("[^0-9]", "", m)))
    } else if (grepl("^[0-9]{1,2}$", x)) {
      parsed[[i]] <- paste0("bio", as.integer(x))
    } else {
      # WorldClim BIL files often read as layer names like bio1, bio2, ...
      m2 <- regmatches(x, regexpr("[0-9]{1,2}$", x, perl = TRUE))
      if (length(m2) == 1 && nchar(m2) > 0) {
        parsed[[i]] <- paste0("bio", as.integer(m2))
      }
    }
  }
  if (anyNA(parsed) || !all(bio_names %in% parsed)) {
    stop("Could not identify all BIO1-19 layers in: ", paste(names(r), collapse = ", "), call. = FALSE)
  }
  names(r) <- parsed
  r[[bio_names]]
}

unzip_if_needed <- function(d) {
  zips <- list.files(d, pattern = "\\.zip$", full.names = TRUE, ignore.case = TRUE)
  for (z in zips) {
    marker <- file.path(d, paste0(basename(z), ".unzipped"))
    if (!file.exists(marker)) {
      message("Unzipping ", z)
      utils::unzip(z, exdir = d)
      file.create(marker)
    }
  }
}

load_bio_stack <- function(d) {
  if (!dir.exists(d)) stop("Climate directory not found: ", d, call. = FALSE)
  unzip_if_needed(d)
  files <- list.files(
    d,
    pattern = "\\.(tif|tiff|bil|asc)$",
    full.names = TRUE,
    recursive = TRUE,
    ignore.case = TRUE
  )
  if (length(files) == 0) stop("No raster files found under: ", d, call. = FALSE)
  r <- rast(files)
  normalize_bio_names(r)
}

align_to_template <- function(r, template, method = "bilinear") {
  r <- normalize_bio_names(r)
  if (!same.crs(r, template)) {
    r <- project(r, template, method = method)
  }
  if (!compareGeom(r, template, stopOnError = FALSE, crs = TRUE, ext = TRUE, rowcol = TRUE, res = TRUE)) {
    r <- resample(r, template, method = method)
  }
  r[[bio_names]]
}

average_gcm_stack <- function(period, template) {
  period_dir <- file.path(climate_dir, period)
  gcm_dirs <- file.path(period_dir, c("CCSM4", "MIROC-ESM", "MPI-ESM-P"))
  existing <- gcm_dirs[dir.exists(gcm_dirs)]
  if (length(existing) == 0) {
    # Allows pre-averaged stacks under enm/climate/worldclim_5m/mh or lgm.
    return(align_to_template(load_bio_stack(period_dir), template))
  }

  if (length(existing) < 3) {
    warning(period, ": found ", length(existing), " of 3 requested GCM directories: ",
            paste(basename(existing), collapse = ", "))
  }
  stacks <- lapply(existing, function(d) align_to_template(load_bio_stack(d), template))
  avg <- rast(lapply(seq_along(bio_names), function(i) {
    app(rast(lapply(stacks, function(s) s[[i]])), mean, na.rm = TRUE)
  }))
  names(avg) <- bio_names
  avg
}

write_stack_qc <- function(stacks, template, out_file) {
  qc <- do.call(rbind, lapply(names(stacks), function(nm) {
    r <- stacks[[nm]]
    data.frame(
      period = nm,
      n_layers = nlyr(r),
      resolution_x = res(r)[1],
      resolution_y = res(r)[2],
      nrow = nrow(r),
      ncol = ncol(r),
      xmin = ext(r)[1],
      xmax = ext(r)[2],
      ymin = ext(r)[3],
      ymax = ext(r)[4],
      crs_ok = same.crs(r, template),
      geometry_ok = compareGeom(r, template, stopOnError = FALSE, crs = TRUE, ext = TRUE, rowcol = TRUE, res = TRUE),
      stringsAsFactors = FALSE
    )
  }))
  write.table(qc, out_file, sep = "\t", row.names = FALSE, quote = FALSE)
}

make_occurrences <- function() {
  stop_if_missing(annotation_file, "clade annotation")
  ann <- read.csv(annotation_file, check.names = FALSE)
  needed <- c("SequenceNa", "PopID", "PopCode", "Long", "Lat", "final_classification", "iqtree_major_clade")
  missing <- setdiff(needed, names(ann))
  if (length(missing) > 0) stop("Annotation is missing columns: ", paste(missing, collapse = ", "), call. = FALSE)

  occ <- ann[ann$iqtree_major_clade %in% c("southern", "northern"), needed]
  occ$Long <- as.numeric(occ$Long)
  occ$Lat <- as.numeric(occ$Lat)
  occ <- occ[is.finite(occ$Long) & is.finite(occ$Lat), ]
  occ <- occ[!duplicated(occ[, c("iqtree_major_clade", "PopID", "PopCode", "Long", "Lat")]), ]
  names(occ)[names(occ) == "iqtree_major_clade"] <- "clade"
  occ$Occurrence <- 1L
  occ
}

thin_one_clade <- function(occ, clade) {
  x <- occ[occ$clade == clade, ]
  if (nrow(x) == 0) return(x)
  thin_input <- data.frame(
    SPEC = clade,
    LAT = x$Lat,
    LONG = x$Long
  )
  th <- thin(
    loc.data = thin_input,
    lat.col = "LAT",
    long.col = "LONG",
    spec.col = "SPEC",
    thin.par = thin_km,
    reps = 100,
    locs.thinned.list.return = TRUE,
    write.files = FALSE,
    write.log.file = FALSE,
    verbose = FALSE
  )
  best <- th[[which.max(vapply(th, nrow, integer(1)))]]
  lat_col <- names(best)[tolower(names(best)) %in% c("lat", "latitude")]
  lon_col <- names(best)[tolower(names(best)) %in% c("long", "lon", "longitude")]
  if (length(lat_col) != 1 || length(lon_col) != 1) {
    stop("Could not identify spThin longitude/latitude columns for ", clade,
         ": ", paste(names(best), collapse = ", "), call. = FALSE)
  }
  key <- paste(round(best[[lon_col]], 7), round(best[[lat_col]], 7))
  x[paste(round(x$Long, 7), round(x$Lat, 7)) %in% key, ]
}

select_uncorrelated <- function(cor_mat, cutoff, priority) {
  kept <- character()
  rejected <- data.frame(variable = character(), rejected_due_to = character(), abs_spearman = numeric())
  for (v in priority) {
    if (!v %in% colnames(cor_mat)) next
    if (length(kept) == 0) {
      kept <- c(kept, v)
      next
    }
    vals <- abs(cor_mat[v, kept])
    if (all(vals < cutoff, na.rm = TRUE)) {
      kept <- c(kept, v)
    } else {
      worst <- kept[which.max(vals)]
      rejected <- rbind(
        rejected,
        data.frame(variable = v, rejected_due_to = worst, abs_spearman = max(vals, na.rm = TRUE))
      )
    }
  }
  list(kept = kept, rejected = rejected)
}

approx_km <- function(lon1, lat1, lon2, lat2) {
  x <- (lon2 - lon1) * 111.32 * cos((lat1 + lat2) / 2 * pi / 180)
  y <- (lat2 - lat1) * 110.57
  sqrt(x^2 + y^2)
}

snap_occurrences_to_valid_cells <- function(occ, template, label, max_radius_deg = 2) {
  occ$Long_original <- occ$Long
  occ$Lat_original <- occ$Lat
  occ$coordinate_adjusted <- FALSE
  occ$adjustment_km <- 0

  mask <- template[[1]]
  pts <- vect(occ, geom = c("Long", "Lat"), crs = "EPSG:4326")
  vals <- terra::extract(mask, pts, ID = FALSE)[, 1]
  bad <- which(is.na(vals))

  adjustments <- data.frame()
  for (i in bad) {
    lon <- occ$Long[i]
    lat <- occ$Lat[i]
    best <- NULL
    for (radius in c(0.1, 0.25, 0.5, 1, max_radius_deg)) {
      r_crop <- crop(mask, ext(lon - radius, lon + radius, lat - radius, lat + radius))
      cells <- which(!is.na(values(r_crop, mat = FALSE)))
      if (length(cells) == 0) next
      xy <- xyFromCell(r_crop, cells)
      d <- approx_km(lon, lat, xy[, 1], xy[, 2])
      j <- which.min(d)
      best <- data.frame(Long = xy[j, 1], Lat = xy[j, 2], adjustment_km = d[j])
      break
    }
    if (is.null(best)) {
      stop("Could not find a non-NA climate cell within ", max_radius_deg,
           " degrees for occurrence row ", i, " at ", lon, ",", lat, call. = FALSE)
    }
    occ$Long[i] <- best$Long
    occ$Lat[i] <- best$Lat
    occ$coordinate_adjusted[i] <- TRUE
    occ$adjustment_km[i] <- best$adjustment_km
    adjustments <- rbind(
      adjustments,
      data.frame(
        label = label,
        row_index = i,
        clade = occ$clade[i],
        PopID = occ$PopID[i],
        PopCode = occ$PopCode[i],
        Long_original = lon,
        Lat_original = lat,
        Long_adjusted = best$Long,
        Lat_adjusted = best$Lat,
        adjustment_km = best$adjustment_km,
        stringsAsFactors = FALSE
      )
    )
  }

  if (nrow(adjustments) > 0) {
    write.table(adjustments, file.path(occ_dir, paste0("coordinate_snap_to_valid_climate_cell_", label, ".tsv")),
                sep = "\t", row.names = FALSE, quote = FALSE)
  }
  occ <- occ[!duplicated(occ[, c("clade", "PopID", "PopCode", "Long", "Lat")]), ]
  occ
}

occ_raw <- make_occurrences()
write.csv(occ_raw, file.path(occ_dir, "enm_occurrences_raw_unique_locations.csv"), row.names = FALSE)
occ_thinned <- do.call(rbind, lapply(c("southern", "northern"), function(z) thin_one_clade(occ_raw, z)))
write.csv(occ_thinned, file.path(occ_dir, sprintf("enm_occurrences_spthin_%skm.csv", thin_km)), row.names = FALSE)

current <- load_bio_stack(file.path(climate_dir, "current"))
all_pts <- vect(occ_raw, geom = c("Long", "Lat"), crs = "EPSG:4326")
e <- ext(all_pts)
e <- ext(e[1] - 3, e[2] + 3, e[3] - 3, e[4] + 3)
current <- crop(current, e)

occ_raw <- snap_occurrences_to_valid_cells(occ_raw, current, "raw_unique_locations")
occ_thinned <- snap_occurrences_to_valid_cells(occ_thinned, current, sprintf("spthin_%skm", thin_km))
write.csv(occ_raw, file.path(occ_dir, "enm_occurrences_raw_unique_locations_climate_snapped.csv"), row.names = FALSE)
write.csv(occ_thinned, file.path(occ_dir, sprintf("enm_occurrences_spthin_%skm_climate_snapped.csv", thin_km)), row.names = FALSE)
mh <- average_gcm_stack("mh", current)
lgm <- average_gcm_stack("lgm", current)
lig <- align_to_template(load_bio_stack(file.path(climate_dir, "lig")), current)
stacks <- list(current = current, mh_gcm_mean = mh, lgm_gcm_mean = lgm, lig = lig)
write_stack_qc(stacks, current, file.path(var_dir, "worldclim_5m_stack_qc.tsv"))
writeRaster(current, file.path(derived_dir, "current_bio1_19_5m.tif"), datatype = "FLT4S", overwrite = TRUE)
writeRaster(mh, file.path(derived_dir, "midholocene_CCSM4_MIROC-ESM_MPI-ESM-P_mean_bio1_19_5m.tif"), datatype = "FLT4S", overwrite = TRUE)
writeRaster(lgm, file.path(derived_dir, "lgm_CCSM4_MIROC-ESM_MPI-ESM-P_mean_bio1_19_5m.tif"), datatype = "FLT4S", overwrite = TRUE)
writeRaster(lig, file.path(derived_dir, "lig_resampled_to_current_5m_bio1_19.tif"), datatype = "FLT4S", overwrite = TRUE)

n_cells <- global(!is.na(current[[1]]), "sum", na.rm = TRUE)[1, 1]
sample_n <- min(100000, n_cells)
bg_vals <- spatSample(current, size = sample_n, method = "random", na.rm = TRUE, values = TRUE, as.df = TRUE)
bg_vals <- bg_vals[, bio_names, drop = FALSE]
cor_mat <- cor(bg_vals, method = "spearman", use = "pairwise.complete.obs")
write.table(round(cor_mat, 4), file.path(var_dir, "current_accessible_bio19_spearman_cor.tsv"),
            sep = "\t", row.names = TRUE, quote = FALSE)
write.table(round(abs(cor_mat), 4), file.path(var_dir, "current_accessible_bio19_abs_spearman_cor.tsv"),
            sep = "\t", row.names = TRUE, quote = FALSE)

sel <- select_uncorrelated(cor_mat, cor_cutoff, bio_priority)
selected <- data.frame(
  variable = sel$kept,
  priority_rank = match(sel$kept, bio_priority),
  rule = paste0("greedy priority; keep if abs(Spearman rho) < ", cor_cutoff, " vs previously kept variables")
)
write.table(selected, file.path(var_dir, sprintf("selected_bio_variables_spearman_lt%s.tsv", gsub("\\.", "p", cor_cutoff))),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(sel$rejected, file.path(var_dir, sprintf("rejected_bio_variables_spearman_ge%s.tsv", gsub("\\.", "p", cor_cutoff))),
            sep = "\t", row.names = FALSE, quote = FALSE)

extract_values <- function(occ, label) {
  pts <- vect(occ, geom = c("Long", "Lat"), crs = "EPSG:4326")
  vals <- terra::extract(current, pts, ID = FALSE)
  out <- cbind(occ, vals)
  write.csv(out, file.path(var_dir, paste0("current_bio19_extracted_", label, ".csv")), row.names = FALSE)
}
extract_values(occ_raw, "raw_unique_locations")
extract_values(occ_thinned, sprintf("spthin_%skm", thin_km))

summary_df <- data.frame(
  clade = c("southern", "northern"),
  raw_unique_locations = as.integer(table(occ_raw$clade)[c("southern", "northern")]),
  thinned_locations = as.integer(table(occ_thinned$clade)[c("southern", "northern")]),
  thin_km = thin_km,
  cor_cutoff = cor_cutoff,
  selected_variables = paste(sel$kept, collapse = ",")
)
write.table(summary_df, file.path(var_dir, "enm_variable_selection_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

message("Selected BIO variables: ", paste(sel$kept, collapse = ", "))
message("Wrote outputs to: ", var_dir)
