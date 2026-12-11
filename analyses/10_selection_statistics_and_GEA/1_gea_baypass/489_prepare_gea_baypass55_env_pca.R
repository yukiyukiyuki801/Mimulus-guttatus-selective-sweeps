#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(terra)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[[1]] else "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"

metadata_file <- file.path(
  root,
  "population_diversity_662_corrected_4fold",
  "merged50km_cladeaware_max20_min4.sample_metadata.tsv"
)
climate_dir <- file.path(root, "enm", "climate", "worldclim_5m", "current")
out_dir <- file.path(root, "gea_baypass_55pop_genomewide_filtered_snps", "env_pca")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

bio_names <- paste0("bio", 1:19)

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

stop_if_missing(metadata_file, "sample metadata")
if (!dir.exists(climate_dir)) {
  stop("climate directory not found: ", climate_dir, call. = FALSE)
}

meta <- read.delim(metadata_file, check.names = FALSE, stringsAsFactors = FALSE)
needed <- c("sample", "population", "latitude", "longitude", "PopCode", "iqtree_three_clade")
missing <- setdiff(needed, names(meta))
if (length(missing) > 0) {
  stop("metadata is missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
}
meta$latitude <- as.numeric(meta$latitude)
meta$longitude <- as.numeric(meta$longitude)
meta <- meta[is.finite(meta$latitude) & is.finite(meta$longitude), ]
if (nrow(meta) == 0) {
  stop("no samples with finite coordinates", call. = FALSE)
}

bio_files <- file.path(climate_dir, paste0(bio_names, ".bil"))
missing_bio <- bio_files[!file.exists(bio_files)]
if (length(missing_bio) > 0) {
  stop("missing BIO raster files: ", paste(missing_bio, collapse = ", "), call. = FALSE)
}
bio <- normalize_bio_names(rast(bio_files))

coords <- meta[, c("longitude", "latitude")]
bio_values <- terra::extract(bio, coords, ID = FALSE)
names(bio_values) <- bio_names

sample_env <- cbind(meta, bio_values)
complete <- complete.cases(sample_env[, bio_names])
if (!all(complete)) {
  warning(sum(!complete), " samples had missing climate values and were dropped before PCA")
}
sample_env <- sample_env[complete, ]

pca <- prcomp(sample_env[, bio_names], center = TRUE, scale. = TRUE)
var_explained <- (pca$sdev ^ 2) / sum(pca$sdev ^ 2)
pca_variance <- data.frame(
  pc = paste0("PC", seq_along(var_explained)),
  variance_explained = var_explained,
  cumulative_variance = cumsum(var_explained)
)
n_pc_80 <- which(pca_variance$cumulative_variance >= 0.80)[1]
n_pc <- max(3, n_pc_80)

scores <- as.data.frame(pca$x[, seq_len(n_pc), drop = FALSE])
names(scores) <- paste0("PC", seq_len(n_pc))
sample_scores <- cbind(sample_env[, needed], sample_env[, bio_names], scores)

pop_order <- sort(unique(sample_scores$population))
pop_scores <- aggregate(
  sample_scores[, paste0("PC", seq_len(n_pc)), drop = FALSE],
  by = list(population = sample_scores$population),
  FUN = mean
)
pop_scores <- pop_scores[match(pop_order, pop_scores$population), ]

pop_meta <- aggregate(
  sample_scores[, c("latitude", "longitude")],
  by = list(population = sample_scores$population),
  FUN = mean
)
pop_meta$n_samples <- as.integer(table(sample_scores$population)[pop_meta$population])
pop_meta$PopCodes <- vapply(
  split(sample_scores$PopCode, sample_scores$population),
  function(x) paste(sort(unique(x)), collapse = ";"),
  character(1)
)[pop_meta$population]
pop_meta$iqtree_three_clade <- vapply(
  split(sample_scores$iqtree_three_clade, sample_scores$population),
  function(x) paste(sort(unique(x)), collapse = ";"),
  character(1)
)[pop_meta$population]
pop_meta <- pop_meta[match(pop_order, pop_meta$population), ]

baypass_env <- t(as.matrix(pop_scores[, paste0("PC", seq_len(n_pc)), drop = FALSE]))
colnames(baypass_env) <- pop_scores$population
rownames(baypass_env) <- paste0("PC", seq_len(n_pc))

write.table(
  sample_scores,
  file.path(out_dir, "gea55_individual_bio19_pc_scores.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
write.table(
  pop_scores,
  file.path(out_dir, "gea55_population_mean_pc_scores.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
write.table(
  pop_meta,
  file.path(out_dir, "gea55_population_metadata.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
write.table(
  data.frame(population = pop_order),
  file.path(out_dir, "gea55_population_order.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
write.table(
  pca_variance,
  file.path(out_dir, "gea55_bio19_pca_variance.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
write.table(
  baypass_env,
  file.path(out_dir, "gea55_baypass_env_pca.txt"),
  sep = " ",
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE
)
writeLines(
  c(
    paste0("n_samples_with_climate\t", nrow(sample_scores)),
    paste0("n_populations\t", length(pop_order)),
    paste0("n_pcs_for_baypass\t", n_pc),
    paste0("pc80_threshold_axis\t", n_pc_80),
    paste0("pc", n_pc, "_cumulative_variance\t", signif(pca_variance$cumulative_variance[n_pc], 6))
  ),
  file.path(out_dir, "gea55_env_pca_summary.tsv")
)

message("Wrote GEA PCA environment files to: ", out_dir)
message("Using ", n_pc, " PCs; cumulative variance = ", signif(pca_variance$cumulative_variance[n_pc], 4))
