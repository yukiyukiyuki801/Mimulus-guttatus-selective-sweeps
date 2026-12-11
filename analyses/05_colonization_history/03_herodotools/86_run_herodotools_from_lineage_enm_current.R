#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(terra)
  library(ape)
  library(Herodotools)
  library(PCPS)
  library(ggplot2)
  library(ggrepel)
})

args <- commandArgs(trailingOnly = TRUE)
base_dir <- if (length(args) >= 1) args[[1]] else "/home/ps2327/ycga_work/mimulus/ch4"

enm_dir <- Sys.getenv("LINEAGE_ENM_MODEL_DIR", file.path(base_dir, "enm", "sdm_modeling_lineages_no_thin_current"))
counts_file <- file.path(base_dir, "enm", "occurrences_lineage_no_thin", "lineage_enm_sample_counts.tsv")
tree_file <- file.path(base_dir, "herodotools", "lineage_tree_23tip_grafen_topology_lengths.tre")
target_res_env <- Sys.getenv("LINEAGE_ENM_HERODOTOOLS_RES", "native")
forced_k_env <- Sys.getenv("HERODOTOOLS_FORCE_K", "")
max_k <- as.integer(Sys.getenv("HERODOTOOLS_MAX_K", "12"))
seed <- as.integer(Sys.getenv("HERODOTOOLS_SEED", "20260604"))

counts <- read.delim(counts_file, check.names = FALSE, stringsAsFactors = FALSE)
clades <- counts$clade[counts$include_enm %in% c(TRUE, "TRUE", "true", 1)]
exclude_clades_env <- Sys.getenv("LINEAGE_ENM_EXCLUDE_CLADES", "")
exclude_clades <- if (nzchar(exclude_clades_env)) {
  trimws(strsplit(exclude_clades_env, ",", fixed = TRUE)[[1]])
} else {
  character()
}
if (length(exclude_clades) > 0) {
  clades <- setdiff(clades, exclude_clades)
}
files <- file.path(enm_dir, paste0(clades, "_current_ensemble_tss_weighted_binary_maxsensspec_presence_only.tif"))
missing <- files[!file.exists(files)]
if (length(missing) > 0) stop("Missing lineage ENM presence-only rasters:\n", paste(missing, collapse = "\n"), call. = FALSE)

r <- rast(files)
names(r) <- clades
native_res <- terra::res(r)[1]
if (tolower(target_res_env) %in% c("native", "raster", "original")) {
  target_res <- native_res
  res_tag <- "native"
} else {
  target_res <- as.numeric(target_res_env)
  if (!is.finite(target_res) || target_res <= 0) stop("Invalid LINEAGE_ENM_HERODOTOOLS_RES: ", target_res_env)
  res_tag <- paste0("grid", gsub("\\.", "d", format(target_res, trim = TRUE, scientific = FALSE)))
}
out_dir <- Sys.getenv(
  "LINEAGE_ENM_HERODOTOOLS_OUT_DIR",
  file.path(base_dir, "herodotools", paste0("lineage_enm_current_maxent_min7_no_thin_", res_tag))
)
plot_dir <- file.path(out_dir, "plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
file_prefix <- paste0("lineage_enm_current_maxent_min7_no_thin_", res_tag)

agg_factor <- round(target_res / native_res)
if (agg_factor < 1) stop("Target resolution is finer than native ENM resolution", call. = FALSE)
if (abs(native_res * agg_factor - target_res) > 1e-6) {
  stop("Target resolution must be an integer multiple of native resolution. native=", native_res,
       " target=", target_res, call. = FALSE)
}

r0 <- subst(r, NA, 0)
if (agg_factor > 1) {
  r0 <- aggregate(r0, fact = agg_factor, fun = "max", na.rm = TRUE)
}
rbin <- ifel(r0 >= 1, 1, NA)
names(rbin) <- clades
writeRaster(rbin, file.path(out_dir, paste0(file_prefix, "_presence_stack.tif")),
            datatype = "INT1U", overwrite = TRUE)

vals <- as.data.frame(values(rbin))
present_rows <- which(rowSums(!is.na(vals)) > 0)
comm <- vals[present_rows, , drop = FALSE]
comm[is.na(comm)] <- 0L
comm[] <- lapply(comm, as.integer)
xy <- xyFromCell(rbin, present_rows)
grid_cell <- sprintf("cell_%+.4f_%+.4f", xy[, 1], xy[, 2])
grid_cell <- gsub("\\+", "p", grid_cell)
grid_cell <- gsub("-", "m", grid_cell)
grid_cell <- gsub("\\.", "d", grid_cell)
rownames(comm) <- grid_cell

cell_meta <- data.frame(
  grid_cell = grid_cell,
  Long = xy[, 1],
  Lat = xy[, 2],
  n_lineages = rowSums(comm),
  lineages = apply(comm, 1, function(z) paste(names(z)[z == 1], collapse = ";")),
  stringsAsFactors = FALSE
)

write.table(comm, file.path(out_dir, paste0(file_prefix, "_cell_by_lineage_presence_absence.tsv")),
            sep = "\t", quote = FALSE, col.names = NA)
write.table(cell_meta, file.path(out_dir, paste0(file_prefix, "_cell_coordinates_and_counts.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

tree <- read.tree(tree_file)
tree <- drop.tip(tree, setdiff(tree$tip.label, colnames(comm)))
if (!is.binary(tree)) tree <- multi2di(tree, random = FALSE)
if (!is.ultrametric(tree)) stop("Herodotools calc_evoregions requires an ultrametric tree")
tree$node.label <- paste0("N", (length(tree$tip.label) + 1):(length(tree$tip.label) + tree$Nnode))
write.tree(tree, file.path(out_dir, paste0(file_prefix, "_18tip_tree_Nlabels.tre")))

match <- picante::match.phylo.comm(tree, comm)
tree <- match$phy
comm <- as.data.frame(match$comm, check.names = FALSE)
comm <- comm[, tree$tip.label, drop = FALSE]
cell_meta <- cell_meta[match(rownames(comm), cell_meta$grid_cell), , drop = FALSE]

pc <- PCPS::pcps(comm, phylodist = cophenetic(tree), method = "bray")
retained_axes <- max(which(pc$values[, 2] >= 0.05))
pcps_clustering <- pc$vectors[, seq_len(retained_axes), drop = FALSE]
n_distinct_pcps_profiles <- nrow(unique(as.data.frame(pcps_clustering)))
k_candidates <- seq_len(min(max_k, nrow(comm) - 1, n_distinct_pcps_profiles))
if (length(k_candidates) < 2) stop("Too few ENM grid cells for clustering", call. = FALSE)
set.seed(seed)
k_withinss <- vapply(k_candidates, function(k) {
  if (k == 1) return(sum(scale(pcps_clustering, scale = FALSE)^2))
  kmeans(pcps_clustering, centers = k, iter.max = 1000000, nstart = 50)$tot.withinss
}, numeric(1))
if (nzchar(forced_k_env)) {
  forced_k <- as.integer(forced_k_env)
  k_use <- min(forced_k, max(k_candidates))
  k_selection_method <- "forced"
} else if (length(k_candidates) <= 2) {
  k_use <- max(k_candidates)
  k_selection_method <- "max_available_small_candidate_set"
} else {
  x <- (k_candidates - min(k_candidates)) / diff(range(k_candidates))
  y_range <- diff(range(k_withinss))
  y <- if (y_range == 0) rep(0, length(k_withinss)) else (k_withinss - min(k_withinss)) / y_range
  line_y <- 1 - x
  elbow_distance <- line_y - y
  k_use <- k_candidates[which.max(elbow_distance)]
  k_selection_method <- "elbow_max_distance_to_line"
}
if (k_use < 2) stop("Too few ENM grid cells for clustering", call. = FALSE)
k_diag <- data.frame(
  k = k_candidates,
  total_withinss = k_withinss,
  delta_from_previous = c(NA, diff(k_withinss)),
  elbow_distance = if (length(k_candidates) > 2) {
    x <- (k_candidates - min(k_candidates)) / diff(range(k_candidates))
    y_range <- diff(range(k_withinss))
    y <- if (y_range == 0) rep(0, length(k_withinss)) else (k_withinss - min(k_withinss)) / y_range
    1 - x - y
  } else {
    NA_real_
  },
  selected_in_saved_run = k_candidates == k_use
)
write.table(k_diag, file.path(out_dir, paste0(file_prefix, "_evoregion_k_diagnostic.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

set.seed(seed)
km <- kmeans(pcps_clustering, centers = k_use, iter.max = 1000000, nstart = 100)
regions <- list(
  PCPS = list(vectors = pc$vectors, prop_explainded = pc$values[, 2], tresh_dist = 0.05),
  cluster_evoregions = km$cluster
)
class(regions) <- "evoregion"
saveRDS(regions, file.path(out_dir, paste0(file_prefix, "_calc_evoregions_result.rds")))

evoregion_num <- as.integer(regions$cluster_evoregions)
levels_num <- sort(unique(evoregion_num))
evoregion_map <- setNames(LETTERS[seq_along(levels_num)], levels_num)
cell_evoregion <- cbind(
  cell_meta,
  evoregion_num = evoregion_num,
  evoregion = unname(evoregion_map[as.character(evoregion_num)])
)
write.table(cell_evoregion, file.path(out_dir, paste0(file_prefix, "_cell_evoregion_assignments.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

qc <- data.frame(
  metric = c("source", "native_enm_resolution_degrees", "analysis_resolution_degrees",
             "n_lineages", "n_grid_cells", "forced_k", "k_selection_method", "k_used",
             "retained_pcps_axes", "n_distinct_pcps_profiles", "seed"),
  value = c(enm_dir, native_res, target_res, ncol(comm), nrow(comm),
            ifelse(nzchar(forced_k_env), forced_k_env, NA), k_selection_method,
            k_use, retained_axes, n_distinct_pcps_profiles, seed)
)
write.table(qc, file.path(out_dir, paste0(file_prefix, "_herodotools_qc.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
evoregion_counts <- as.data.frame(table(cell_evoregion$evoregion), stringsAsFactors = FALSE)
colnames(evoregion_counts) <- c("evoregion", "n_grid_cells")
write.table(evoregion_counts, file.path(out_dir, paste0(file_prefix, "_evoregion_cell_counts.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

coords <- cell_meta[, c("Long", "Lat")]
colnames(coords) <- c("x", "y")
sbears <- calc_sbears(x = comm, phy = tree, coords = coords, method = "single_site",
                      compute.node.by.sites = TRUE, make.node.label = FALSE)
saveRDS(sbears, file.path(out_dir, paste0(file_prefix, "_calc_sbears_single_site_result.rds")))
write.table(sbears$reconstruction, file.path(out_dir, paste0(file_prefix, "_sbears_node_by_cell_reconstruction.tsv")),
            sep = "\t", quote = FALSE, col.names = NA)

node_region_scores <- sapply(sort(unique(cell_evoregion$evoregion)), function(region) {
  cells <- cell_evoregion$grid_cell[cell_evoregion$evoregion == region]
  if (length(cells) == 1) sbears$reconstruction[, cells] else rowMeans(sbears$reconstruction[, cells, drop = FALSE], na.rm = TRUE)
})
node_region_scores <- as.matrix(node_region_scores)
node_region <- colnames(node_region_scores)[max.col(node_region_scores, ties.method = "first")]
ancestral_area_sbears <- data.frame(state = node_region, row.names = rownames(node_region_scores))
write.table(data.frame(node = rownames(ancestral_area_sbears), ancestral_area_sbears),
            file.path(out_dir, paste0(file_prefix, "_sbears_node_evoregion_max_score.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(node_region_scores, file.path(out_dir, paste0(file_prefix, "_sbears_node_evoregion_scores.tsv")),
            sep = "\t", quote = FALSE, col.names = NA)

biogeo <- data.frame(evoregion = cell_evoregion$evoregion, row.names = cell_evoregion$grid_cell)
insitu <- calc_insitu_diversification(W = comm, tree = tree, ancestral.area = ancestral_area_sbears,
                                      biogeo = biogeo, type = "equal.splits")
disp <- calc_dispersal_from(W = as.matrix(comm), tree = tree, ancestral.area = ancestral_area_sbears,
                            biogeo = biogeo)
age <- calc_age_arrival(W = as.matrix(comm), tree = tree, ancestral.area = ancestral_area_sbears,
                        biogeo = biogeo, age.no.ancestor = "recent")
saveRDS(insitu, file.path(out_dir, paste0(file_prefix, "_calc_insitu_diversification_equal_splits.rds")))
saveRDS(disp, file.path(out_dir, paste0(file_prefix, "_calc_dispersal_from_result.rds")))
saveRDS(age, file.path(out_dir, paste0(file_prefix, "_calc_age_arrival_relative_grafen_depth_only.rds")))

metric_df <- merge(cell_evoregion, data.frame(
  grid_cell = names(insitu$insitu_comm_mean),
  insitu_comm_mean_equal_splits = insitu$insitu_comm_mean,
  prop_comm_mean_equal_splits = insitu$prop_comm_mean
), by = "grid_cell", all.x = TRUE, sort = FALSE)
metric_df <- merge(metric_df, data.frame(
  grid_cell = rownames(age$mean_age_per_assemblage),
  mean_relative_grafen_depth = age$mean_age_per_assemblage[, 1]
), by = "grid_cell", all.x = TRUE, sort = FALSE)
write.table(metric_df, file.path(out_dir, paste0(file_prefix, "_cell_metrics.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(disp, file.path(out_dir, paste0(file_prefix, "_dispersal_from_by_source_evoregion.tsv")),
            sep = "\t", quote = FALSE, col.names = NA)

world <- map_data("world")
xlim <- range(metric_df$Long, na.rm = TRUE) + c(-4, 4)
ylim <- range(metric_df$Lat, na.rm = TRUE) + c(-4, 4)
raster_base <- function(title) {
  ggplot() +
    geom_polygon(data = world, aes(x = long, y = lat, group = group),
                 fill = "grey92", color = "grey76", linewidth = 0.12) +
    coord_quickmap(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(title = title, x = "Longitude", y = "Latitude") +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5))
}
pal <- setNames(hcl.colors(length(unique(metric_df$evoregion)), palette = "Dark 3"),
                sort(unique(metric_df$evoregion)))
p_evoregion <- raster_base("Lineage ENM full-grid evoregions") +
  geom_tile(data = metric_df, aes(x = Long, y = Lat, fill = evoregion),
            width = target_res, height = target_res, alpha = 0.9) +
  geom_polygon(data = world, aes(x = long, y = lat, group = group),
               fill = NA, color = "grey35", linewidth = 0.15) +
  scale_fill_manual(values = pal, name = "Evoregion")
ggsave(file.path(plot_dir, paste0(file_prefix, "_raster_evoregions.pdf")), p_evoregion,
       width = 12, height = 8, device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(plot_dir, paste0(file_prefix, "_raster_evoregions.png")), p_evoregion,
       width = 12, height = 8, dpi = 240, limitsize = FALSE)

plot_metric <- function(metric, title, fill_name, file_base, option = "magma") {
  p <- raster_base(title) +
    geom_tile(data = metric_df, aes(x = Long, y = Lat, fill = .data[[metric]]),
              width = target_res, height = target_res, alpha = 0.95) +
    geom_polygon(data = world, aes(x = long, y = lat, group = group),
                 fill = NA, color = "grey35", linewidth = 0.15) +
    scale_fill_viridis_c(option = option, name = fill_name, na.value = "grey88")
  ggsave(file.path(plot_dir, paste0(file_base, ".pdf")), p,
         width = 12, height = 8, device = cairo_pdf, limitsize = FALSE)
  ggsave(file.path(plot_dir, paste0(file_base, ".png")), p,
         width = 12, height = 8, dpi = 240, limitsize = FALSE)
}
plot_metric("n_lineages", "Lineage ENM full-grid lineage richness",
            "Lineages", paste0(file_prefix, "_raster_lineage_richness"), "viridis")
plot_metric("prop_comm_mean_equal_splits", "Lineage ENM full-grid in-situ diversification proportion",
            "In-situ proportion", paste0(file_prefix, "_raster_insitu_diversification_proportion"), "magma")
plot_metric("insitu_comm_mean_equal_splits", "Lineage ENM full-grid in-situ diversification harmonic mean",
            "In-situ value", paste0(file_prefix, "_raster_insitu_diversification_hmean"), "plasma")
plot_metric("mean_relative_grafen_depth", "Lineage ENM full-grid relative lineage arrival depth",
            "Relative depth", paste0(file_prefix, "_raster_age_arrival_relative_grafen_depth"), "cividis")

disp_df <- data.frame(grid_cell = rownames(disp), disp, check.names = FALSE)
disp_long <- reshape(
  merge(cell_evoregion[, c("grid_cell", "Long", "Lat")], disp_df, by = "grid_cell", sort = FALSE),
  varying = colnames(disp),
  v.names = "fraction",
  times = colnames(disp),
  timevar = "source_evoregion",
  direction = "long"
)
disp_long <- disp_long[!is.na(disp_long$fraction), , drop = FALSE]
p_disp <- raster_base("Lineage ENM full-grid historical dispersal source contribution") +
  geom_tile(data = disp_long, aes(x = Long, y = Lat, fill = fraction),
            width = target_res, height = target_res, alpha = 0.95) +
  geom_polygon(data = world, aes(x = long, y = lat, group = group),
               fill = NA, color = "grey35", linewidth = 0.12) +
  facet_wrap(~ source_evoregion, ncol = 4) +
  scale_fill_viridis_c(option = "plasma", name = "Source fraction", na.value = "grey88") +
  theme(strip.background = element_rect(fill = "grey90", color = NA),
        strip.text = element_text(face = "bold"))
ggsave(file.path(plot_dir, paste0(file_prefix, "_raster_dispersal_source_facets.pdf")), p_disp,
       width = 13, height = 9, device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(plot_dir, paste0(file_prefix, "_raster_dispersal_source_facets.png")), p_disp,
       width = 13, height = 9, dpi = 220, limitsize = FALSE)

p_k <- ggplot(k_diag, aes(k, total_withinss)) +
  geom_line(color = "grey30") +
  geom_point(aes(color = selected_in_saved_run), size = 2.6) +
  scale_color_manual(values = c("TRUE" = "#D1495B", "FALSE" = "grey30")) +
  scale_x_continuous(breaks = k_diag$k) +
  labs(title = "Lineage ENM evoregion cluster-number diagnostic",
       x = "Candidate number of clusters (k)",
       y = "Total within-cluster sum of squares",
       color = "Selected k") +
  theme_classic(base_size = 10)
ggsave(file.path(plot_dir, paste0(file_prefix, "_diagnostic_evoregion_k_elbow.pdf")), p_k,
       width = 7, height = 4.5, device = cairo_pdf)
ggsave(file.path(plot_dir, paste0(file_prefix, "_diagnostic_evoregion_k_elbow.png")), p_k,
       width = 7, height = 4.5, dpi = 240)

cat("Lineage ENM Herodotools outputs written to ", out_dir, "\n", sep = "")
