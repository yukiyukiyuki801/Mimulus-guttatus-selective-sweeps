#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
})

base_dir <- Sys.getenv("CH4_BASE_DIR", "/home/ps2327/ycga_work/mimulus/ch4")
run_dir <- file.path(base_dir, "herodotools", "lineage_enm_current_maxent_min7_no_thin_grid0d5deg")
prefix <- "lineage_enm_current_maxent_min7_no_thin_grid0d5"
target_res <- 0.5
plot_dir <- file.path(run_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

cell_file <- file.path(run_dir, paste0(prefix, "_cell_evoregion_assignments.tsv"))
disp_file <- file.path(run_dir, paste0(prefix, "_dispersal_from_by_source_evoregion.tsv"))
node_file <- file.path(run_dir, paste0(prefix, "_sbears_node_evoregion_max_score.tsv"))

cell_evoregion <- read.delim(cell_file, check.names = FALSE)
disp <- read.delim(disp_file, check.names = FALSE, row.names = 1)
node_state <- read.delim(node_file, check.names = FALSE)

all_sources <- sort(unique(cell_evoregion$evoregion))
missing_sources <- setdiff(all_sources, colnames(disp))
if (length(missing_sources) > 0) {
  for (source in missing_sources) {
    disp[[source]] <- NA_real_
  }
}
disp <- disp[, all_sources, drop = FALSE]
write.table(
  disp,
  file.path(run_dir, paste0(prefix, "_dispersal_from_by_source_evoregion_complete_A_to_D.tsv")),
  sep = "\t", quote = FALSE, col.names = NA
)

source_status <- data.frame(
  source_evoregion = all_sources,
  n_nodes_hard_called_source = vapply(all_sources, function(x) sum(node_state$state == x), integer(1)),
  returned_by_calc_dispersal_from = all_sources %in% colnames(read.delim(disp_file, check.names = FALSE, row.names = 1)),
  stringsAsFactors = FALSE
)
source_status$note <- ifelse(
  source_status$n_nodes_hard_called_source == 0,
  "No internal node was hard-called to this source by max SBEARS state; complete dispersal map is NA.",
  "Source returned by calc_dispersal_from."
)
write.table(
  source_status,
  file.path(run_dir, paste0(prefix, "_dispersal_source_status.tsv")),
  sep = "\t", quote = FALSE, row.names = FALSE
)

disp_df <- data.frame(grid_cell = rownames(disp), disp, check.names = FALSE)
disp_long <- reshape(
  merge(cell_evoregion[, c("grid_cell", "Long", "Lat")], disp_df, by = "grid_cell", sort = FALSE),
  varying = all_sources,
  v.names = "fraction",
  times = all_sources,
  timevar = "source_evoregion",
  direction = "long"
)
disp_long$source_evoregion <- factor(disp_long$source_evoregion, levels = all_sources)
write.table(
  disp_long[, c("grid_cell", "Long", "Lat", "source_evoregion", "fraction")],
  file.path(run_dir, paste0(prefix, "_dispersal_from_by_source_evoregion_complete_long.tsv")),
  sep = "\t", quote = FALSE, row.names = FALSE
)

world <- map_data("world")
xlim <- range(cell_evoregion$Long, na.rm = TRUE) + c(-4, 4)
ylim <- range(cell_evoregion$Lat, na.rm = TRUE) + c(-4, 4)

p <- ggplot() +
  geom_polygon(data = world, aes(x = long, y = lat, group = group),
               fill = "grey94", color = "grey82", linewidth = 0.08) +
  geom_tile(data = disp_long, aes(x = Long, y = Lat, fill = fraction),
            width = target_res, height = target_res, alpha = 0.95) +
  geom_polygon(data = world, aes(x = long, y = lat, group = group),
               fill = NA, color = "grey35", linewidth = 0.10) +
  facet_wrap(~ source_evoregion, ncol = 4, drop = FALSE) +
  scale_fill_viridis_c(option = "plasma", name = "Source\nfraction", na.value = "white") +
  coord_quickmap(xlim = xlim, ylim = ylim, expand = FALSE) +
  labs(
    title = "Historical dispersal source contribution by evoregion",
    subtitle = "A is blank because no internal node was hard-called to A in the SBEARS ancestral-state table",
    x = "Longitude",
    y = "Latitude"
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 13, margin = margin(b = 4)),
    plot.subtitle = element_text(hjust = 0.5, size = 9, margin = margin(b = 8)),
    plot.margin = margin(14, 14, 14, 14),
    strip.background = element_rect(fill = "grey90", color = "grey55", linewidth = 0.2),
    strip.text = element_text(face = "bold")
  )

ggsave(
  file.path(plot_dir, paste0(prefix, "_raster_dispersal_source_facets_complete_A_to_D.pdf")),
  p, width = 13, height = 8, device = cairo_pdf, limitsize = FALSE
)
ggsave(
  file.path(plot_dir, paste0(prefix, "_raster_dispersal_source_facets_complete_A_to_D.png")),
  p, width = 13, height = 8, dpi = 220, limitsize = FALSE
)

message("Wrote complete dispersal source table and A-D panel plot: ", run_dir)
