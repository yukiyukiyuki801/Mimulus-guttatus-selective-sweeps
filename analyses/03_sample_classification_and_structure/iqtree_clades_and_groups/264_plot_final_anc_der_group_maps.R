#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(ggrepel)
  library(maps)
})

base_dir <- Sys.getenv("CH4_BASE_DIR", "/home/ps2327/ycga_work/mimulus/ch4")

tree_file <- file.path(
  base_dir,
  "iqtree_plus_porch",
  "guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree"
)
annotation_file <- file.path(
  base_dir,
  "iqtree_plus_porch",
  "clade_annotation",
  "three_clade_coastal",
  "iqtree_three_clade_coastal_assignments.tsv"
)
out_dir <- file.path(
  base_dir,
  "iqtree_plus_porch",
  "clade_annotation",
  "selection_full_tree_nodes",
  "final_ancestral_derived_group_maps"
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

group_defs <- data.frame(
  group_id = c(
    "north_anc_node672",
    "north_der_node968",
    "coast_anc_node997",
    "coast_der_node1057",
    "south_anc_node1145_noSCH",
    "south_der_node1194"
  ),
  broad_clade = c("north", "north", "coast", "coast", "south", "south"),
  role = c("ancestral", "derived", "ancestral", "derived", "ancestral", "derived"),
  node = c(672, 968, 997, 1057, 1145, 1194),
  label = c(
    "North ancestral\nnode 672",
    "North derived\nnode 968",
    "Coast ancestral\nnode 997",
    "Coast derived\nnode 1057",
    "South ancestral\nnode 1145, no SCH",
    "South derived\nnode 1194"
  ),
  stringsAsFactors = FALSE
)
group_defs$group_id <- factor(group_defs$group_id, levels = group_defs$group_id)

tree <- read.tree(tree_file)
annotation <- read.delim(annotation_file, check.names = FALSE, stringsAsFactors = FALSE)

required_columns <- c("BAM", "PopCode", "Long", "Lat", "iqtree_three_clade")
missing_columns <- setdiff(required_columns, colnames(annotation))
if (length(missing_columns) > 0) {
  stop("Annotation is missing required columns: ", paste(missing_columns, collapse = ", "))
}
annotation$Long <- as.numeric(annotation$Long)
annotation$Lat <- as.numeric(annotation$Lat)

invalid_nodes <- group_defs$node[
  group_defs$node <= length(tree$tip.label) |
    group_defs$node > length(tree$tip.label) + tree$Nnode
]
if (length(invalid_nodes) > 0) {
  stop("Invalid internal nodes: ", paste(invalid_nodes, collapse = ", "))
}

descendant_tips <- function(phy, node) {
  if (node <= length(phy$tip.label)) {
    return(phy$tip.label[node])
  }
  children <- phy$edge[phy$edge[, 1] == node, 2]
  unlist(lapply(children, descendant_tips, phy = phy), use.names = FALSE)
}

plot_data <- do.call(
  rbind,
  lapply(seq_len(nrow(group_defs)), function(i) {
    def <- group_defs[i, , drop = FALSE]
    tips <- descendant_tips(tree, def$node)
    x <- merge(
      data.frame(BAM = tips, stringsAsFactors = FALSE),
      annotation,
      by = "BAM",
      all.x = TRUE,
      sort = FALSE
    )
    x$group_id <- as.character(def$group_id)
    x$broad_clade <- def$broad_clade
    x$role <- def$role
    x$node <- def$node
    x$group_label <- def$label
    x
  })
)

plot_data <- plot_data[is.finite(plot_data$Long) & is.finite(plot_data$Lat), , drop = FALSE]
plot_data <- plot_data[!(plot_data$group_id == "south_anc_node1145_noSCH" & plot_data$PopCode == "SCH"), , drop = FALSE]
plot_data$group_id <- factor(plot_data$group_id, levels = levels(group_defs$group_id))

if (nrow(plot_data) == 0) {
  stop("No selected-group samples have finite coordinates after joining to annotation.")
}

summary_rows <- do.call(
  rbind,
  lapply(split(plot_data, plot_data$group_id), function(x) {
    data.frame(
      group_id = as.character(unique(x$group_id)[1]),
      broad_clade = unique(x$broad_clade)[1],
      role = unique(x$role)[1],
      node = unique(x$node)[1],
      n_samples = length(unique(x$BAM)),
      n_populations = length(unique(x$PopCode)),
      n_unique_locations = nrow(unique(x[, c("Long", "Lat")])),
      three_clade_counts = paste(
        names(sort(table(x$iqtree_three_clade), decreasing = TRUE)),
        as.integer(sort(table(x$iqtree_three_clade), decreasing = TRUE)),
        sep = ":",
        collapse = ";"
      ),
      populations = paste(sort(unique(x$PopCode)), collapse = ","),
      min_long = min(x$Long),
      max_long = max(x$Long),
      min_lat = min(x$Lat),
      max_lat = max(x$Lat),
      stringsAsFactors = FALSE
    )
  })
)
summary_rows <- summary_rows[match(levels(group_defs$group_id), summary_rows$group_id), , drop = FALSE]

write.table(
  plot_data[order(plot_data$broad_clade, plot_data$role, plot_data$PopCode, plot_data$BAM), ],
  file.path(out_dir, "final_ancestral_derived_group_descendant_samples.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  summary_rows,
  file.path(out_dir, "final_ancestral_derived_group_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

make_hulls <- function(x) {
  do.call(
    rbind,
    lapply(split(x, x$group_id), function(group_data) {
      unique_points <- unique(group_data[, c("group_id", "Long", "Lat")])
      if (nrow(unique_points) < 3) {
        return(NULL)
      }
      hull_index <- chull(unique_points$Long, unique_points$Lat)
      unique_points[c(hull_index, hull_index[1]), , drop = FALSE]
    })
  )
}

hulls <- make_hulls(plot_data)

label_data <- do.call(
  rbind,
  lapply(split(plot_data, plot_data$group_id), function(x) {
    unique_points <- unique(x[, c("Long", "Lat")])
    group_label <- unique(x$group_label)[1]
    data.frame(
      group_id = as.character(unique(x$group_id)[1]),
      Long = mean(unique_points$Long),
      Lat = mean(unique_points$Lat),
      label = paste0(
        group_label,
        "\n",
        length(unique(x$BAM)),
        " samples, ",
        length(unique(x$PopCode)),
        " pops"
      ),
      stringsAsFactors = FALSE
    )
  })
)
label_data$group_id <- factor(label_data$group_id, levels = levels(group_defs$group_id))

label_positions <- data.frame(
  group_id = c(
    "north_anc_node672",
    "north_der_node968",
    "coast_anc_node997",
    "coast_der_node1057",
    "south_anc_node1145_noSCH",
    "south_der_node1194"
  ),
  label_long = c(-112.7, -150.0, -131.0, -130.0, -111.0, -111.0),
  label_lat = c(43.4, 61.0, 36.2, 47.1, 38.2, 32.4),
  stringsAsFactors = FALSE
)
label_data <- merge(label_data, label_positions, by = "group_id", all.x = TRUE, sort = FALSE)
label_data$group_id <- factor(label_data$group_id, levels = levels(group_defs$group_id))

palette <- c(
  north_anc_node672 = "#1B9E77",
  north_der_node968 = "#66C2A5",
  coast_anc_node997 = "#2C7FB8",
  coast_der_node1057 = "#7FCDBB",
  south_anc_node1145_noSCH = "#D95F02",
  south_der_node1194 = "#FDB863"
)

world <- map_data("world")
xlim <- range(c(plot_data$Long, label_data$label_long), na.rm = TRUE) + c(-5.0, 6.0)
ylim <- range(c(plot_data$Lat, label_data$label_lat), na.rm = TRUE) + c(-2.5, 2.5)
xlim[1] <- max(-180, xlim[1])
xlim[2] <- min(-95, xlim[2])
ylim[1] <- max(20, ylim[1])
ylim[2] <- min(72, ylim[2])

base_map <- ggplot() +
  geom_polygon(
    data = world,
    aes(x = long, y = lat, group = group),
    fill = "grey95",
    color = "grey60",
    linewidth = 0.18
  ) +
  coord_quickmap(xlim = xlim, ylim = ylim, expand = FALSE, clip = "on") +
  scale_color_manual(values = palette, drop = FALSE, name = "Group") +
  scale_fill_manual(values = palette, drop = FALSE, name = "Group") +
  labs(x = "Longitude", y = "Latitude") +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    strip.background = element_rect(fill = "grey92", color = "grey70"),
    strip.text = element_text(face = "bold")
  )

combined_plot <- base_map
if (!is.null(hulls) && nrow(hulls) > 0) {
  combined_plot <- combined_plot +
    geom_polygon(
      data = hulls,
      aes(x = Long, y = Lat, group = group_id, fill = group_id),
      alpha = 0.20,
      color = NA
    ) +
    geom_path(
      data = hulls,
      aes(x = Long, y = Lat, group = group_id, color = group_id),
      linewidth = 0.75
    )
}
combined_plot <- combined_plot +
  geom_segment(
    data = label_data,
    aes(x = Long, y = Lat, xend = label_long, yend = label_lat, color = group_id),
    linewidth = 0.32,
    alpha = 0.75,
    show.legend = FALSE
  ) +
  geom_point(
    data = plot_data,
    aes(x = Long, y = Lat, fill = group_id),
    shape = 21,
    color = "black",
    stroke = 0.25,
    size = 2.1,
    alpha = 0.85
  ) +
  geom_label(
    data = label_data,
    aes(x = label_long, y = label_lat, label = label, color = group_id),
    fill = "white",
    label.size = 0.18,
    show.legend = FALSE,
    size = 3.0
  ) +
  labs(
    title = "Final ancestral and derived comparison groups",
    subtitle = "Polygons are convex hulls around descendant sample locations for each selected full-tree node"
  )

facet_plot <- base_map
if (!is.null(hulls) && nrow(hulls) > 0) {
  facet_plot <- facet_plot +
    geom_polygon(
      data = hulls,
      aes(x = Long, y = Lat, group = group_id, fill = group_id),
      alpha = 0.24,
      color = NA
    ) +
    geom_path(
      data = hulls,
      aes(x = Long, y = Lat, group = group_id, color = group_id),
      linewidth = 0.65
    )
}
facet_plot <- facet_plot +
  geom_segment(
    data = label_data,
    aes(x = Long, y = Lat, xend = label_long, yend = label_lat, color = group_id),
    linewidth = 0.28,
    alpha = 0.75,
    show.legend = FALSE
  ) +
  geom_point(
    data = plot_data,
    aes(x = Long, y = Lat, fill = group_id),
    shape = 21,
    color = "black",
    stroke = 0.25,
    size = 2.0,
    alpha = 0.88
  ) +
  geom_label(
    data = label_data,
    aes(x = label_long, y = label_lat, label = label),
    fill = "white",
    color = "black",
    label.size = 0.18,
    fontface = "bold",
    size = 2.8
  ) +
  facet_wrap(~group_id, ncol = 3) +
  guides(fill = "none", color = "none") +
  labs(
    title = "Final ancestral and derived comparison groups",
    subtitle = "Same map extent for all panels"
  )

combined_pdf <- file.path(out_dir, "final_ancestral_derived_groups_combined_map.pdf")
combined_png <- file.path(out_dir, "final_ancestral_derived_groups_combined_map.png")
facet_pdf <- file.path(out_dir, "final_ancestral_derived_groups_faceted_map.pdf")
facet_png <- file.path(out_dir, "final_ancestral_derived_groups_faceted_map.png")

ggsave(combined_pdf, combined_plot, width = 12, height = 9, device = cairo_pdf, limitsize = FALSE)
ggsave(combined_png, combined_plot, width = 12, height = 9, dpi = 300, limitsize = FALSE)
ggsave(facet_pdf, facet_plot, width = 15, height = 10, device = cairo_pdf, limitsize = FALSE)
ggsave(facet_png, facet_plot, width = 15, height = 10, dpi = 300, limitsize = FALSE)

message("Wrote: ", combined_pdf)
message("Wrote: ", combined_png)
message("Wrote: ", facet_pdf)
message("Wrote: ", facet_png)
message("Wrote tables to: ", out_dir)
