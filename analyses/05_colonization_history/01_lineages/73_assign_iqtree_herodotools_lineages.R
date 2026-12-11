#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(ggrepel)
})

base_dir <- "/home/ps2327/ycga_work/mimulus/ch4"
tree_file <- file.path(base_dir, "iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree")
assignment_file <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/iqtree_porch_topology_clade_assignments.tsv")
out_dir <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/herodotools_lineages")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

lineage_nodes <- data.frame(
  broad_clade = c(
    rep("northern", 12),
    rep("southern", 8),
    rep("coastal", 3)
  ),
  node = c(
    672, 690, 699, 762, 768, 794, 820, 822, 862, 898,
    924, 937,
    1217, 1263, NA, 1175, 1169, 1126, 1105, 666,
    1056, 1020, 997
  ),
  singleton_popcode = c(
    rep(NA_character_, 12),
    NA_character_, NA_character_, "Stony", NA_character_, NA_character_, NA_character_, NA_character_, NA_character_,
    rep(NA_character_, 3)
  ),
  stringsAsFactors = FALSE
)
lineage_nodes$lineage_clade <- sprintf(
  "%s_node%s",
  substr(lineage_nodes$broad_clade, 1, 1),
  lineage_nodes$node
)
lineage_nodes$lineage_clade[!is.na(lineage_nodes$singleton_popcode)] <-
  paste0(toupper(substr(lineage_nodes$broad_clade[!is.na(lineage_nodes$singleton_popcode)], 1, 1)),
         "_", tolower(lineage_nodes$singleton_popcode[!is.na(lineage_nodes$singleton_popcode)]))
lineage_nodes$lineage_clade <- sub("^n_", "N_", lineage_nodes$lineage_clade)
lineage_nodes$lineage_clade <- sub("^s_", "S_", lineage_nodes$lineage_clade)
lineage_nodes$lineage_clade <- sub("^c_", "C_", lineage_nodes$lineage_clade)

tree <- read.tree(tree_file)
assignment <- read.delim(assignment_file, stringsAsFactors = FALSE, check.names = FALSE)
assignment$Long <- as.numeric(assignment$Long)
assignment$Lat <- as.numeric(assignment$Lat)

children_of <- function(tr, node) {
  tr$edge[tr$edge[, 1] == node, 2]
}

desc_tips <- function(tr, node) {
  n_tip <- length(tr$tip.label)
  if (node <= n_tip) {
    return(tr$tip.label[node])
  }
  kids <- children_of(tr, node)
  unlist(lapply(kids, desc_tips, tr = tr), use.names = FALSE)
}

count_named <- function(x, nm) {
  if (nm %in% names(x)) {
    as.integer(x[[nm]])
  } else {
    0L
  }
}

node_rows <- is.na(lineage_nodes$singleton_popcode)
if (!all(lineage_nodes$node[node_rows] > length(tree$tip.label) & lineage_nodes$node[node_rows] <= length(tree$tip.label) + tree$Nnode)) {
  stop("One or more requested lineage nodes are not valid internal nodes for: ", tree_file)
}

tip_lineage <- do.call(
  rbind,
  lapply(seq_len(nrow(lineage_nodes)), function(i) {
    if (!is.na(lineage_nodes$singleton_popcode[i])) {
      tips <- assignment$BAM[
        assignment$PopCode == lineage_nodes$singleton_popcode[i] &
          assignment$BAM %in% tree$tip.label &
          assignment$final_classification == "guttatus"
      ]
      if (length(tips) != 1) {
        stop("Expected exactly one usable tree tip for singleton PopCode ",
             lineage_nodes$singleton_popcode[i], "; found ", length(tips))
      }
    } else {
      tips <- desc_tips(tree, lineage_nodes$node[i])
    }
    tips <- tips[tips != "Porch"]
    data.frame(
      BAM = tips,
      broad_clade = lineage_nodes$broad_clade[i],
      lineage_node = lineage_nodes$node[i],
      lineage_clade = lineage_nodes$lineage_clade[i],
      stringsAsFactors = FALSE
    )
  })
)

overlap_tips <- names(table(tip_lineage$BAM)[table(tip_lineage$BAM) > 1])
usable_tips <- setdiff(tree$tip.label, "Porch")
missing_tips <- setdiff(usable_tips, tip_lineage$BAM)
extra_tips <- setdiff(tip_lineage$BAM, usable_tips)

coverage_report <- data.frame(
  metric = c(
    "tree_tips_total",
    "usable_guttatus_tree_tips",
    "lineage_nodes",
    "lineage_assigned_rows",
    "unique_assigned_tips",
    "overlap_tips",
    "missing_tips",
    "extra_tips"
  ),
  value = c(
    length(tree$tip.label),
    length(usable_tips),
    nrow(lineage_nodes),
    nrow(tip_lineage),
    length(unique(tip_lineage$BAM)),
    length(overlap_tips),
    length(missing_tips),
    length(extra_tips)
  ),
  stringsAsFactors = FALSE
)

if (length(overlap_tips) > 0 || length(missing_tips) > 0 || length(extra_tips) > 0) {
  writeLines(overlap_tips, file.path(out_dir, "overlap_tips.txt"))
  writeLines(missing_tips, file.path(out_dir, "missing_tips.txt"))
  writeLines(extra_tips, file.path(out_dir, "extra_tips.txt"))
  stop("Lineage node set has overlaps, missing tips, or extra tips. See reports in ", out_dir)
}

plot_meta <- assignment[
  assignment$BAM %in% usable_tips &
    assignment$final_classification == "guttatus",
  ,
  drop = FALSE
]
plot_meta <- merge(plot_meta, tip_lineage, by = "BAM", all.x = TRUE, sort = FALSE)
if (any(is.na(plot_meta$lineage_clade))) {
  stop("Some plotted samples were not assigned a lineage")
}

lineage_summary <- do.call(
  rbind,
  lapply(seq_len(nrow(lineage_nodes)), function(i) {
    x <- plot_meta[plot_meta$lineage_clade == lineage_nodes$lineage_clade[i], , drop = FALSE]
    three_counts <- table(x$iqtree_three_clade, useNA = "no")
    data.frame(
      lineage_clade = lineage_nodes$lineage_clade[i],
      broad_clade = lineage_nodes$broad_clade[i],
      node = lineage_nodes$node[i],
      n_samples = nrow(x),
      n_populations = length(unique(x$PopCode)),
      mean_latitude = mean(x$Lat, na.rm = TRUE),
      min_latitude = min(x$Lat, na.rm = TRUE),
      max_latitude = max(x$Lat, na.rm = TRUE),
      southern = count_named(three_counts, "southern"),
      northern = count_named(three_counts, "northern"),
      coastal = count_named(three_counts, "coastal"),
      example_populations = paste(head(sort(unique(x$PopCode)), 12), collapse = ";"),
      stringsAsFactors = FALSE
    )
  })
)

write.table(lineage_nodes, file.path(out_dir, "iqtree_herodotools_lineage_nodes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(coverage_report, file.path(out_dir, "iqtree_herodotools_lineage_coverage_report.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(lineage_summary, file.path(out_dir, "iqtree_herodotools_lineage_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(plot_meta, file.path(out_dir, "iqtree_herodotools_sample_lineage_annotation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.csv(plot_meta, file.path(out_dir, "iqtree_herodotools_sample_lineage_annotation.csv"),
          row.names = FALSE, quote = TRUE)

pal <- setNames(hcl.colors(nrow(lineage_nodes), palette = "Dark 3"), lineage_nodes$lineage_clade)
write.table(data.frame(lineage_clade = names(pal), color = unname(pal)),
            file.path(out_dir, "iqtree_herodotools_lineage_palette.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

children_root <- children_of(drop.tip(tree, "Porch"), length(usable_tips) + 1)
root_child_tips <- lapply(children_root, desc_tips, tr = drop.tip(tree, "Porch"))
root_child_sizes <- vapply(root_child_tips, length, integer(1))
basal_tips <- root_child_tips[[which.min(root_child_sizes)]]
remaining_child <- children_root[which.max(root_child_sizes)]
ingroup_tree <- drop.tip(tree, "Porch")
major_children <- children_of(ingroup_tree, remaining_child)
major_tips <- lapply(major_children, desc_tips, tr = ingroup_tree)
mean_lat <- vapply(major_tips, function(x) mean(plot_meta$Lat[match(x, plot_meta$BAM)], na.rm = TRUE), numeric(1))
southern_major_tips <- major_tips[[which.min(mean_lat)]]
northern_major_tips <- major_tips[[which.max(mean_lat)]]
display_order <- c("Porch", basal_tips, southern_major_tips, northern_major_tips)

plot_tree_original_labels <- rotateConstr(tree, display_order)
original_tip_order <- plot_tree_original_labels$tip.label
plot_tree <- plot_tree_original_labels
pop_labels <- plot_meta$PopCode[match(plot_tree$tip.label, plot_meta$BAM)]
pop_labels[is.na(pop_labels) | pop_labels == ""] <-
  plot_tree$tip.label[is.na(pop_labels) | pop_labels == ""]
pop_labels[plot_tree$tip.label == "Porch"] <- "Porch"
plot_tree$tip.label <- pop_labels

tip_lineage_colors <- rep("#222222", length(original_tip_order))
names(tip_lineage_colors) <- original_tip_order
tip_lineage_colors[original_tip_order %in% plot_meta$BAM] <-
  pal[plot_meta$lineage_clade[match(original_tip_order[original_tip_order %in% plot_meta$BAM], plot_meta$BAM)]]

edge_cols <- rep("grey75", nrow(plot_tree$edge))
terminal <- plot_tree$edge[, 2] <= length(plot_tree$tip.label)
terminal_original_tips <- original_tip_order[plot_tree$edge[terminal, 2]]
edge_cols[terminal] <- tip_lineage_colors[terminal_original_tips]

plot_tree_one <- function(device, file, width = 18, height = 24, res = 220) {
  if (device == "pdf") {
    pdf(file, width = width, height = height, useDingbats = FALSE)
  } else {
    png(file, width = width, height = height, units = "in", res = res)
  }
  par(mar = c(2, 2, 3, 7))
  plot(
    plot_tree,
    type = "phylogram",
    show.tip.label = TRUE,
    cex = 0.18,
    label.offset = 0.002,
    tip.color = tip_lineage_colors[original_tip_order],
    edge.color = edge_cols,
    edge.width = 0.45,
    no.margin = TRUE,
    main = "Porch-rooted IQ-TREE: Herodotools lineage nodes"
  )
  lp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  points(lp$xx[seq_along(plot_tree$tip.label)], lp$yy[seq_along(plot_tree$tip.label)],
         pch = 16, col = tip_lineage_colors[original_tip_order], cex = 0.25)
  legend("topleft", legend = names(pal), col = pal, pch = 16, bty = "n", cex = 0.48, ncol = 2)
  dev.off()
}

plot_tree_one("pdf", file.path(out_dir, "iqtree_remove5_herodotools_lineages_tip_labels_colored.pdf"))
plot_tree_one("png", file.path(out_dir, "iqtree_remove5_herodotools_lineages_tip_labels_colored.png"))

plot_fan_tree_one <- function(device, file, width = 14, height = 14, res = 240) {
  if (device == "pdf") {
    pdf(file, width = width, height = height, useDingbats = FALSE)
  } else {
    png(file, width = width, height = height, units = "in", res = res)
  }
  par(mar = c(1, 1, 3, 1))
  plot(
    plot_tree_original_labels,
    type = "fan",
    show.tip.label = FALSE,
    edge.color = edge_cols,
    edge.width = 0.45,
    no.margin = TRUE,
    main = "IQ-TREE lineage clades"
  )
  lp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  points(
    lp$xx[seq_along(original_tip_order)],
    lp$yy[seq_along(original_tip_order)],
    pch = 16,
    col = tip_lineage_colors[original_tip_order],
    cex = 0.42
  )
  legend("topleft", legend = names(pal), col = pal, pch = 16, bty = "n", cex = 0.55, ncol = 2)
  dev.off()
}

plot_fan_tree_one("pdf", file.path(out_dir, "iqtree_remove5_herodotools_lineages_circular_no_tip_labels.pdf"))
plot_fan_tree_one("png", file.path(out_dir, "iqtree_remove5_herodotools_lineages_circular_no_tip_labels.png"))

population_points <- aggregate(cbind(Long, Lat) ~ PopCode + lineage_clade + broad_clade, data = plot_meta, FUN = median)
population_points$n_samples <- as.integer(table(paste(plot_meta$PopCode, plot_meta$lineage_clade))[paste(population_points$PopCode, population_points$lineage_clade)])

lineage_hulls <- do.call(
  rbind,
  lapply(split(plot_meta, plot_meta$lineage_clade), function(x) {
    xy <- unique(x[!is.na(x$Long) & !is.na(x$Lat), c("Long", "Lat", "lineage_clade", "broad_clade")])
    if (nrow(xy) < 3) {
      return(NULL)
    }
    hull_idx <- chull(xy$Long, xy$Lat)
    xy[hull_idx, , drop = FALSE]
  })
)

lineage_segments <- do.call(
  rbind,
  lapply(split(plot_meta, plot_meta$lineage_clade), function(x) {
    xy <- unique(x[!is.na(x$Long) & !is.na(x$Lat), c("Long", "Lat", "lineage_clade", "broad_clade")])
    if (nrow(xy) != 2) {
      return(NULL)
    }
    data.frame(
      lineage_clade = xy$lineage_clade[1],
      broad_clade = xy$broad_clade[1],
      Long = xy$Long[1],
      Lat = xy$Lat[1],
      Longend = xy$Long[2],
      Latend = xy$Lat[2],
      stringsAsFactors = FALSE
    )
  })
)

lineage_label_points <- do.call(
  rbind,
  lapply(split(plot_meta, plot_meta$lineage_clade), function(x) {
    data.frame(
      lineage_clade = x$lineage_clade[1],
      broad_clade = x$broad_clade[1],
      Long = median(x$Long, na.rm = TRUE),
      Lat = median(x$Lat, na.rm = TRUE),
      n_samples = nrow(x),
      stringsAsFactors = FALSE
    )
  })
)

write.table(lineage_hulls, file.path(out_dir, "iqtree_herodotools_lineage_hull_polygons.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(lineage_label_points, file.path(out_dir, "iqtree_herodotools_lineage_label_points.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

world <- map_data("world")
xlim <- range(plot_meta$Long, na.rm = TRUE) + c(-2, 2)
ylim <- range(plot_meta$Lat, na.rm = TRUE) + c(-2, 2)

map_base <- ggplot() +
  geom_polygon(data = world, aes(x = long, y = lat, group = group),
               fill = "grey90", color = "grey75", linewidth = 0.18) +
  geom_polygon(
    data = lineage_hulls,
    aes(x = Long, y = Lat, group = lineage_clade, fill = lineage_clade),
    color = "grey20",
    linewidth = 0.35,
    alpha = 0.18,
    show.legend = FALSE
  ) +
  geom_segment(
    data = lineage_segments,
    aes(x = Long, y = Lat, xend = Longend, yend = Latend, color = lineage_clade),
    linewidth = 0.45,
    alpha = 0.7,
    show.legend = FALSE
  ) +
  geom_point(data = plot_meta, aes(x = Long, y = Lat, fill = lineage_clade),
             shape = 21, color = "grey12", stroke = 0.15, size = 1.9, alpha = 0.92) +
  scale_fill_manual(values = pal, name = "Lineage") +
  scale_color_manual(values = pal, guide = "none") +
  coord_quickmap(xlim = xlim, ylim = ylim, expand = FALSE) +
  labs(title = "Geographic distribution of IQ-TREE lineage nodes", x = "Longitude", y = "Latitude") +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        legend.position = "right",
        legend.key.size = unit(0.38, "cm"),
        legend.text = element_text(size = 7))

map_clade_labels <- map_base +
  geom_text_repel(
    data = lineage_label_points,
    aes(x = Long, y = Lat, label = lineage_clade, color = lineage_clade),
    size = 3.0,
    fontface = "bold",
    min.segment.length = 0,
    segment.size = 0.25,
    segment.color = "grey35",
    box.padding = 0.45,
    point.padding = 0.35,
    force = 4,
    max.overlaps = Inf,
    max.iter = 150000,
    max.time = 20,
    seed = 20260604,
    show.legend = FALSE
  )

ggsave(file.path(out_dir, "map_iqtree_herodotools_lineages.pdf"), map_base,
       width = 12, height = 8, device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(out_dir, "map_iqtree_herodotools_lineages.png"), map_base,
       width = 12, height = 8, dpi = 240, limitsize = FALSE)

ggsave(file.path(out_dir, "map_iqtree_herodotools_lineages_polygons_clade_labels.pdf"), map_clade_labels,
       width = 14, height = 10, device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(out_dir, "map_iqtree_herodotools_lineages_polygons_clade_labels.png"), map_clade_labels,
       width = 14, height = 10, dpi = 240, limitsize = FALSE)

map_labeled <- map_base +
  geom_text_repel(
    data = population_points,
    aes(x = Long, y = Lat, label = PopCode, color = lineage_clade),
    size = 1.9,
    min.segment.length = 0,
    segment.size = 0.15,
    segment.color = "grey45",
    box.padding = 0.12,
    point.padding = 0.08,
    force = 3,
    max.overlaps = Inf,
    max.iter = 150000,
    max.time = 20,
    seed = 20260603,
    show.legend = FALSE
  )

ggsave(file.path(out_dir, "map_iqtree_herodotools_lineages_unique_population_labels.pdf"), map_labeled,
       width = 18, height = 14, device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(out_dir, "map_iqtree_herodotools_lineages_unique_population_labels.png"), map_labeled,
       width = 18, height = 14, dpi = 220, limitsize = FALSE)

map_faceted <- map_base +
  facet_wrap(~ broad_clade, ncol = 1) +
  labs(title = "Geographic distribution of IQ-TREE lineage nodes by broad clade")

ggsave(file.path(out_dir, "map_iqtree_herodotools_lineages_by_broad_clade.pdf"), map_faceted,
       width = 10, height = 14, device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(out_dir, "map_iqtree_herodotools_lineages_by_broad_clade.png"), map_faceted,
       width = 10, height = 14, dpi = 240, limitsize = FALSE)

print(coverage_report)
print(lineage_summary[, c("lineage_clade", "broad_clade", "node", "n_samples", "n_populations")])
