#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(maps)
  library(ggplot2)
  library(ggrepel)
})

base_dir <- "/home/ps2327/ycga_work/mimulus/ch4"
tree_file <- file.path(base_dir, "iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.contree")
pruned_tree_file <- file.path(base_dir, "iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree")
assignment_file <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/iqtree_porch_topology_clade_assignments.tsv")
annotation_file <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv")
out_dir <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/three_clade_coastal")

coastal_anchor_populations <- c("TP", "SBC")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tree <- read.tree(tree_file)
assignment <- read.delim(assignment_file, stringsAsFactors = FALSE, check.names = FALSE)
annotation <- read.csv(annotation_file, stringsAsFactors = FALSE, check.names = FALSE)

needed <- c("BAM", "iqtree_topology_group", "iqtree_major_clade", "Long", "Lat", "PopCode")
missing <- setdiff(needed, names(assignment))
if (length(missing) > 0) {
  stop("Assignment table is missing columns: ", paste(missing, collapse = ", "))
}

assignment$Long <- as.numeric(assignment$Long)
assignment$Lat <- as.numeric(assignment$Lat)
assignment$population_label <- assignment$PopCode
assignment$population_label[is.na(assignment$population_label) | assignment$population_label == ""] <-
  assignment$BAM[is.na(assignment$population_label) | assignment$population_label == ""]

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

if (!"Porch" %in% tree$tip.label) {
  stop("Porch tip is missing from the rooted tree")
}
is_contamination <- rep(FALSE, nrow(assignment))
if ("final_classification" %in% names(assignment)) {
  is_contamination <- is_contamination |
    (!is.na(assignment$final_classification) & assignment$final_classification == "contamination")
}
if ("contamination_status" %in% names(assignment)) {
  is_contamination <- is_contamination |
    (!is.na(assignment$contamination_status) & assignment$contamination_status == "suspected_contamination")
}
contamination_tips <- assignment$BAM[assignment$BAM %in% tree$tip.label & is_contamination]
tree_for_plot <- drop.tip(tree, contamination_tips)
write.tree(tree_for_plot, pruned_tree_file)

ingroup_tree <- drop.tip(tree_for_plot, "Porch")
root_node <- length(ingroup_tree$tip.label) + 1
root_children <- children_of(ingroup_tree, root_node)
if (length(root_children) != 2) {
  stop("Expected two ingroup root children after dropping Porch, found ", length(root_children))
}

root_child_tips <- lapply(root_children, desc_tips, tr = ingroup_tree)
root_child_sizes <- vapply(root_child_tips, length, integer(1))
basal_child <- root_children[which.min(root_child_sizes)]
remaining_child <- root_children[which.max(root_child_sizes)]
basal_tips <- desc_tips(ingroup_tree, basal_child)

major_children <- children_of(ingroup_tree, remaining_child)
if (length(major_children) != 2) {
  stop("Expected two major clade children after basal split, found ", length(major_children))
}
major_tips <- lapply(major_children, desc_tips, tr = ingroup_tree)

mean_lat <- vapply(
  major_tips,
  function(x) mean(assignment$Lat[match(x, assignment$BAM)], na.rm = TRUE),
  numeric(1)
)
southern_major_tips <- major_tips[[which.min(mean_lat)]]
northern_major_tips <- major_tips[[which.max(mean_lat)]]

coastal_anchor_tips <- assignment$BAM[
  assignment$PopCode %in% coastal_anchor_populations &
    assignment$BAM %in% ingroup_tree$tip.label
]
if (length(coastal_anchor_tips) < 2) {
  stop(
    "Need at least two coastal anchor tips from populations ",
    paste(coastal_anchor_populations, collapse = ", "),
    "; found ", length(coastal_anchor_tips)
  )
}
coastal_node <- getMRCA(ingroup_tree, coastal_anchor_tips)
coastal_tips <- desc_tips(ingroup_tree, coastal_node)

assignment$iqtree_three_clade <- assignment$iqtree_major_clade
assignment$iqtree_three_clade[assignment$BAM %in% coastal_tips] <- "coastal"
assignment$iqtree_three_clade[assignment$BAM %in% contamination_tips] <- NA_character_

annotation$iqtree_three_clade <- NA_character_
annotation_idx <- match(annotation$BAM, assignment$BAM)
annotation$iqtree_three_clade[!is.na(annotation_idx)] <-
  assignment$iqtree_three_clade[annotation_idx[!is.na(annotation_idx)]]

write.table(
  assignment,
  assignment_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.csv(
  annotation,
  annotation_file,
  row.names = FALSE,
  quote = TRUE
)

plot_meta <- assignment[
  assignment$BAM %in% ingroup_tree$tip.label &
    !is.na(assignment$Long) &
    !is.na(assignment$Lat) &
    !is.na(assignment$final_classification) &
    assignment$final_classification == "guttatus" &
    assignment$iqtree_three_clade %in% c("southern", "northern", "coastal"),
  ,
  drop = FALSE
]
plot_meta <- plot_meta[!duplicated(plot_meta$BAM), , drop = FALSE]

pal <- c(
  southern = "#D95F5F",
  northern = "#1F78B4",
  coastal = "#2CA25F",
  Porch_outgroup = "#222222"
)

plot_clade_tree <- function(device, file, width, height, res = 180) {
  if (device == "pdf") {
    pdf(file, width = width, height = height, useDingbats = FALSE)
  } else {
    png(file, width = width, height = height, units = "in", res = res)
  }

  full_assignment <- data.frame(
    tip = tree_for_plot$tip.label,
    clade = "Porch_outgroup",
    stringsAsFactors = FALSE
  )
  ingroup_idx <- full_assignment$tip %in% assignment$BAM
  full_assignment$clade[ingroup_idx] <-
    assignment$iqtree_three_clade[match(full_assignment$tip[ingroup_idx], assignment$BAM)]

  tip_cols <- pal[full_assignment$clade]
  names(tip_cols) <- full_assignment$tip

  display_order <- c("Porch", basal_tips, southern_major_tips, northern_major_tips)
  plot_tree_original_labels <- rotateConstr(tree_for_plot, display_order)
  original_tip_order <- plot_tree_original_labels$tip.label
  plot_tree <- plot_tree_original_labels
  pop_labels <- assignment$PopCode[match(plot_tree$tip.label, assignment$BAM)]
  pop_labels[is.na(pop_labels) | pop_labels == ""] <-
    plot_tree$tip.label[is.na(pop_labels) | pop_labels == ""]
  pop_labels[plot_tree$tip.label == "Porch"] <- "Porch"
  plot_tree$tip.label <- pop_labels

  edge_cols <- rep("grey75", nrow(plot_tree$edge))
  terminal <- plot_tree$edge[, 2] <= length(plot_tree$tip.label)
  terminal_original_tips <- original_tip_order[plot_tree$edge[terminal, 2]]
  edge_cols[terminal] <- tip_cols[terminal_original_tips]

  par(mar = c(2, 2, 3, 5))
  plot(
    plot_tree,
    type = "phylogram",
    show.tip.label = TRUE,
    cex = 0.22,
    label.offset = 0.002,
    edge.color = edge_cols,
    edge.width = 0.45,
    no.margin = TRUE,
    main = "Porch-rooted IQ-TREE: topology clade annotation"
  )
  lp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  point_cols <- tip_cols[original_tip_order]
  points(lp$xx[seq_along(plot_tree$tip.label)], lp$yy[seq_along(plot_tree$tip.label)], pch = 16, col = point_cols, cex = 0.28)
  legend("topleft", legend = c("southern", "northern", "coastal", "Porch_outgroup"),
         col = pal[c("southern", "northern", "coastal", "Porch_outgroup")],
         pch = 16, bty = "n", cex = 0.85)
  dev.off()
}

population_points <- aggregate(
  cbind(Long, Lat) ~ population_label,
  data = plot_meta,
  FUN = median
)
population_points$clade <- vapply(
  population_points$population_label,
  function(pop) {
    cls <- plot_meta$iqtree_three_clade[plot_meta$population_label == pop]
    names(sort(table(cls), decreasing = TRUE))[1]
  },
  character(1)
)
population_points$n_samples <- as.integer(table(plot_meta$population_label)[population_points$population_label])

plot_map_one <- function(device, file, width = 18, height = 14, res = 220) {
  xlim <- range(plot_meta$Long, na.rm = TRUE) + c(-2, 2)
  ylim <- range(plot_meta$Lat, na.rm = TRUE) + c(-2, 2)
  world <- map_data("world")
  class_levels <- c("southern", "northern", "coastal")
  class_pal <- pal[class_levels]

  p <- ggplot() +
    geom_polygon(
      data = world,
      aes(x = long, y = lat, group = group),
      fill = "grey88",
      color = "grey72",
      linewidth = 0.18
    ) +
    geom_point(
      data = plot_meta,
      aes(x = Long, y = Lat, fill = iqtree_three_clade),
      shape = 21,
      color = "grey15",
      stroke = 0.18,
      size = 2.0,
      alpha = 0.92
    ) +
    geom_text_repel(
      data = population_points,
      aes(x = Long, y = Lat, label = population_label, color = clade),
      size = 2.15,
      min.segment.length = 0,
      segment.size = 0.18,
      segment.color = "grey45",
      box.padding = 0.16,
      point.padding = 0.10,
      force = 3.5,
      max.overlaps = Inf,
      max.iter = 150000,
      max.time = 20,
      seed = 20260603
    ) +
    scale_fill_manual(values = class_pal, breaks = class_levels, name = NULL) +
    scale_color_manual(values = class_pal, breaks = class_levels, guide = "none") +
    coord_quickmap(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(
      title = "IQ-TREE topology clades with unique population labels",
      x = "Longitude",
      y = "Latitude"
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.position = "inside",
      legend.position.inside = c(0.08, 0.10),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key.size = unit(0.45, "cm"),
      legend.text = element_text(size = 9)
    )

  if (device == "pdf") {
    ggsave(file, p, width = width, height = height, device = cairo_pdf, limitsize = FALSE)
  } else {
    ggsave(file, p, width = width, height = height, dpi = res, limitsize = FALSE)
  }
}

plot_clade_tree("pdf", file.path(out_dir, "iqtree_rooted_porch_topology_clades_three_clade_coastal.pdf"), 15, 18)
plot_clade_tree("png", file.path(out_dir, "iqtree_rooted_porch_topology_clades_three_clade_coastal.png"), 15, 18)
plot_map_one("pdf", file.path(out_dir, "iqtree_major_clade_sample_map_three_clade_coastal.pdf"))
plot_map_one("png", file.path(out_dir, "iqtree_major_clade_sample_map_three_clade_coastal.png"))

write.table(
  plot_meta[, intersect(
    c("BAM", "PopCode", "Long", "Lat", "iqtree_topology_group", "iqtree_major_clade",
      "iqtree_three_clade", "final_classification", "previous_final_classification",
      "contamination_status", "guttatus_exclusion_reason"),
    names(plot_meta)
  )],
  file.path(out_dir, "iqtree_three_clade_coastal_assignments.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  population_points[order(population_points$clade, population_points$Lat, population_points$Long), ],
  file.path(out_dir, "iqtree_three_clade_coastal_population_labels.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  as.data.frame(table(plot_meta$iqtree_three_clade)),
  file.path(out_dir, "iqtree_three_clade_coastal_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  data.frame(
    coastal_node = coastal_node,
    n_anchor_tips = length(coastal_anchor_tips),
    n_coastal_tips = length(coastal_tips),
    n_removed_contamination_tips = length(contamination_tips),
    n_plotted_guttatus_tips = nrow(plot_meta),
    pruned_tree_file = pruned_tree_file,
    anchor_populations = paste(coastal_anchor_populations, collapse = ","),
    stringsAsFactors = FALSE
  ),
  file.path(out_dir, "iqtree_three_clade_coastal_mrca_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(table(plot_meta$iqtree_three_clade))
print(read.delim(file.path(out_dir, "iqtree_three_clade_coastal_mrca_summary.tsv")))
