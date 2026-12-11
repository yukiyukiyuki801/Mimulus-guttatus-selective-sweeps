#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
})

tree_file <- "/home/ps2327/ycga_work/mimulus/ch4/iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.contree"
metadata_file <- "/vast/palmer/scratch/coughlan/ps2327/redo_new_vcf_939/939_with_population_names_with_adaptive_5_zone.reclassified.csv"
out_dir <- "/home/ps2327/ycga_work/mimulus/ch4/iqtree_plus_porch/clade_annotation"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tree <- read.tree(tree_file)
metadata <- read.csv(metadata_file, stringsAsFactors = FALSE, check.names = FALSE)

if (!"Porch" %in% tree$tip.label) {
  stop("Porch tip is missing from the rooted tree")
}
if (!all(c("BAM", "Lat", "Long") %in% names(metadata))) {
  stop("Metadata must contain BAM, Lat, and Long columns")
}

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

ingroup_tree <- drop.tip(tree, "Porch")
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

tip_meta <- metadata[match(ingroup_tree$tip.label, metadata$BAM), , drop = FALSE]
tip_meta$Lat <- as.numeric(tip_meta$Lat)
if (any(is.na(tip_meta$BAM))) {
  missing <- ingroup_tree$tip.label[is.na(tip_meta$BAM)]
  stop("Tree tips missing from metadata: ", paste(head(missing, 20), collapse = ", "))
}

mean_lat <- vapply(
  major_tips,
  function(x) mean(tip_meta$Lat[match(x, tip_meta$BAM)], na.rm = TRUE),
  numeric(1)
)
southern_major_tips <- major_tips[[which.min(mean_lat)]]
northern_major_tips <- major_tips[[which.max(mean_lat)]]

assignment <- data.frame(
  BAM = ingroup_tree$tip.label,
  iqtree_topology_group = NA_character_,
  iqtree_major_clade = NA_character_,
  stringsAsFactors = FALSE
)
assignment$iqtree_topology_group[assignment$BAM %in% basal_tips] <- "basal_southern"
assignment$iqtree_major_clade[assignment$BAM %in% basal_tips] <- "southern"
assignment$iqtree_topology_group[assignment$BAM %in% southern_major_tips] <- "major_southern"
assignment$iqtree_major_clade[assignment$BAM %in% southern_major_tips] <- "southern"
assignment$iqtree_topology_group[assignment$BAM %in% northern_major_tips] <- "major_northern"
assignment$iqtree_major_clade[assignment$BAM %in% northern_major_tips] <- "northern"

assignment <- merge(
  assignment,
  metadata[, intersect(c("BAM", "Long", "Lat", "PopCode", "r5_coarse_zone", "final_classification"), names(metadata)), drop = FALSE],
  by = "BAM",
  all.x = TRUE,
  sort = FALSE
)

metadata$iqtree_topology_group <- NA_character_
metadata$iqtree_major_clade <- NA_character_
idx <- match(metadata$BAM, assignment$BAM)
metadata$iqtree_topology_group[!is.na(idx)] <- assignment$iqtree_topology_group[idx[!is.na(idx)]]
metadata$iqtree_major_clade[!is.na(idx)] <- assignment$iqtree_major_clade[idx[!is.na(idx)]]

write.csv(
  metadata,
  file.path(out_dir, "939_with_population_names_with_iqtree_porch_clades.csv"),
  row.names = FALSE,
  quote = TRUE
)
write.table(
  assignment,
  file.path(out_dir, "iqtree_porch_topology_clade_assignments.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

plot_clade_tree <- function(device, file, width, height, res = 180) {
  if (device == "pdf") {
    pdf(file, width = width, height = height, useDingbats = FALSE)
  } else {
    png(file, width = width, height = height, units = "in", res = res)
  }

  full_assignment <- data.frame(
    tip = tree$tip.label,
    clade = "Porch_outgroup",
    stringsAsFactors = FALSE
  )
  full_assignment$clade[full_assignment$tip %in% assignment$BAM] <-
    assignment$iqtree_major_clade[match(full_assignment$tip[full_assignment$tip %in% assignment$BAM], assignment$BAM)]

  pal <- c(southern = "#D95F5F", northern = "#1F78B4", Porch_outgroup = "#222222")
  tip_cols <- pal[full_assignment$clade]
  names(tip_cols) <- full_assignment$tip

  display_order <- c("Porch", basal_tips, southern_major_tips, northern_major_tips)
  plot_tree_original_labels <- rotateConstr(tree, display_order)
  original_tip_order <- plot_tree_original_labels$tip.label
  plot_tree <- plot_tree_original_labels
  pop_labels <- metadata$PopCode[match(plot_tree$tip.label, metadata$BAM)]
  pop_labels[is.na(pop_labels) | pop_labels == ""] <- plot_tree$tip.label[is.na(pop_labels) | pop_labels == ""]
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
  legend("topleft", legend = names(pal), col = pal, pch = 16, bty = "n", cex = 0.85)
  dev.off()
}

plot_clade_tree("pdf", file.path(out_dir, "iqtree_rooted_porch_topology_clades.pdf"), 15, 18)
plot_clade_tree("png", file.path(out_dir, "iqtree_rooted_porch_topology_clades.png"), 15, 18)

plot_clade_fan_tree <- function(device, file, width, height, res = 180) {
  if (device == "pdf") {
    pdf(file, width = width, height = height, useDingbats = FALSE)
  } else {
    png(file, width = width, height = height, units = "in", res = res)
  }

  full_assignment <- data.frame(
    tip = tree$tip.label,
    clade = "Porch_outgroup",
    stringsAsFactors = FALSE
  )
  full_assignment$clade[full_assignment$tip %in% assignment$BAM] <-
    assignment$iqtree_major_clade[match(full_assignment$tip[full_assignment$tip %in% assignment$BAM], assignment$BAM)]

  pal <- c(southern = "#D95F5F", northern = "#1F78B4", Porch_outgroup = "#222222")
  tip_cols <- pal[full_assignment$clade]
  names(tip_cols) <- full_assignment$tip

  display_order <- c("Porch", basal_tips, southern_major_tips, northern_major_tips)
  plot_tree_original_labels <- rotateConstr(tree, display_order)
  original_tip_order <- plot_tree_original_labels$tip.label
  plot_tree <- plot_tree_original_labels
  pop_labels <- metadata$PopCode[match(plot_tree$tip.label, metadata$BAM)]
  pop_labels[is.na(pop_labels) | pop_labels == ""] <- plot_tree$tip.label[is.na(pop_labels) | pop_labels == ""]
  pop_labels[plot_tree$tip.label == "Porch"] <- "Porch"
  plot_tree$tip.label <- pop_labels

  edge_cols <- rep("grey75", nrow(plot_tree$edge))
  terminal <- plot_tree$edge[, 2] <= length(plot_tree$tip.label)
  terminal_original_tips <- original_tip_order[plot_tree$edge[terminal, 2]]
  edge_cols[terminal] <- tip_cols[terminal_original_tips]

  par(mar = c(1, 1, 3, 1))
  plot(
    plot_tree,
    type = "fan",
    show.tip.label = TRUE,
    cex = 0.16,
    edge.color = edge_cols,
    edge.width = 0.45,
    no.margin = TRUE,
    main = "Porch-rooted IQ-TREE circular clade annotation"
  )
  lp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  point_cols <- tip_cols[original_tip_order]
  points(lp$xx[seq_along(plot_tree$tip.label)], lp$yy[seq_along(plot_tree$tip.label)], pch = 16, col = point_cols, cex = 0.22)
  legend("topleft", legend = names(pal), col = pal, pch = 16, bty = "n", cex = 0.85)
  dev.off()
}

plot_clade_fan_tree("pdf", file.path(out_dir, "iqtree_rooted_porch_topology_clades_circular.pdf"), 14, 14)
plot_clade_fan_tree("png", file.path(out_dir, "iqtree_rooted_porch_topology_clades_circular.png"), 14, 14)

sink(file.path(out_dir, "iqtree_porch_topology_clade_summary.txt"))
cat("Input tree:", tree_file, "\n")
cat("Total tree tips:", length(tree$tip.label), "\n")
cat("Porch shown as outgroup in plot: yes\n\n")
cat("Basal ingroup clade assigned to southern:", length(basal_tips), "tips\n")
cat("Major southern clade:", length(southern_major_tips), "tips; mean latitude =", mean_lat[which.min(mean_lat)], "\n")
cat("Major northern clade:", length(northern_major_tips), "tips; mean latitude =", mean_lat[which.max(mean_lat)], "\n\n")
cat("Final major clade counts:\n")
print(table(assignment$iqtree_major_clade))
cat("\nTopology group counts:\n")
print(table(assignment$iqtree_topology_group))
sink()
