#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
})

base_dir <- "/home/ps2327/ycga_work/mimulus/ch4"
tree_file <- file.path(base_dir, "iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree")
assignment_file <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/iqtree_porch_topology_clade_assignments.tsv")
out_dir <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/lineage_picking_nodes")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tree <- read.tree(tree_file)
assignment <- read.delim(assignment_file, stringsAsFactors = FALSE, check.names = FALSE)

needed <- c("BAM", "PopCode", "Lat", "iqtree_three_clade", "final_classification")
missing <- setdiff(needed, names(assignment))
if (length(missing) > 0) {
  stop("Assignment table is missing columns: ", paste(missing, collapse = ", "))
}

assignment$Lat <- as.numeric(assignment$Lat)

children_of <- function(tr, node) {
  tr$edge[tr$edge[, 1] == node, 2]
}

count_named <- function(x, nm) {
  if (nm %in% names(x)) {
    as.integer(x[[nm]])
  } else {
    0L
  }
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
  stop("Porch tip is missing from the pruned tree")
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

mean_lat <- vapply(
  major_tips,
  function(x) mean(assignment$Lat[match(x, assignment$BAM)], na.rm = TRUE),
  numeric(1)
)
southern_major_tips <- major_tips[[which.min(mean_lat)]]
northern_major_tips <- major_tips[[which.max(mean_lat)]]
display_order <- c("Porch", basal_tips, southern_major_tips, northern_major_tips)

plot_tree_original_labels <- rotateConstr(tree, display_order)
original_tip_order <- plot_tree_original_labels$tip.label
plot_tree <- plot_tree_original_labels

pop_labels <- assignment$PopCode[match(plot_tree$tip.label, assignment$BAM)]
pop_labels[is.na(pop_labels) | pop_labels == ""] <-
  plot_tree$tip.label[is.na(pop_labels) | pop_labels == ""]
pop_labels[plot_tree$tip.label == "Porch"] <- "Porch"
plot_tree$tip.label <- pop_labels

pal <- c(
  southern = "#D95F5F",
  northern = "#1F78B4",
  coastal = "#2CA25F",
  Porch_outgroup = "#222222"
)

full_assignment <- data.frame(
  tip = tree$tip.label,
  clade = "Porch_outgroup",
  stringsAsFactors = FALSE
)
ingroup_idx <- full_assignment$tip %in% assignment$BAM
full_assignment$clade[ingroup_idx] <-
  assignment$iqtree_three_clade[match(full_assignment$tip[ingroup_idx], assignment$BAM)]

tip_cols <- pal[full_assignment$clade]
names(tip_cols) <- full_assignment$tip
edge_cols <- rep("grey75", nrow(plot_tree$edge))
terminal <- plot_tree$edge[, 2] <= length(plot_tree$tip.label)
terminal_original_tips <- original_tip_order[plot_tree$edge[terminal, 2]]
edge_cols[terminal] <- tip_cols[terminal_original_tips]

plot_one <- function(device, file, width, height, res = 220) {
  if (device == "pdf") {
    pdf(file, width = width, height = height, useDingbats = FALSE)
  } else {
    png(file, width = width, height = height, units = "in", res = res)
  }

  par(mar = c(2, 2, 3, 6))
  plot(
    plot_tree,
    type = "phylogram",
    show.tip.label = TRUE,
    cex = 0.18,
    label.offset = 0.002,
    edge.color = edge_cols,
    edge.width = 0.45,
    no.margin = TRUE,
    main = "Porch-rooted IQ-TREE with internal node numbers"
  )
  lp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  point_cols <- tip_cols[original_tip_order]
  points(lp$xx[seq_along(plot_tree$tip.label)], lp$yy[seq_along(plot_tree$tip.label)], pch = 16, col = point_cols, cex = 0.25)
  nodelabels(
    text = seq_len(plot_tree$Nnode) + length(plot_tree$tip.label),
    node = seq_len(plot_tree$Nnode) + length(plot_tree$tip.label),
    frame = "none",
    cex = 0.18,
    adj = c(1.15, -0.25),
    col = "grey10"
  )
  legend(
    "topleft",
    legend = c("southern", "northern", "coastal", "Porch_outgroup"),
    col = pal[c("southern", "northern", "coastal", "Porch_outgroup")],
    pch = 16,
    bty = "n",
    cex = 0.85
  )
  dev.off()
}

plot_one("pdf", file.path(out_dir, "iqtree_remove5_three_clade_internal_node_numbers.pdf"), 18, 24)
plot_one("png", file.path(out_dir, "iqtree_remove5_three_clade_internal_node_numbers.png"), 18, 24)

node_ids <- seq_len(tree$Nnode) + length(tree$tip.label)
node_summary <- do.call(
  rbind,
  lapply(node_ids, function(node) {
    tips <- desc_tips(tree, node)
    meta <- assignment[match(tips[tips %in% assignment$BAM], assignment$BAM), , drop = FALSE]
    clade_counts <- table(meta$iqtree_three_clade, useNA = "no")
    data.frame(
      node = node,
      n_tips_total = length(tips),
      n_guttatus_tips = nrow(meta),
      n_populations = length(unique(meta$PopCode[!is.na(meta$PopCode) & meta$PopCode != ""])),
      mean_latitude = if (nrow(meta) > 0) mean(meta$Lat, na.rm = TRUE) else NA_real_,
      min_latitude = if (nrow(meta) > 0) min(meta$Lat, na.rm = TRUE) else NA_real_,
      max_latitude = if (nrow(meta) > 0) max(meta$Lat, na.rm = TRUE) else NA_real_,
      southern = count_named(clade_counts, "southern"),
      northern = count_named(clade_counts, "northern"),
      coastal = count_named(clade_counts, "coastal"),
      example_populations = paste(head(sort(unique(meta$PopCode)), 12), collapse = ";"),
      stringsAsFactors = FALSE
    )
  })
)

node_tip_table <- do.call(
  rbind,
  lapply(node_ids, function(node) {
    tips <- desc_tips(tree, node)
    meta <- assignment[match(tips[tips %in% assignment$BAM], assignment$BAM), , drop = FALSE]
    if (nrow(meta) == 0) {
      return(data.frame(node = node, BAM = tips, PopCode = NA_character_, iqtree_three_clade = NA_character_))
    }
    data.frame(
      node = node,
      BAM = meta$BAM,
      PopCode = meta$PopCode,
      iqtree_three_clade = meta$iqtree_three_clade,
      stringsAsFactors = FALSE
    )
  })
)

write.table(node_summary, file.path(out_dir, "iqtree_remove5_internal_node_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(node_tip_table, file.path(out_dir, "iqtree_remove5_internal_node_descendant_tips.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("Wrote node-numbered tree plots and node tables to:", out_dir, "\n")
cat("Tips:", length(tree$tip.label), " Internal nodes:", tree$Nnode, "\n")
