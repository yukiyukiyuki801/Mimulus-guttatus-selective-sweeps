#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
})

base_dir <- Sys.getenv("CH4_BASE_DIR", "/home/ps2327/ycga_work/mimulus/ch4")
tree_file <- file.path(
  base_dir,
  "iqtree_plus_porch",
  "guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree"
)
assignment_file <- file.path(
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
  "selection_full_tree_nodes"
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tree <- read.tree(tree_file)
assignment <- read.delim(assignment_file, stringsAsFactors = FALSE, check.names = FALSE)
needed <- c("BAM", "PopCode", "iqtree_three_clade", "final_classification")
missing_cols <- setdiff(needed, names(assignment))
if (length(missing_cols) > 0) {
  stop("Missing columns in assignment file: ", paste(missing_cols, collapse = ", "))
}

if (!"Porch" %in% tree$tip.label) {
  stop("Porch tip is missing from the tree")
}

pal <- c(
  southern = "#D55E00",
  coastal = "#009E73",
  northern = "#0072B2",
  Porch_outgroup = "#222222",
  unassigned = "#999999"
)

tip_meta <- data.frame(
  BAM = tree$tip.label,
  PopCode = tree$tip.label,
  iqtree_three_clade = "unassigned",
  stringsAsFactors = FALSE
)
idx <- match(tip_meta$BAM, assignment$BAM)
has_meta <- !is.na(idx)
tip_meta$PopCode[has_meta] <- assignment$PopCode[idx[has_meta]]
tip_meta$iqtree_three_clade[has_meta] <- assignment$iqtree_three_clade[idx[has_meta]]
tip_meta$PopCode[tip_meta$BAM == "Porch"] <- "Porch"
tip_meta$iqtree_three_clade[tip_meta$BAM == "Porch"] <- "Porch_outgroup"
tip_meta$PopCode[is.na(tip_meta$PopCode) | tip_meta$PopCode == ""] <-
  tip_meta$BAM[is.na(tip_meta$PopCode) | tip_meta$PopCode == ""]

tip_meta$color <- pal[tip_meta$iqtree_three_clade]
tip_meta$color[is.na(tip_meta$color)] <- pal["unassigned"]
tip_colors <- tip_meta$color
names(tip_colors) <- tip_meta$BAM

children_of <- function(tr, node) {
  tr$edge[tr$edge[, 1] == node, 2]
}

desc_tips <- function(tr, node) {
  ntip <- length(tr$tip.label)
  if (node <= ntip) return(tr$tip.label[node])
  kids <- children_of(tr, node)
  unlist(lapply(kids, desc_tips, tr = tr), use.names = FALSE)
}

node_ids <- (length(tree$tip.label) + 1):(length(tree$tip.label) + tree$Nnode)
node_summary <- do.call(rbind, lapply(node_ids, function(node) {
  tips <- desc_tips(tree, node)
  meta <- tip_meta[match(tips, tip_meta$BAM), , drop = FALSE]
  tab <- table(meta$iqtree_three_clade, useNA = "no")
  data.frame(
    node = node,
    n_tips_total = length(tips),
    n_guttatus_tips = sum(tips != "Porch"),
    southern = if ("southern" %in% names(tab)) as.integer(tab[["southern"]]) else 0L,
    coastal = if ("coastal" %in% names(tab)) as.integer(tab[["coastal"]]) else 0L,
    northern = if ("northern" %in% names(tab)) as.integer(tab[["northern"]]) else 0L,
    porch = if ("Porch_outgroup" %in% names(tab)) as.integer(tab[["Porch_outgroup"]]) else 0L,
    example_popcodes = paste(head(sort(unique(meta$PopCode)), 20), collapse = ";"),
    descendant_tips = paste(tips, collapse = ";"),
    stringsAsFactors = FALSE
  )
}))
write.table(
  node_summary,
  file.path(out_dir, "iqtree_662_full_internal_node_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

terminal <- tree$edge[, 2] <= length(tree$tip.label)
edge_cols <- rep("#BDBDBD", nrow(tree$edge))
edge_widths <- rep(0.28, nrow(tree$edge))
terminal_tips <- tree$tip.label[tree$edge[terminal, 2]]
edge_cols[terminal] <- tip_colors[terminal_tips]
edge_widths[terminal] <- 0.55

draw_tree <- function(label_mode = c("popcode", "bam")) {
  label_mode <- match.arg(label_mode)
  labels <- if (label_mode == "popcode") tip_meta$PopCode else tip_meta$BAM
  labels[is.na(labels)] <- tree$tip.label[is.na(labels)]
  par(mar = c(2, 1.5, 3.5, if (label_mode == "popcode") 7.5 else 17), xpd = NA)
  plot.phylo(
    tree,
    type = "phylogram",
    direction = "rightwards",
    show.tip.label = FALSE,
    edge.color = edge_cols,
    edge.width = edge_widths,
    no.margin = FALSE
  )
  lp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  ntip <- length(tree$tip.label)
  text(
    lp$xx[seq_len(ntip)] + if (label_mode == "popcode") 0.003 else 0.006,
    lp$yy[seq_len(ntip)],
    labels = labels,
    pos = 4,
    cex = if (label_mode == "popcode") 0.23 else 0.13,
    col = tip_colors[tree$tip.label],
    xpd = NA
  )
  points(
    lp$xx[seq_len(ntip)],
    lp$yy[seq_len(ntip)],
    pch = 16,
    col = tip_colors[tree$tip.label],
    cex = 0.18
  )
  nodelabels(
    text = node_ids,
    node = node_ids,
    frame = "none",
    cex = 0.16,
    adj = c(1.2, -0.2),
    col = "#111111"
  )
  legend(
    "topleft",
    legend = c("southern", "coastal", "northern", "Porch"),
    col = pal[c("southern", "coastal", "northern", "Porch_outgroup")],
    pch = 16,
    bty = "n",
    cex = 0.72
  )
  title(
    main = paste0(
      "Full 662-sample IQ-TREE with all internal node numbers (",
      if (label_mode == "popcode") "PopCode tip labels" else "BAM tip labels",
      ")"
    ),
    cex.main = 0.95,
    line = 1.5
  )
  mtext(
    paste0(
      "Tips: ", length(tree$tip.label), " including Porch; internal nodes: ",
      tree$Nnode, ". Use the node summary TSV to inspect descendants."
    ),
    side = 3,
    line = 0.2,
    cex = 0.65,
    col = "#444444"
  )
}

pdf_pop <- file.path(out_dir, "iqtree_662_full_tree_all_node_numbers_popcode_labels.pdf")
png_pop <- file.path(out_dir, "iqtree_662_full_tree_all_node_numbers_popcode_labels.png")
pdf_bam <- file.path(out_dir, "iqtree_662_full_tree_all_node_numbers_bam_labels.pdf")

pdf(pdf_pop, width = 18, height = 42, useDingbats = FALSE)
draw_tree("popcode")
dev.off()

png(png_pop, width = 18, height = 42, units = "in", res = 250)
draw_tree("popcode")
dev.off()

pdf(pdf_bam, width = 36, height = 42, useDingbats = FALSE)
draw_tree("bam")
dev.off()

message("Wrote: ", pdf_pop)
message("Wrote: ", png_pop)
message("Wrote: ", pdf_bam)
message("Wrote node summary table in: ", out_dir)
