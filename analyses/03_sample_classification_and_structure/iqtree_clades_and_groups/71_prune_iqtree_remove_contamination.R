#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
})

base_dir <- "/home/ps2327/ycga_work/mimulus/ch4"
tree_file <- file.path(base_dir, "iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.contree")
contamination_file <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/iqtree_suspected_contamination_samples.tsv")
out_tree_file <- file.path(base_dir, "iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree")
out_removed_file <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/iqtree_remove5_contamination_removed_tips.tsv")
out_kept_file <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/iqtree_remove5_contamination_kept_tips.txt")

tree <- read.tree(tree_file)
contam <- read.delim(contamination_file, stringsAsFactors = FALSE, check.names = FALSE)

if (!"BAM" %in% names(contam)) {
  stop("Contamination table is missing BAM column: ", contamination_file)
}

remove_tips <- intersect(contam$BAM, tree$tip.label)
missing_tips <- setdiff(contam$BAM, tree$tip.label)
if (length(missing_tips) > 0) {
  warning("Contamination samples not found in tree: ", paste(missing_tips, collapse = ", "))
}
if (length(remove_tips) == 0) {
  stop("No contamination tips found in tree")
}

pruned_tree <- drop.tip(tree, remove_tips)
write.tree(pruned_tree, out_tree_file)

removed <- contam[match(remove_tips, contam$BAM), , drop = FALSE]
write.table(removed, out_removed_file, sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(pruned_tree$tip.label, out_kept_file)

cat("Input tree tips:", length(tree$tip.label), "\n")
cat("Removed contamination tips:", length(remove_tips), "\n")
cat("Output tree tips:", length(pruned_tree$tip.label), "\n")
cat("Wrote:", out_tree_file, "\n")
