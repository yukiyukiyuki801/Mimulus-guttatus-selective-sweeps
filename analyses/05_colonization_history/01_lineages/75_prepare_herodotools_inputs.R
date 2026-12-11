#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
})

base_dir <- "/home/ps2327/ycga_work/mimulus/ch4"
tree_file <- file.path(base_dir, "iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree")
sample_lineage_file <- file.path(base_dir, "iqtree_plus_porch/clade_annotation/herodotools_lineages/iqtree_herodotools_sample_lineage_annotation.tsv")
out_dir <- file.path(base_dir, "herodotools")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tree <- read.tree(tree_file)
meta <- read.delim(sample_lineage_file, stringsAsFactors = FALSE, check.names = FALSE)
meta$Long <- as.numeric(meta$Long)
meta$Lat <- as.numeric(meta$Lat)

needed <- c("BAM", "PopCode", "Long", "Lat", "lineage_clade", "broad_clade")
missing <- setdiff(needed, names(meta))
if (length(missing) > 0) {
  stop("Lineage annotation is missing columns: ", paste(missing, collapse = ", "))
}

if (any(!meta$BAM %in% tree$tip.label)) {
  stop("Some lineage annotation BAMs are missing from the pruned tree")
}

lineages <- sort(unique(meta$lineage_clade))
localities <- sort(unique(meta$PopCode))

W <- matrix(
  0L,
  nrow = length(localities),
  ncol = length(lineages),
  dimnames = list(localities, lineages)
)

for (i in seq_len(nrow(meta))) {
  W[meta$PopCode[i], meta$lineage_clade[i]] <- 1L
}

locality_coords <- aggregate(cbind(Long, Lat) ~ PopCode, data = meta, FUN = median)
locality_counts <- aggregate(BAM ~ PopCode, data = meta, FUN = length)
names(locality_counts)[2] <- "n_samples"
locality_lineage_counts <- data.frame(
  PopCode = rownames(W),
  n_lineages = rowSums(W),
  stringsAsFactors = FALSE
)
locality_table <- merge(locality_coords, locality_counts, by = "PopCode", all = TRUE)
locality_table <- merge(locality_table, locality_lineage_counts, by = "PopCode", all = TRUE)
locality_table <- locality_table[match(rownames(W), locality_table$PopCode), , drop = FALSE]

lineage_summary <- aggregate(
  cbind(Long, Lat) ~ lineage_clade + broad_clade,
  data = meta,
  FUN = median
)
lineage_counts <- aggregate(BAM ~ lineage_clade, data = meta, FUN = length)
names(lineage_counts)[2] <- "n_samples"
lineage_pops <- aggregate(PopCode ~ lineage_clade, data = meta, FUN = function(x) length(unique(x)))
names(lineage_pops)[2] <- "n_populations"
lineage_summary <- merge(lineage_summary, lineage_counts, by = "lineage_clade", all = TRUE)
lineage_summary <- merge(lineage_summary, lineage_pops, by = "lineage_clade", all = TRUE)

choose_representative <- function(x) {
  cx <- median(x$Long, na.rm = TRUE)
  cy <- median(x$Lat, na.rm = TRUE)
  d <- (x$Long - cx)^2 + (x$Lat - cy)^2
  x$BAM[which.min(d)]
}

rep_table <- do.call(
  rbind,
  lapply(split(meta, meta$lineage_clade), function(x) {
    data.frame(
      lineage_clade = x$lineage_clade[1],
      representative_BAM = choose_representative(x),
      broad_clade = x$broad_clade[1],
      n_samples = nrow(x),
      stringsAsFactors = FALSE
    )
  })
)
rep_table <- rep_table[match(lineages, rep_table$lineage_clade), , drop = FALSE]

rep_tree <- drop.tip(tree, setdiff(tree$tip.label, rep_table$representative_BAM))
rep_tree$tip.label <- rep_table$lineage_clade[match(rep_tree$tip.label, rep_table$representative_BAM)]
rep_tree <- keep.tip(rep_tree, lineages)
rep_tree <- ladderize(rep_tree)

grafen_tree <- compute.brlen(rep_tree, method = "Grafen")

write.table(W, file.path(out_dir, "locality_by_lineage_presence_absence.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)
write.csv(W, file.path(out_dir, "locality_by_lineage_presence_absence.csv"), quote = FALSE)
write.table(locality_table, file.path(out_dir, "locality_coordinates_and_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(lineage_summary, file.path(out_dir, "lineage_coordinates_and_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(rep_table, file.path(out_dir, "lineage_tree_representative_tips.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.tree(rep_tree, file.path(out_dir, "lineage_tree_23tip_representative_iqtree_lengths.tre"))
write.tree(grafen_tree, file.path(out_dir, "lineage_tree_23tip_grafen_topology_lengths.tre"))

qc <- data.frame(
  metric = c(
    "n_samples",
    "n_localities",
    "n_lineages",
    "n_locality_lineage_presences",
    "n_multilineage_localities",
    "representative_tree_tips"
  ),
  value = c(
    nrow(meta),
    nrow(W),
    ncol(W),
    sum(W),
    sum(rowSums(W) > 1),
    length(rep_tree$tip.label)
  )
)
write.table(qc, file.path(out_dir, "herodotools_input_qc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

print(qc)
cat("Wrote Herodotools inputs to:", out_dir, "\n")
