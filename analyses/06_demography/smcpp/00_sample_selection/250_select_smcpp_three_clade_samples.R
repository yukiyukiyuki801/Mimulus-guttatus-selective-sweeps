#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1) args[[1]] else "/home/ps2327/ycga_work/mimulus/ch4"
n_per_clade <- as.integer(Sys.getenv("N_PER_CLADE", "30"))
seed <- as.integer(Sys.getenv("SMCPP_SAMPLE_SEED", "20260617"))

suppressPackageStartupMessages(library(ape))

assignment_file <- file.path(
  base, "iqtree_plus_porch", "clade_annotation", "three_clade_coastal",
  "iqtree_three_clade_coastal_assignments.tsv"
)
tree_file <- file.path(
  base, "iqtree_plus_porch",
  "guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree"
)
out_dir <- file.path(base, "smcpp_runs/smcpp_three_clade_per_chr", "samples")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

anno <- read.delim(assignment_file, stringsAsFactors = FALSE, check.names = FALSE)
tree <- read.tree(tree_file)
required <- c("BAM", "PopCode", "Long", "Lat", "iqtree_three_clade", "final_classification")
missing_cols <- setdiff(required, names(anno))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

clades <- c("southern", "northern", "coastal")
anno <- anno[
  anno$final_classification == "guttatus" &
    anno$iqtree_three_clade %in% clades &
    anno$BAM %in% tree$tip.label,
  ,
  drop = FALSE
]
anno <- anno[!duplicated(anno$BAM), , drop = FALSE]
anno$PopCode[is.na(anno$PopCode) | anno$PopCode == ""] <- "unknown"
set.seed(seed)

descendant_tips <- function(phy, node) {
  if (node <= length(phy$tip.label)) return(phy$tip.label[node])
  children <- phy$edge[phy$edge[, 1] == node, 2]
  unlist(lapply(children, descendant_tips, phy = phy), use.names = FALSE)
}

split_tip_cluster <- function(phy, tips) {
  if (length(tips) <= 1) return(list(tips))
  sub_phy <- keep.tip(phy, tips)
  root <- length(sub_phy$tip.label) + 1
  children <- sub_phy$edge[sub_phy$edge[, 1] == root, 2]
  pieces <- lapply(children, descendant_tips, phy = sub_phy)
  pieces <- pieces[lengths(pieces) > 0]
  if (length(pieces) < 2) list(tips) else pieces
}

make_topology_clusters <- function(phy, tips, k) {
  clusters <- list(tips)
  while (length(clusters) < k) {
    splittable <- which(lengths(clusters) > 1)
    if (length(splittable) == 0) break
    idx <- splittable[which.max(lengths(clusters)[splittable])]
    pieces <- split_tip_cluster(phy, clusters[[idx]])
    if (length(pieces) < 2) break
    clusters <- append(clusters[-idx], pieces)
  }
  if (length(clusters) != k) {
    stop("Could only form ", length(clusters), " topology clusters; requested ", k)
  }
  clusters
}

select_clade <- function(clade) {
  x <- anno[anno$iqtree_three_clade == clade, , drop = FALSE]
  if (nrow(x) < n_per_clade) {
    stop(clade, " has only ", nrow(x), " samples; requested ", n_per_clade)
  }
  clusters <- make_topology_clusters(tree, x$BAM, n_per_clade)
  selected <- vector("list", length(clusters))
  used_pop <- character()
  for (i in seq_along(clusters)) {
    candidates <- x[x$BAM %in% clusters[[i]], , drop = FALSE]
    preferred <- candidates[!candidates$PopCode %in% used_pop, , drop = FALSE]
    pool <- if (nrow(preferred) > 0) preferred else candidates
    pick <- pool[sample.int(nrow(pool), 1), , drop = FALSE]
    pick$smcpp_tree_cluster <- i
    pick$smcpp_cluster_size <- length(clusters[[i]])
    pick$smcpp_selection_stage <- if (nrow(preferred) > 0) {
      "topology_subtree_unique_population_if_possible"
    } else {
      "topology_subtree_population_duplicate_unavoidable"
    }
    selected[[i]] <- pick
    used_pop <- c(used_pop, pick$PopCode)
  }
  out <- do.call(rbind, selected)
  out$smcpp_sample_seed <- seed
  out$smcpp_n_per_clade <- n_per_clade
  out$smcpp_sample_method <- "three_clade_topology_split"
  out[order(out$smcpp_tree_cluster, out$PopCode, out$BAM), , drop = FALSE]
}

selected <- do.call(rbind, lapply(clades, select_clade))
prefix <- file.path(
  out_dir,
  sprintf("smcpp_three_clade.topology_split.n%d.seed%d", n_per_clade, seed)
)

for (clade in clades) {
  writeLines(
    selected$BAM[selected$iqtree_three_clade == clade],
    paste0(prefix, ".", clade, ".samples.txt")
  )
}
writeLines(selected$BAM, paste0(prefix, ".all90.samples.txt"))
write.csv(selected, paste0(prefix, ".metadata.csv"), row.names = FALSE, quote = TRUE)

summary <- do.call(rbind, lapply(clades, function(clade) {
  x <- selected[selected$iqtree_three_clade == clade, , drop = FALSE]
  data.frame(
    clade = clade,
    n_samples = nrow(x),
    n_populations = length(unique(x$PopCode)),
    seed = seed,
    n_per_clade_requested = n_per_clade,
    method = "three_clade_topology_split",
    stringsAsFactors = FALSE
  )
}))
write.table(summary, paste0(prefix, ".summary.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
message("Wrote three-clade SMC++ sample files: ", prefix)
