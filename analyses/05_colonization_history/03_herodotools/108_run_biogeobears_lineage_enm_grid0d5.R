#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(Herodotools)
  library(BioGeoBEARS)
})

base_dir <- Sys.getenv("CH4_BASE_DIR", "/home/ps2327/ycga_work/mimulus/ch4")
run_dir <- Sys.getenv(
  "BIOGEO_HERODOTOOLS_DIR",
  file.path(base_dir, "herodotools", "lineage_enm_current_maxent_min7_no_thin_grid0d5deg")
)
prefix <- Sys.getenv("BIOGEO_HERODOTOOLS_PREFIX", "lineage_enm_current_maxent_min7_no_thin_grid0d5")
min_occupation <- as.numeric(Sys.getenv("BIOGEO_RANGE_MIN_OCCUPATION", "0.25"))

plot_dir <- file.path(run_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

comm_file <- file.path(run_dir, paste0(prefix, "_cell_by_lineage_presence_absence.tsv"))
cell_evoregion_file <- file.path(run_dir, paste0(prefix, "_cell_evoregion_assignments.tsv"))
tree_file <- file.path(run_dir, paste0(prefix, "_18tip_tree_Nlabels.tre"))
sbears_scores_file <- file.path(run_dir, paste0(prefix, "_sbears_node_evoregion_scores.tsv"))

stopifnot(file.exists(comm_file), file.exists(cell_evoregion_file), file.exists(tree_file))

comm <- read.delim(comm_file, check.names = FALSE, row.names = 1)
cell_regions <- read.delim(cell_evoregion_file, check.names = FALSE)
tree <- read.tree(tree_file)

if (!is.binary(tree)) {
  tree <- multi2di(tree, random = FALSE)
}
if (is.null(tree$node.label) || length(tree$node.label) != tree$Nnode) {
  tree$node.label <- paste0("N", (length(tree$tip.label) + 1):(length(tree$tip.label) + tree$Nnode))
}

missing_tips <- setdiff(tree$tip.label, colnames(comm))
extra_comm <- setdiff(colnames(comm), tree$tip.label)
if (length(missing_tips) > 0) {
  stop("Tree tips missing from community matrix: ", paste(missing_tips, collapse = ", "))
}
if (length(extra_comm) > 0) {
  message("Dropping community columns not in tree: ", paste(extra_comm, collapse = ", "))
}
comm <- comm[, tree$tip.label, drop = FALSE]

cell_regions <- cell_regions[match(rownames(comm), cell_regions$grid_cell), , drop = FALSE]
if (any(is.na(cell_regions$evoregion))) {
  stop("Some community rows do not have evoregion assignments.")
}

area_names <- sort(unique(cell_regions$evoregion))
lineage_region_long <- do.call(rbind, lapply(colnames(comm), function(lineage) {
  present <- rownames(comm)[comm[[lineage]] > 0]
  region_counts <- table(factor(cell_regions$evoregion[rownames(comm) %in% present], levels = area_names))
  total <- max(1, length(present))
  data.frame(
    lineage = lineage,
    evoregion = names(region_counts),
    n_cells = as.integer(region_counts),
    total_cells = total,
    occupation_fraction = as.numeric(region_counts) / total,
    stringsAsFactors = FALSE
  )
}))
write.table(
  lineage_region_long,
  file.path(run_dir, "lineage_by_evoregion_occupation_long.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

range_any <- xtabs(n_cells > 0 ~ lineage + evoregion, lineage_region_long)
range_any <- (range_any > 0) * 1
range_threshold <- xtabs(occupation_fraction >= min_occupation ~ lineage + evoregion, lineage_region_long)
range_threshold <- (range_threshold > 0) * 1

for (lineage in rownames(range_threshold)) {
  if (sum(range_threshold[lineage, ]) == 0) {
    sub <- lineage_region_long[lineage_region_long$lineage == lineage, , drop = FALSE]
    best <- sub$evoregion[which.max(sub$occupation_fraction)]
    range_threshold[lineage, best] <- 1
  }
}
range_threshold <- range_threshold[tree$tip.label, area_names, drop = FALSE]
range_any <- range_any[tree$tip.label, area_names, drop = FALSE]

write.table(range_any, file.path(run_dir, "lineage_by_evoregion_range_any_presence.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)
write.table(range_threshold, file.path(run_dir, "lineage_by_evoregion_range_min25pct.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

biogeo_tree_file <- file.path(run_dir, "biogeobears_lineage_enm_grid0d5_tree.tre")
biogeo_range_file <- file.path(run_dir, "biogeobears_lineage_enm_grid0d5_ranges_min25pct.data")
write.tree(tree, biogeo_tree_file)
get_tipranges_to_BioGeoBEARS(
  as.data.frame.matrix(range_threshold),
  filename = biogeo_range_file,
  areanames = area_names
)

max_range_size <- max(rowSums(range_threshold))
message("Running BioGeoBEARS DEC with ", length(tree$tip.label), " tips, ",
        length(area_names), " evoregions, max_range_size=", max_range_size)

bg <- define_BioGeoBEARS_run()
bg$trfn <- np(biogeo_tree_file)
bg$geogfn <- np(biogeo_range_file)
bg$max_range_size <- max_range_size
bg$min_branchlength <- 0.000001
bg$include_null_range <- TRUE
bg$on_NaN_error <- -1e50
bg$speedup <- TRUE
bg$use_optimx <- "GenSA"
bg$num_cores_to_use <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
bg$force_sparse <- FALSE
bg <- readfiles_BioGeoBEARS_run(bg)
bg$return_condlikes_table <- TRUE
bg$calc_TTL_loglike_from_condlikes_table <- TRUE
bg$calc_ancprobs <- TRUE
check_BioGeoBEARS_run(bg)

resDEC <- bears_optim_run(bg)
saveRDS(resDEC, file.path(run_dir, "biogeobears_DEC_min25pct_result.rds"))

dec_summary <- data.frame(
  model = "DEC",
  LnL = get_LnL_from_BioGeoBEARS_results_object(resDEC),
  numparams = sum(resDEC$outputs@params_table$type == "free"),
  max_range_size = max_range_size,
  n_evoregions = length(area_names),
  min_occupation = min_occupation
)
dec_summary$AIC <- -2 * dec_summary$LnL + 2 * dec_summary$numparams
write.table(dec_summary, file.path(run_dir, "biogeobears_DEC_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

node_area <- get_node_range_BioGeoBEARS(
  BioGeoBEARS.data = resDEC,
  phyllip.file = biogeo_range_file,
  tree = tree,
  max.range.size = max_range_size
)
saveRDS(node_area, file.path(run_dir, "biogeobears_DEC_node_ranges.rds"))
write.table(node_area, file.path(run_dir, "biogeobears_DEC_node_ranges.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

area_palette <- setNames(
  hcl.colors(length(area_names), palette = "Dark 3"),
  area_names
)

normalize_rows <- function(x) {
  x <- as.matrix(x)
  x[!is.finite(x)] <- 0
  rs <- rowSums(x)
  keep <- rs > 0
  x[keep, ] <- x[keep, , drop = FALSE] / rs[keep]
  x
}

state_area_matrix <- function(states, areas) {
  mat <- matrix(0, nrow = length(states), ncol = length(areas),
                dimnames = list(NULL, areas))
  for (i in seq_along(states)) {
    state <- states[[i]]
    if (length(state) == 1 && is.na(state)) {
      next
    }
    idx <- as.integer(state) + 1
    idx <- idx[idx >= 1 & idx <= length(areas)]
    mat[i, idx] <- 1
  }
  mat
}

plot_tree_with_pies <- function(tree, pie_matrix, outfile, title, legend_title) {
  internal_nodes <- (length(tree$tip.label) + 1):(length(tree$tip.label) + tree$Nnode)
  node_labels <- tree$node.label
  if (is.null(node_labels) || length(node_labels) != tree$Nnode) {
    node_labels <- paste0("N", internal_nodes)
  }
  pdf(outfile, width = 14, height = 8, useDingbats = FALSE)
  op <- par(no.readonly = TRUE)
  on.exit({
    par(op)
    dev.off()
  }, add = TRUE)
  layout(matrix(c(1, 2), nrow = 1), widths = c(1.15, 1))
  par(mar = c(1, 1, 3, 1))
  plot.phylo(tree, show.tip.label = TRUE, cex = 0.62, no.margin = TRUE,
             main = title, edge.width = 1)
  nodelabels(pie = pie_matrix, piecol = area_palette[colnames(pie_matrix)],
             cex = 0.58, frame = "none")
  legend("topleft", legend = names(area_palette), fill = area_palette,
         title = legend_title, bty = "n", cex = 0.9)
  par(mar = c(1, 1, 3, 1))
  plot.phylo(tree, show.tip.label = TRUE, cex = 0.62, no.margin = TRUE,
             main = "Node labels", edge.width = 1)
  nodelabels(text = node_labels, node = internal_nodes, frame = "circle",
             cex = 0.55, bg = "white")
}

bio_prob <- as.matrix(resDEC$ML_marginal_prob_each_state_at_branch_top_AT_node)
states <- resDEC$inputs$all_geog_states_list_usually_inferred_from_areas_maxareas
if (ncol(bio_prob) != length(states)) {
  stop("BioGeoBEARS state probability columns do not match state list length.")
}
state_area <- state_area_matrix(states, area_names)
internal_rows <- (length(tree$tip.label) + 1):(length(tree$tip.label) + tree$Nnode)
bio_node_area <- bio_prob[internal_rows, , drop = FALSE] %*% state_area
bio_node_area <- normalize_rows(bio_node_area)
rownames(bio_node_area) <- tree$node.label
write.table(
  data.frame(node = rownames(bio_node_area), bio_node_area, check.names = FALSE),
  file.path(run_dir, "biogeobears_DEC_node_evoregion_marginal_probabilities.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

plot_tree_with_pies(
  tree = tree,
  pie_matrix = bio_node_area,
  outfile = file.path(plot_dir, paste0(prefix, "_biogeobears_DEC_node_pies_with_node_tree.pdf")),
  title = "BioGeoBEARS DEC marginal evoregion probabilities",
  legend_title = "Evoregion"
)

if (file.exists(sbears_scores_file)) {
  sbears_scores <- read.delim(sbears_scores_file, check.names = FALSE, row.names = 1)
  sbears_scores <- sbears_scores[tree$node.label, area_names, drop = FALSE]
  sbears_scores <- normalize_rows(sbears_scores)
  write.table(
    data.frame(node = rownames(sbears_scores), sbears_scores, check.names = FALSE),
    file.path(run_dir, paste0(prefix, "_sbears_node_evoregion_normalized_probabilities.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  plot_tree_with_pies(
    tree = tree,
    pie_matrix = as.matrix(sbears_scores),
    outfile = file.path(plot_dir, paste0(prefix, "_sbears_node_pies_with_node_tree.pdf")),
    title = "SBEARS normalized node evoregion scores",
    legend_title = "Evoregion"
  )
}

message("BioGeoBEARS DEC and node-pie plots complete: ", run_dir)
