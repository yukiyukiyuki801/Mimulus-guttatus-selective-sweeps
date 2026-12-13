# S6 Fig "Clade trees projected onto sampling sites, with core and frontier groups".
# Re-draws the user's existing phytools phylo.to.map plot (scripts/49_plot_phytools_major_clades_separate.R, same tree,
# same calls) for the paper: one panel per clade, the five basal southern samples (S_node666, TCR / BDR; outgroup-like
# lineage excluded from dating and BioGeoBEARS) removed from the South panel, and connector lines coloured by focal group.
# Inputs (read-only):
#   iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree
#   iqtree_plus_porch/clade_annotation/three_clade_coastal/iqtree_three_clade_coastal_assignments.tsv
#   iqtree_plus_porch/clade_annotation/herodotools_lineages/iqtree_herodotools_sample_lineage_annotation.tsv (S_node666 members)
#   selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv
# Run: module load R/4.4.1-foss-2022b; Rscript software/S6_phylo_to_map.R
suppressPackageStartupMessages({library(ape); library(phytools); library(maps)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
source(file.path(O, "style/ch4_palette.R"))
tr <- drop.tip(read.tree(file.path(F, "iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree")), "Porch")
a <- read.delim(file.path(F, "iqtree_plus_porch/clade_annotation/three_clade_coastal/iqtree_three_clade_coastal_assignments.tsv"))
a <- a[a$final_classification == "guttatus" & a$BAM %in% tr$tip.label & !duplicated(a$BAM), ]
ann <- read.delim(file.path(F, "iqtree_plus_porch/clade_annotation/herodotools_lineages/iqtree_herodotools_sample_lineage_annotation.tsv"))
out5 <- ann$BAM[ann$lineage_clade == "S_node666"]; stopifnot(length(out5) == 5, Ntip(tr) == 662, nrow(a) == 662)
pm <- read.delim(file.path(F, "selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv"), header = FALSE, col.names = c("BAM", "g"))
lab <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
         south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
grp <- setNames(lab[pm$g], pm$BAM); stopifnot(!anyNA(grp), sum(names(grp) %in% tr$tip.label) == 131)
xl <- range(a$Long) + c(-1.5, 1.5); yl <- range(a$Lat) + c(-1.5, 1.5)
make <- function(cl) {
  tips <- setdiff(a$BAM[a$iqtree_three_clade == cl], out5)
  t <- keep.tip(tr, tips); t <- rotateConstr(t, rev(t$tip.label))
  xy <- as.matrix(a[match(t$tip.label, a$BAM), c("Lat", "Long")]); colnames(xy) <- c("lat", "long"); rownames(xy) <- t$tip.label
  list(t = t, o = phylo.to.map(t, xy, plot = FALSE, rotate = FALSE, xlim = xl, ylim = yl))
}
cl <- c(North = "northern", South = "southern", Coast = "coastal")
obs <- lapply(cl, make)
stopifnot(Ntip(obs$North$t) == 325, Ntip(obs$South$t) == 224, Ntip(obs$Coast$t) == 108)
draw <- function() {
  layout(matrix(c(1, 2, 3, 4, 4, 4), 2, byrow = TRUE), heights = c(1, 0.13))
  for (k in names(obs)) {
    t <- obs[[k]]$t; g <- grp[t$tip.label]; foc <- !is.na(g)
    col <- ifelse(foc, "transparent", "grey80"); names(col) <- t$tip.label
    # all connectors solid; other plants first, then the six focal groups drawn on top of them (author request, 11 Dec 2026)
    plot(obs[[k]]$o, ftype = "off", lwd = c(0.3, 0.35), lty = "solid", colors = col, cex.points = c(0.25, 0.5), pts = TRUE,
         xlim = xl, ylim = yl, map = "world", mar = c(0.3, 0.3, 1.6, 0.3))
    pp <- get("last_plot.phylo", envir = .PlotPhyloEnv); xy <- obs[[k]]$o$coords
    lo <- if ("long" %in% colnames(xy)) xy[, "long"] else xy[, 2]; la <- if ("lat" %in% colnames(xy)) xy[, "lat"] else xy[, 1]
    for (tp in which(foc)) { r <- match(t$tip.label[tp], rownames(xy))
      lines(c(pp$xx[tp], lo[r]), c(pp$yy[tp], la[r]), col = GROUP[g[tp]], lwd = 0.6) }
    points(lo[foc[match(rownames(xy), t$tip.label)]], la[foc[match(rownames(xy), t$tip.label)]], pch = 21, bg = GROUP[g[match(rownames(xy), t$tip.label)][foc[match(rownames(xy), t$tip.label)]]], cex = 0.55, lwd = 0.3)
    title(sprintf("%s clade (%d plants)", k, Ntip(t)), line = 0.3, cex.main = 1, font.main = 2)
    mtext(c(North = "A", South = "B", Coast = "C")[[k]], side = 3, line = 0.3, adj = 0, font = 2, cex = 1.1)
  }
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("center", legend = c(GROUP_ORDER, "Other plants"), col = c(GROUP, "grey80"), lwd = 2, ncol = 7, bty = "n", cex = 0.95,
         x.intersp = 0.5, text.width = NA)
}
png(file.path(O, "figures/S6_Fig_phylo_to_map.png"), width = 7.5, height = 2.75, units = "in", res = 400, pointsize = 8); draw(); invisible(dev.off())
cairo_pdf(file.path(O, "figures/S6_Fig_phylo_to_map.pdf"), width = 7.5, height = 2.75, pointsize = 8); draw(); invisible(dev.off())
cat("focal plants per panel:", sapply(obs, function(z) sum(z$t$tip.label %in% names(grp))), "\n")
