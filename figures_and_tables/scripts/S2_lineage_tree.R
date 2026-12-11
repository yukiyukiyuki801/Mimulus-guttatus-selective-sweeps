# supplementary figure "Complete sample tree and the 23 lineage units".
# Shows how the 662-sample IQ-TREE was collapsed into the 23 lineage tips used by ENM / Herodotools / BioGeoBEARS / TreeMix / dating.
# Inputs (read-only, /user outputs):
#   iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree  (Porch-rooted, UFBoot node labels)
#   iqtree_plus_porch/clade_annotation/herodotools_lineages/iqtree_herodotools_sample_lineage_annotation.tsv (sample -> lineage; script 73)
#   iqtree_plus_porch/clade_annotation/herodotools_lineages/iqtree_herodotools_lineage_summary.tsv
#   selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv (six focal groups)
# Lineage names: <clade letter>_node<IQ-TREE node number in the Porch-rooted tree>; the lineage = all samples descending from that node.
# S_stony is a single sample (Stony) kept as its own lineage. Porch is drawn on a truncated branch (rooting only).
# Run: module load R/4.4.1-foss-2022b; Rscript software/S2_lineage_tree.R
suppressPackageStartupMessages({library(ggplot2); library(ape); library(ggtree); library(patchwork); library(ragg); library(sf); library(rnaturalearth); library(ggrepel)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R"))
B <- 8
L <- file.path(F, "iqtree_plus_porch/clade_annotation/herodotools_lineages")
tr <- read.tree(file.path(F, "iqtree_plus_porch/guttatus_4fold_ldpruned_plusPorch.rooted_porch.remove5_contamination.contree"))
ann <- read.delim(file.path(L, "iqtree_herodotools_sample_lineage_annotation.tsv"))
summ <- read.delim(file.path(L, "iqtree_herodotools_lineage_summary.tsv"))
pm <- read.delim(file.path(F, "selection_scans/six_focal_groups/samples/final_six_focal_groups.popmap.tsv"), header = FALSE, col.names = c("BAM", "group"))
stopifnot(all(ann$BAM %in% tr$tip.label), nrow(ann) == 662, Ntip(tr) == 663)

# check that each lineage name's node number is the MRCA of its samples in the original (Porch-including) tree
for (i in seq_len(nrow(summ))) if (!is.na(summ$node[i])) {
  tips <- ann$BAM[ann$lineage_clade == summ$lineage_clade[i]]
  stopifnot(getMRCA(tr, tips) == summ$node[i], length(extract.clade(tr, summ$node[i])$tip.label) == length(tips))
}
supp <- setNames(tr$node.label[summ$node - Ntip(tr)], summ$lineage_clade)

# truncate the Porch branch for display
pe <- which(tr$edge[, 2] == which(tr$tip.label == "Porch"))
porch_len <- tr$edge.length[pe]; tr$edge.length[pe] <- 0.02
tr <- ladderize(tr, right = FALSE)

p <- ggtree(tr, linewidth = 0.12, colour = "grey45")
d <- p$data
tipd <- d[d$isTip, c("label", "x", "y")]
tipd$lineage <- ann$lineage_clade[match(tipd$label, ann$BAM)]
tipd$group <- pm$group[match(tipd$label, pm$BAM)]
xmax <- max(tipd$x)
# lineage order along the tree (by mean y) and alternating light / dark shade within clade
lo <- aggregate(y ~ lineage, tipd[!is.na(tipd$lineage), ], function(v) c(min = min(v), max = max(v), mid = mean(range(v))))
lo <- data.frame(lineage = lo$lineage, ymin = lo$y[, "min"], ymax = lo$y[, "max"], mid = lo$y[, "mid"])
lo <- lo[order(lo$mid), ]
lo$clade <- c(N = "North", S = "South", C = "Coast")[substr(lo$lineage, 1, 1)]
lo$k <- ave(seq_len(nrow(lo)), lo$clade, FUN = seq_along)
shade <- function(col, f) { m <- col2rgb(col) / 255; m <- m + (1 - m) * f; rgb(m[1], m[2], m[3]) }
lo$col <- mapply(function(cl, k) if (k %% 2 == 1) CLADE[[cl]] else shade(CLADE[[cl]], 0.5), lo$clade, lo$k)
lcol <- setNames(lo$col, lo$lineage)
lo$n <- summ$n_samples[match(lo$lineage, summ$lineage_clade)]
lo$npop <- summ$n_populations[match(lo$lineage, summ$lineage_clade)]
lo$ufb <- ifelse(is.na(supp[lo$lineage]), "-", sub("\\.00$", "", supp[lo$lineage]))
lo$lab <- sprintf("%s  %d / %d / %s", lo$lineage, lo$n, lo$npop, lo$ufb)
lo$excl <- lo$lineage == "S_node666"
lo$lab[lo$excl] <- paste0(lo$lab[lo$excl], "†")

# colour terminal branches by lineage
d$lineage <- ann$lineage_clade[match(d$label, ann$BAM)]
nodes <- d[!d$isTip & d$node %in% sapply(lo$lineage[lo$lineage != "S_stony"], function(l) getMRCA(tr, ann$BAM[ann$lineage_clade == l])), ]
nodes$lineage <- sapply(nodes$node, function(nd) { t1 <- extract.clade(tr, nd)$tip.label; ann$lineage_clade[match(t1[1], ann$BAM)] })
# colour every branch inside a lineage clade by that lineage (ggtree groupOTU on the tip sets)
grp <- split(ann$BAM, ann$lineage_clade)
p2 <- ggtree(groupOTU(tr, grp, group_name = "inlin"), aes(colour = inlin), linewidth = 0.12)
p2$data$inlin[p2$data$inlin == "0"] <- NA
p <- p2
xb1 <- xmax * 1.015; xb2 <- xmax * 1.045; xg1 <- xmax * 1.055; xg2 <- xmax * 1.08; xt <- xmax * 1.095
gp <- tipd[!is.na(tipd$group), ]
GID <- c("north_anc_node672", "north_der_node968", "south_anc_node1145_noSCH", "south_der_node1194", "coast_anc_node997", "coast_der_node1057")
stopifnot(all(gp$group %in% GID))
pT <- p + scale_colour_manual(values = lcol, na.value = "grey55", guide = "none") +
  geom_point(data = nodes, aes(x = x, y = y), shape = 21, fill = "white", colour = "black", size = 0.9, stroke = 0.35, inherit.aes = FALSE) +
  geom_rect(data = lo, aes(xmin = xb1, xmax = xb2, ymin = ymin - 0.45, ymax = ymax + 0.45), fill = lo$col, colour = NA, inherit.aes = FALSE) +
  geom_tile(data = gp, aes(x = (xg1 + xg2) / 2, y = y, fill = group), width = xg2 - xg1, height = 1.05, inherit.aes = FALSE) +
  scale_fill_manual(values = setNames(unname(GROUP), GID), breaks = GID, labels = names(GROUP), name = "Focal group", guide = guide_legend(ncol = 1)) +
  geom_text(data = lo, aes(x = xt, y = mid, label = lab), colour = ifelse(lo$k %% 2 == 1, lo$col, sapply(lo$clade, function(cl) shade(CLADE[[cl]], 0.25))), hjust = 0, size = B / 2.845, family = "Helvetica", inherit.aes = FALSE) +
  annotate("text", x = 0.021, y = tipd$y[tipd$label == "Porch"] + 6, label = "Porch\n(outgroup, rooting)", lineheight = 0.9, vjust = 0.2,
           hjust = 0, size = B / 2.845, family = "Helvetica") +
  scale_x_continuous(limits = c(0, xmax * 1.62), expand = c(0, 0)) +
  geom_treescale(x = 0.005, y = 40, width = 0.01, fontsize = B / 2.845, linesize = 0.3, offset = 4) +
  theme(legend.position = "inside", legend.position.inside = c(0.12, 0.93), legend.text = element_text(size = B, family = "Helvetica"), legend.title = element_text(size = B, family = "Helvetica"),
        legend.key.size = unit(0.25, "cm"), legend.background = element_blank(), plot.margin = margin(2, 2, 2, 2))
# group column header
pT <- pT + annotate("text", x = xt, y = max(tipd$y) + 7, label = "Lineage   n samples / n sites / UFBoot", hjust = 0, size = B / 2.845, family = "Helvetica", fontface = "bold") +
  annotate("text", x = (xb1 + xg2) / 2, y = max(tipd$y) + 7, label = "L  F", size = B / 2.845, family = "Helvetica", fontface = "bold") +
  scale_y_continuous(limits = c(0, max(tipd$y) + 10), expand = c(0.003, 0.003))

write.table(lo[, c("lineage", "clade", "n", "npop", "ufb", "excl")], file.path(O, "results/S_lineage_tree_lineages.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

ggsave(file.path(O, "figures/S2_Fig_lineage_tree.png"), pT, width = 7.5, height = 8.75, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/S2_Fig_lineage_tree.pdf"), pT, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("done\n")
