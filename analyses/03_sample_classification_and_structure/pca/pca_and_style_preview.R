# (1) New 662-sample PCA (plink2 --pca 10 on the fastmixture panel: 120,365 fourfold
# LD-pruned SNPs; the five known contaminants removed; pca/guttatus_662_4fold_ldpruned.*). Variance explained = eigenvalue / trace
# of the plink2 GRM. (2) Style preview of the shared palette (style/ch4_palette.R).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; D <- file.path(F, "paper_figures_plosbio_20261204")
source(file.path(D, "style/ch4_palette.R"))
ev <- read.delim(file.path(D, "pca/guttatus_662_4fold_ldpruned.eigenvec"), check.names = FALSE); names(ev)[1:2] <- c("FID", "IID")
val <- scan(file.path(D, "pca/guttatus_662_4fold_ldpruned.eigenval"), quiet = TRUE)
tr <- as.numeric(readLines(file.path(D, "pca/grm_trace.txt"))); pct <- 100 * val / tr
meta <- read.delim(file.path(F, "population_structure/tess3_k3_fastmixture_comparison_20261108/inputs/samples_in_genotype_order.tsv"))
six <- read.delim(file.path(F, "selection_scans/sample_crosstype_audit_20261203/results/six_group_sample_crosstype.tsv"))
gl <- c(north_anc_node672 = "North anc", north_der_node968 = "North der", south_anc_node1145_noSCH = "South anc",
        south_der_node1194 = "South der", coast_anc_node997 = "Coast anc", coast_der_node1057 = "Coast der")
ev$clade <- c(northern = "North", southern = "South", coastal = "Coast")[meta$iqtree_three_clade[match(ev$IID, meta$IID)]]
ev$group <- gl[six$group[match(ev$IID, six$BAM)]]
stopifnot(nrow(ev) == 662, !any(is.na(ev$clade)), sum(!is.na(ev$group)) == 131)
write.table(ev, file.path(D, "pca/pca_662_with_groups.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
bg <- ev[is.na(ev$group), ]; fg <- ev[!is.na(ev$group), ]; fg$group <- factor(fg$group, levels = GROUP_ORDER)
pc <- function(a, b) {
  ggplot() + geom_point(data = bg, aes(.data[[a]], .data[[b]], colour = clade), size = 1, alpha = 0.35) +
    scale_colour_manual(values = CLADE, name = "Clade (all 662)") + ggnewscale::new_scale_colour() +
    geom_point(data = fg, aes(.data[[a]], .data[[b]], colour = group, shape = group, fill = group), size = 2.2, stroke = 0.7) +
    scale_colour_manual(values = GROUP, name = "Focal group") + scale_shape_manual(values = setNames(group_shape(GROUP_ORDER), GROUP_ORDER), name = "Focal group") +
    scale_fill_manual(values = setNames(group_fill(GROUP_ORDER), GROUP_ORDER), name = "Focal group") +
    labs(x = sprintf("%s (%.1f%%)", a, pct[as.integer(sub("PC", "", a))]), y = sprintf("%s (%.1f%%)", b, pct[as.integer(sub("PC", "", b))])) + theme_ch4()
}
p <- (pc("PC1", "PC2") | pc("PC3", "PC4")) + plot_layout(guides = "collect")
ggsave(file.path(D, "pca/PCA_662_six_groups.png"), p, width = 7.5, height = 3.4, dpi = 600, device = agg_png, bg = "white")
ggsave(file.path(D, "pca/PCA_662_six_groups.pdf"), p, width = 7.5, height = 3.4, device = grDevices::cairo_pdf)
# style preview
sw <- function(v, title) { d <- data.frame(n = factor(names(v), levels = names(v)), c = unname(v))
  ggplot(d, aes(n, 1, fill = n)) + geom_tile(colour = "grey40", linewidth = 0.2) + scale_fill_manual(values = setNames(d$c, d$n), guide = "none") +
    labs(title = title, x = NULL, y = NULL) + theme_void(base_size = 8) + theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7), plot.title = element_text(face = "bold", size = 8)) }
lin <- data.frame(x = rep(1:10, 6), g = rep(GROUP_ORDER, each = 10)); lin$y <- rep(6:1, each = 10) + 0.1 * lin$x
lin$lt <- ifelse(grepl("der", lin$g), "der", "anc"); lin$g <- factor(lin$g, levels = GROUP_ORDER)
pl <- ggplot(lin, aes(x, y, colour = g, linetype = lt)) + geom_line(linewidth = 0.8) +
  geom_point(data = lin[lin$x == 10, ], aes(shape = g, fill = g), size = 2.5, stroke = 0.8) +
  scale_colour_manual(values = GROUP, name = NULL) + scale_linetype_manual(values = LINETYPE, guide = "none") +
  scale_shape_manual(values = setNames(group_shape(GROUP_ORDER), GROUP_ORDER), name = NULL) + scale_fill_manual(values = setNames(group_fill(GROUP_ORDER), GROUP_ORDER), name = NULL) +
  labs(title = "Groups: anc dark / solid / filled; der light / dashed / open") + theme_void(base_size = 8) + theme(plot.title = element_text(face = "bold", size = 8))
s <- (sw(CLADE, "Clades and ancestry components") | sw(SWEEP, "Sweep type") | sw(METHOD, "Method")) / (sw(SPECIES, "Species") | sw(ORIGIN, "Allele origin (SLiM)")) / pl + plot_layout(heights = c(1, 1, 2.2))
ggsave(file.path(D, "style/style_preview.png"), s, width = 7.5, height = 5, dpi = 300, device = agg_png, bg = "white")
