# six-group comparison figure (plan Fig 2), PLOS Biology width 7.5 in. No Stairway Plot (user).
# A  SMC++ Ne through time, six groups (final fits; smcpp_hierarchical_subsampled_20261117), log-log, anc solid / der dashed.
# B  LD decay on log distance with the 50% and 90% decay points (ld_decay_figure_20261124, latest version).
# C  pi and D Tajima's D over 25-kb primary-pass windows (window_stats_25kb_callable30_20261108).
# E  genome-wide heterozygosity per individual; F ROH Mb per individual by length class, without selfed G2+ lines (all plants in supporting) (selfing_sensitivity_diversity_roh_20261204).
# G  genetic load per individual: derived deleterious (SIFT <= 0.05) and LoF dosage / synonymous, est-sfs weighted, SNPable-masked.
# Selfed G2+ plants are open symbols in E-G. Stars: anc vs der within clade (results/six_group_anc_der_tests.tsv, all plants;
# pi / Tajima's D: Wilcoxon signed-rank on paired 1-Mb block means; per-individual stats: Mann-Whitney U). FSC model panel dropped (user).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204"); S <- file.path(F, "selection_scans")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R"))   # >= 8 pt text (8 Dec 2026)
B <- 8
small <- small8
gl <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
        south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
gfac <- function(x) factor(to_cf(x), levels = GROUP_ORDER)
xg <- theme(axis.text.x = element_text(angle = 40, hjust = 1))
TS <- read.delim(file.path(O, "results/six_group_anc_der_tests.tsv")); TS <- TS[TS$set == "all", ]
star <- function(stat, y, facet = NULL) {   # bracket between anc (x = 1, 3, 5) and der (x = 2, 4, 6) with the test result
  t <- TS[TS$statistic == stat, ]; i <- match(t$clade, c("North", "South", "Coast"))
  d <- data.frame(x = 2 * i - 1, xend = 2 * i, y = y, lab = t$sig)
  if (!is.null(facet)) d[[names(facet)]] <- facet[[1]]
  list(geom_segment(data = d, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.25),
       geom_text(data = d, aes(x = (x + xend) / 2, y = y, label = lab), inherit.aes = FALSE, vjust = -0.3, size = TXT))
}
G2 <- c("G2", "G3", "G4", "G5", "G6", "G7", "Inbred", "Selfed G2+ (old lab line)")
ct <- read.delim(file.path(S, "sample_crosstype_audit_20261203/results/six_group_sample_crosstype.tsv"))
selfed <- setNames(ct$cross_type %in% G2, ct$BAM)
SH <- scale_shape_manual(values = c(Other = 16, "Selfed G2+ line" = 1), labels = c(Other = "Field, crossed or G1", "Selfed G2+ line" = "Selfed G2+ line"), name = NULL)

# ---- A: SMC++ ----
sm <- read.delim(gzfile(file.path(F, "smcpp_runs/smcpp_hierarchical_subsampled_20261117/results/comparison_source_six_groups.tsv.gz")))
sm$g <- gfac(paste(c(north = "North", south = "South", coast = "Coast")[sub("_.*", "", sm$dataset)], sub(".*_", "", sm$dataset)))
sm$lin <- sub(".* ", "", sm$g); sm <- sm[sm$year > 0, ]
pA <- ggplot(sm, aes(year, Ne, colour = g, linetype = lin)) + geom_step(linewidth = 0.55) +
  scale_colour_manual(values = GROUP, name = NULL) + scale_linetype_manual(values = LINETYPE, guide = "none") +
  scale_x_log10(breaks = 10^(2:6), labels = c("100", "1k", "10k", "100k", "1M")) + scale_y_log10(breaks = 10^(3:8), labels = c("1k", "10k", "100k", "1M", "10M", "100M")) +
  labs(x = "Years ago (log)", y = "Ne (SMC++, log)") + theme_ch4(B) + small + theme(panel.grid.major = element_line(colour = "grey92", linewidth = 0.25), legend.position = "none")

# ---- B: LD decay (log distance, 50% / 90% decay points) ----
ld <- read.delim(file.path(S, "ld_decay_figure_20261124/results/LD_decay_500bp_bins.tsv")); ld$g <- gfac(gl[ld$group_id]); ld$lin <- sub(".* ", "", ld$g)
dk <- read.delim(file.path(S, "ld_decay_figure_20261124/results/LD_decay_distances.tsv")); dk$g <- gfac(gl[dk$group])
dp <- rbind(data.frame(g = dk$g, decay = "50% decay", kb = dk$decay50_kb, r2 = dk$decay50_r2), data.frame(g = dk$g, decay = "90% decay", kb = dk$decay90_kb, r2 = dk$decay90_r2))
pB <- ggplot(ld, aes(distance_kb, r2, colour = g)) + geom_line(aes(linetype = lin), linewidth = 0.5) +
  geom_point(data = dp, aes(kb, r2, shape = decay), fill = "white", size = 1.6, stroke = 0.6) +
  scale_colour_manual(values = GROUP, name = NULL) + scale_linetype_manual(values = LINETYPE, guide = "none") +
  scale_shape_manual(values = c("50% decay" = 21, "90% decay" = 24), name = NULL) +
  guides(colour = guide_legend(order = 1, ncol = 2, override.aes = list(linetype = rep(c("solid", "dashed"), 3), shape = NA)), shape = guide_legend(order = 2, override.aes = list(colour = "grey30"))) +
  scale_x_log10(breaks = c(0.5, 1, 5, 10, 50, 100, 300), labels = c("0.5", "1", "5", "10", "50", "100", "300")) +
  labs(x = "Distance between SNPs (kb, log)", y = "LD (r\u00b2)") + theme_ch4(B) + small +
  theme(legend.position = c(0.99, 0.99), legend.justification = c(1, 1), legend.background = element_blank(), legend.box = "vertical",
        legend.box.just = "right", legend.spacing.y = unit(1, "pt"), legend.key.width = unit(0.5, "cm"), legend.key.height = unit(0.3, "cm"))

# ---- C, D: pi and Tajima's D ----
ws <- read.delim(gzfile(file.path(S, "window_stats_25kb_callable30_20261108/results/group_stats_25kb.tsv.gz")))
ws <- ws[ws$pass_primary %in% c(TRUE, "True") & ws$group %in% names(gl), ]; ws$g <- gfac(gl[ws$group])
vb <- function(y, lab, lim) ggplot(ws, aes(g, .data[[y]], fill = g)) + geom_violin(colour = NA, scale = "width", width = 0.85, alpha = 0.85) +
  geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white", linewidth = 0.25) + scale_fill_manual(values = GROUP, guide = "none") +
  coord_cartesian(ylim = lim) + labs(x = NULL, y = lab) + theme_ch4(B) + small + xg
pC <- vb("pi", "pi (25-kb windows)", c(0, 0.042)) + star("pi", 0.037)
pD <- vb("tajimas_d", "Tajima's D (25-kb windows)", c(-2.5, 3.6)) + star("tajimas_d", 3.0)

# ---- E, F: heterozygosity and ROH per individual ----
hi <- read.delim(file.path(S, "selfing_sensitivity_diversity_roh_20261204/results/roh_het_per_individual.tsv"))
hi <- hi[hi$callset == "existing_MAF_on_131", ]; hi$g <- gfac(gl[hi$group]); hi$self <- ifelse(selfed[hi$BAM] %in% TRUE, "Selfed G2+ line", "Other")
ind <- function(y, lab, ymax) ggplot(hi, aes(g, .data[[y]], colour = g)) + geom_boxplot(width = 0.5, outlier.shape = NA, colour = "grey60", linewidth = 0.25) +
  geom_jitter(aes(shape = self), width = 0.15, size = 0.9, stroke = 0.4, height = 0) + scale_colour_manual(values = GROUP, guide = "none") + SH +
  coord_cartesian(ylim = c(0, ymax)) + labs(x = NULL, y = lab) + theme_ch4(B) + small + xg
pE <- ind("het_per_called_site", "Heterozygosity\nper called site", 0.025) + star("heterozygosity", 0.0225) + theme(legend.position = "none")
ro <- read.delim(file.path(S, "selfing_sensitivity_diversity_roh_20261204/results/roh_length_bins_by_subset.tsv")); ro <- ro[ro$set == "No G2+", ]
ro$g <- gfac(ro$group); ro$length_bin <- factor(ro$length_bin, levels = rev(c("100-300 kb", "300-500 kb", ">500 kb")))
rt <- aggregate(mb_per_sample ~ g, ro, sum); rn <- setNames(ro$n, ro$g)
TR <- read.delim(file.path(O, "results/six_group_anc_der_tests.tsv")); TR <- TR[TR$statistic == "ROH_total_Mb" & TR$set == "without_G2plus", ]
ri <- match(TR$clade, c("North", "South", "Coast")); ry <- sapply(ri, function(i) max(rt$mb_per_sample[as.integer(rt$g) %in% c(2 * i - 1, 2 * i)])) + 0.15
rs <- data.frame(x = 2 * ri - 1, xend = 2 * ri, y = ry, lab = TR$sig)
pF <- ggplot(ro, aes(g, mb_per_sample, fill = length_bin)) + geom_col(width = 0.72) +
  geom_segment(data = rs, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.25) +
  geom_text(data = rs, aes(x = (x + xend) / 2, y = y, label = lab), inherit.aes = FALSE, vjust = -0.3, size = TXT) +
  geom_text(data = data.frame(g = gfac(names(rn)), n = rn), aes(g, -0.08, label = paste0("n=", n)), inherit.aes = FALSE, size = TXT, colour = "grey35") +
  scale_fill_manual(values = c("100-300 kb" = "grey82", "300-500 kb" = "grey50", ">500 kb" = "grey15"), breaks = c("100-300 kb", "300-500 kb", ">500 kb"), name = "ROH length") +
  scale_y_continuous(limits = c(-0.15, max(ry) + 0.35)) + labs(x = NULL, y = "ROH (Mb per individual)\nwithout selfed G2+ lines") + theme_ch4(B) + small + xg +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(0.25, "cm"))

# ---- G: genetic load per individual ----
lo <- read.delim(file.path(F, "genetic_load_six_focal/sift4g_all_refalt_uniref100/load_estsfs_weighted/tables/six_focal.snpable_masked.sift4g_refalt_estsfs_weighted.per_individual_load_ratios.tsv"))
lo <- lo[lo$category %in% c("deleterious", "lof"), ]; lo$g <- gfac(gl[lo$group]); lo$self <- ifelse(selfed[lo$sample] %in% TRUE, "Selfed G2+ line", "Other")
FL <- c(deleterious = "Deleterious (SIFT <= 0.05)", lof = "Loss of function"); lo$cat <- factor(FL[lo$category], levels = FL)
yb <- data.frame(cat = factor(FL, levels = FL), y = c(0.163, 0.0041), stat = c("load_deleterious", "load_lof"))
st <- do.call(rbind, lapply(seq_len(nrow(yb)), function(k) { t <- TS[TS$statistic == yb$stat[k], ]; i <- match(t$clade, c("North", "South", "Coast"))
  data.frame(cat = yb$cat[k], x = 2 * i - 1, xend = 2 * i, y = yb$y[k], lab = t$sig) }))
pG <- ggplot(lo, aes(g, ratio_to_synonymous, colour = g)) + geom_boxplot(width = 0.5, outlier.shape = NA, colour = "grey60", linewidth = 0.25) +
  geom_jitter(aes(shape = self), width = 0.15, size = 0.8, stroke = 0.4, height = 0) + facet_wrap(~ cat, nrow = 1, scales = "free_y") +
  geom_segment(data = st, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.25) +
  geom_text(data = st, aes(x = (x + xend) / 2, y = y, label = lab), inherit.aes = FALSE, vjust = -0.3, size = TXT) +
  geom_blank(data = transform(st, ratio_to_synonymous = y * 1.025, g = factor(to_cf("North core"), levels = GROUP_ORDER)), aes(g, ratio_to_synonymous), inherit.aes = FALSE) +
  scale_colour_manual(values = GROUP, guide = "none") + SH + labs(x = NULL, y = "Derived alleles / synonymous") + theme_ch4(B) + small + xg +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))

if (!exists("NO_SAVE")) {
W <- function(p) wrap_elements(full = p)
fig <- (((W(pA) | W(pB)) + plot_layout(widths = c(1.45, 1))) / ((W(pC) | W(pD)) + plot_layout(widths = c(1, 1))) /
        ((W(pE) | W(pF)) + plot_layout(widths = c(1, 1))) / W(pG)) + plot_layout(heights = c(1, 1, 0.95, 1)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10), plot.tag.position = c(0, 1.02), plot.margin = margin(10, 2, 2, 2))
ggsave(file.path(O, "figures/Fig2_six_groups.png"), fig, width = 7.5, height = 8.75, dpi = 400, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/Fig2_six_groups.pdf"), fig, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("done\n")
}
