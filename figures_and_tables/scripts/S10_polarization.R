# S7 Fig, polarization checks (note 43 P1, P2).
# A Porch vs tilingii ancestral state: agreement among SNPs where tilingii is homozygous for one of the two alleles, by Porch-derived
#   allele frequency in the pair, and at the Q2 sweep markers (P1_porch_vs_tilingii_polarization.tsv).
# B est-sfs 2.04 (model 2) vs the direct Porch calls: Porch-only (A) and tilingii + Porch (B) (P2_estsfs_polarity_comparison.tsv).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
R <- file.path(F, "selection_scans/hardsoft_colonization_hypotheses_20261112/results")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R")); B <- 8
cl <- c(north = "North", south = "South", coast = "Coast")
lev <- c("0-0.1", "0.1-0.5", "0.5-0.9", "0.9-1", "Q2 iSAFE", "Q2 FST")
strat <- function(s) { s <- sub("^Porch-derived freq ", "", s); s <- sub("^Q2 (selection-window )?markers:? ", "Q2 ", s)
  s <- sub("native_default_top1_iSAFE", "iSAFE", s); sub("maximum_Hudson_FST_sensitivity", "FST", s) }
p1 <- read.delim(file.path(R, "P1_porch_vs_tilingii_polarization.tsv")); p1 <- p1[p1$stratum != "all", ]
p1$s <- factor(strat(p1$stratum), levels = lev); p1$pair <- factor(cl[p1$pair], levels = cl)
p1 <- rbind(transform(p1, what = "Agreement among resolved", v = agreement_among_resolved),
            transform(p1, what = "Fraction resolved by tilingii", v = frac_resolved))
pA <- ggplot(p1, aes(s, v, colour = pair, shape = what, group = interaction(pair, what))) +
  geom_line(data = p1[!grepl("Q2", p1$s), ], linewidth = 0.4) + geom_point(size = 1.6) +
  geom_vline(xintercept = 4.5, colour = "grey80", linewidth = 0.3) +
  scale_colour_manual(values = CLADE, name = NULL) + scale_shape_manual(values = c(16, 1), name = NULL) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "Porch-derived allele frequency (or Q2 sweep markers)", y = "Fraction", title = "Porch vs tilingii") +
  theme_ch4(B) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom", legend.box = "vertical",
                       legend.spacing.y = unit(0, "pt"), plot.title = element_text(size = B + 1))
p2 <- read.delim(file.path(R, "P2_estsfs_polarity_comparison.tsv")); p2 <- p2[p2$stratum != "all", ]
p2$s <- factor(strat(p2$stratum), levels = lev); p2$pair <- factor(cl[p2$pair], levels = cl)
p2 <- rbind(transform(p2, what = "est-sfs Porch only", v = A_agree_with_Porch_polarization), transform(p2, what = "est-sfs tilingii + Porch", v = B_agree_with_Porch_polarization))
pB <- ggplot(p2, aes(s, v, colour = pair, shape = what, group = interaction(pair, what))) +
  geom_line(data = p2[!grepl("Q2", p2$s), ], linewidth = 0.4) + geom_point(size = 1.6) +
  geom_vline(xintercept = 4.5, colour = "grey80", linewidth = 0.3) +
  scale_colour_manual(values = CLADE, name = NULL) + scale_shape_manual(values = c(17, 2), name = NULL) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "Porch-derived allele frequency (or Q2 sweep markers)", y = "Agreement with direct Porch calls", title = "est-sfs vs direct Porch") +
  theme_ch4(B) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom", legend.box = "vertical",
                       legend.spacing.y = unit(0, "pt"), plot.title = element_text(size = B + 1))
p <- (pA + labs(tag = "A")) | (pB + labs(tag = "B")); p <- p & theme(plot.tag = element_text(face = "bold", size = 10))
ggsave(file.path(O, "figures/S10_Fig_polarization.png"), p, width = 7.5, height = 3.6, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/S10_Fig_polarization.pdf"), p, width = 7.5, height = 3.6, device = grDevices::cairo_pdf)
cat("done\n")
