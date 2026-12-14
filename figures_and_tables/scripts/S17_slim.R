# S17 Fig "Polygenic SLiM simulations: full grid, allele origin, drift and onset time".
# Input (read-only): selection_scans/polygenic_twopop_fsc_20261129/results_summary/fig5_cells.tsv (software/summarize_fig5.py).
# A  soft share over the whole broadened grid (fitted bottleneck, onset 8,000 generations ago): derived shift (rows) x ancestral/derived
#    shift ratio (columns), per effect SD, clade and group; grey = no sweeps; dot = fewer than 5 sweeps in total.
# B  origin of sweeping alleles (pre-split standing / post-split standing / new mutation) vs shift ratio (effect SD 0.1, derived shift 10 SD).
# C  raw vs drift-corrected (excess over matched no-shift controls) soft share, all broadened cells with >= 1 excess sweep per replicate.
# D  soft share with onset 20,000 vs 8,000 generations ago for the same broadened cells (>= 1 sweep at both).
# Run: module load R/4.4.1-foss-2022b; Rscript software/S18_slim.R
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R")); B <- 8
cs <- read.delim(file.path(F, "selection_scans/polygenic_twopop_fsc_20261129/results_summary/fig5_cells.tsv"))
cs$clade <- factor(tools::toTitleCase(cs$clade), levels = c("North", "South")); cs$g <- factor(to_cf(paste(cs$clade, cs$pop)), levels = GROUP_ORDER)
br <- cs[cs$grid == "broad" & cs$founder == "fit", ]

# ---- A heatmap ----
a <- br[br$T_on == 8000, ]; a$val <- ifelse(a$sweeps_per_rep > 0, a$soft_share, NA); a$few <- a$sweeps_per_rep > 0 & round(a$sweeps_per_rep * a$reps) < 5
a$col <- factor(paste0(a$g, "\neffect SD ", a$sigma), levels = unlist(lapply(c(0.01, 0.1, 0.5), function(s) paste0(GROUP_ORDER[1:4], "\neffect SD ", s))))
a$col <- droplevels(a$col)
pA <- ggplot(a, aes(factor(R), factor(S_der), fill = val)) + geom_tile(colour = "white", linewidth = 0.3) +
  geom_point(data = a[a$few, ], shape = 16, size = 0.5, colour = "grey25", show.legend = FALSE) +
  facet_wrap(~ col, nrow = 3) + scale_fill_gradientn(colours = c(SWEEP[["hard"]], "#8073AC", SWEEP[["soft"]], "#EFEDF5"), limits = c(0, 1),
                                                    na.value = "grey85", name = "Soft /\n(hard + soft)", breaks = c(0, 0.5, 1)) +
  labs(x = "Core shift / frontier shift", y = "Frontier shift (SD)") + theme_ch4(B) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), panel.spacing = unit(0.15, "cm"), legend.key.height = unit(0.5, "cm"),
        axis.line = element_blank(), strip.text = element_text(lineheight = 0.9))

# ---- B allele origin ----
b <- br[br$T_on == 8000 & br$sigma == 0.1 & br$S_der == 10 & br$sweeps_per_rep > 0, ]
bl <- do.call(rbind, lapply(c("pre_split", "post_split_standing", "new"), function(o) data.frame(b[, c("g", "R")], origin = o, frac = b[[paste0("frac_", o)]])))
bl$origin <- factor(c(pre_split = "pre-split standing", post_split_standing = "post-split standing", new = "new mutation")[bl$origin], levels = names(ORIGIN))
pB <- ggplot(bl, aes(factor(R), frac, fill = origin)) + geom_col(width = 0.8) + facet_wrap(~ g, nrow = 1) +
  scale_fill_manual(values = ORIGIN, name = NULL) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = "Core shift / frontier shift", y = "Fraction of sweeps") + theme_ch4(B) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), legend.position = "bottom", panel.spacing = unit(0.2, "cm"))

# ---- C drift correction ----
c <- br[!is.na(br$excess_soft_share), ]
pC <- ggplot(c, aes(soft_share, excess_soft_share, colour = g)) + geom_abline(linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_point(aes(shape = factor(T_on)), size = 1.1, alpha = 0.75) + scale_colour_manual(values = GROUP, name = NULL, drop = TRUE) +
  scale_shape_manual(values = c(`8000` = 16, `20000` = 1), labels = c("onset 8k", "onset 20k"), name = NULL) + coord_equal() +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(x = "Soft / (hard + soft) (raw)", y = "Soft / (hard + soft) after\nremoving drift sweeps") + theme_ch4(B)

# ---- D onset time ----
k <- c("clade", "pop", "g", "sigma", "S_der", "R")
d <- merge(br[br$T_on == 8000, c(k, "soft_share", "sweeps_per_rep")], br[br$T_on == 20000, c(k, "soft_share", "sweeps_per_rep")], by = k, suffixes = c("_8k", "_20k"))
d <- d[d$sweeps_per_rep_8k > 0 & d$sweeps_per_rep_20k > 0, ]
rr <- cor(d$soft_share_8k, d$soft_share_20k)
pD <- ggplot(d, aes(soft_share_8k, soft_share_20k, colour = g)) + geom_abline(linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_point(size = 1, alpha = 0.75) + scale_colour_manual(values = GROUP, guide = "none") + coord_equal() +
  annotate("text", x = 0.02, y = 0.98, label = sprintf("r = %.2f, %d cells", rr, nrow(d)), hjust = 0, vjust = 1, size = TXT) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(x = "Soft / (hard + soft), onset 8,000 gen ago", y = "Soft / (hard + soft),\nonset 20,000 gen ago") + theme_ch4(B)

W <- function(p) wrap_elements(full = p)
fig <- W(pA) / W(pB) / ((W(pC) | W(pD)) + plot_layout(widths = c(1.25, 1))) + plot_layout(heights = c(3.4, 1.5, 1.6)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 10, family = "Helvetica"))
OUTD <- Sys.getenv("OUTD", file.path(O, "figures"))
ggsave(file.path(OUTD, "S17_Fig_slim.png"), fig, width = 7.5, height = 8.75, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(OUTD, "S17_Fig_slim.pdf"), fig, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("drift cells", nrow(c), "; onset cells", nrow(d), "; r", round(rr, 3), "\n")
