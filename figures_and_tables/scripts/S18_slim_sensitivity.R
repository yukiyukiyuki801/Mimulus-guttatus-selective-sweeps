# S18 Fig "Sensitivity of the SLiM soft share to the derived shift, effect size and bottleneck".
# Panels moved out of Fig 5 (effect size returned to Fig 5C on user request) (user: Fig 5 shows the main pattern only). Same data, rules and reference lines as Fig 5 (software/fig5_shift.R):
#   A  soft share vs ancestral/derived shift ratio with a derived shift of 5 SD (broadened grid; effect SD 0.1; fitted bottleneck; onset 8,000).
#   B  bottleneck none / weak / fitted / strong (main grid; effect SD 0.1; derived shift 10 SD; ancestral 5x).
#   Reference lines (dotted) = observed diPloSHIC soft share: thick translucent = 3-fold rule (Fig 3); dotted = without the 3-fold rule.
# Run: module load R/4.4.1-foss-2022b; Rscript software/S19_slim_sensitivity.R
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R")); B <- 8
CL <- file.path(F, "climate_paleo_20261201"); CT <- file.path(CL, "consistent_tests_20261208/results")
SL <- file.path(F, "selection_scans/polygenic_twopop_fsc_20261129/results_summary")
H6 <- file.path(F, "selection_scans/hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv")
gl <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
        south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")

# ---- observed soft shares (reference lines) ----
h <- read.delim(H6); h <- h[h$keep_primary %in% c(TRUE, "True") & h$central_sweep_score >= 0.9, ]; h$g <- gl[h$group]
ob <- do.call(rbind, lapply(split(h, h$g), function(x) data.frame(g = x$g[1],
  three = sum(x$prob_soft >= 3 * x$prob_hard) / sum(x$prob_soft >= 3 * x$prob_hard | x$prob_hard >= 3 * x$prob_soft),
  no3 = sum(x$prob_soft > x$prob_hard) / sum(x$prob_soft != x$prob_hard))))
ob <- ob[ob$g %in% c("North core", "North frontier", "South core", "South frontier"), ]
ob$clade <- factor(sub(" .*", "", ob$g), levels = c("North", "South")); ob$g <- factor(to_cf(ob$g), levels = GROUP_ORDER)
write.table(ob, file.path(O, "results/Fig5_observed_soft_share.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# Only the observed soft share WITHOUT the 3-fold rule is drawn (user, 10 Dec 2026), since SLiM also types every sweep.
obl <- function(d) list(geom_hline(data = d, aes(yintercept = no3, colour = g, alpha = "obs"), linewidth = 0.5, linetype = "dotted",
                                   show.legend = c(colour = FALSE, alpha = TRUE)),
                        scale_alpha_manual(values = c(obs = 1), labels = "Observed soft / (hard + soft)\n(diPloSHIC, no 3-fold rule)", name = NULL),
                        guides(alpha = guide_legend(order = 3, keywidth = unit(1.1, "cm"), override.aes = list(colour = "grey30", linewidth = 0.6))))

# ---- B-D SLiM ----
cs <- read.delim(file.path(SL, "fig5_cells.tsv")); cs <- cs[cs$grid != "noshift", ]
cs$clade <- factor(tools::toTitleCase(cs$clade), levels = c("North", "South")); cs$g <- factor(to_cf(paste(cs$clade, cs$pop)), levels = GROUP_ORDER)
cs$lin <- cs$pop; cs <- cs[cs$sweeps_per_rep >= 0.1, ]
slim_sc <- list(scale_colour_manual(values = GROUP, name = NULL, drop = TRUE), scale_linetype_manual(values = LINETYPE, guide = "none"),
                scale_size_area(max_size = 3, breaks = c(1, 10, 40), name = "Sweeps per\nreplicate"),
                scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)))
pts <- list(geom_line(linewidth = 0.45), geom_point(aes(size = sweeps_per_rep), shape = 21, fill = "white", stroke = 0.5))
e <- cs[cs$grid == "broad" & cs$T_on == 8000 & cs$sigma == 0.1 & cs$founder == "fit" & cs$S_der == 5, ]
pB <- ggplot(e, aes(R, soft_share, colour = g, linetype = lin, group = g)) + obl(ob) + pts + slim_sc +
  facet_wrap(~ clade, nrow = 1) + scale_x_log10(breaks = c(0.2, 0.5, 1, 2, 5), labels = c("0.2", "0.5", "1", "2", "5")) +
  labs(x = "Core shift / frontier shift (frontier shift 5 SD)", y = "Soft / (hard + soft) sweeps") + guides(colour = guide_legend(order = 1), size = guide_legend(order = 2)) +
  theme_ch4(B) + theme(panel.spacing = unit(0.35, "cm"))
gd <- cs[cs$grid == "main" & cs$T_on == 8000 & cs$sigma == 0.1 & cs$S == 10 & cs$pairing == "anc5", ]
gd$founder <- factor(gd$founder, levels = c("none", "weak", "fit", "strong"), labels = c("none", "weak", "fitted", "strong"))
pC <- ggplot(gd, aes(founder, soft_share, colour = g, linetype = lin, group = g)) + obl(ob) + pts + slim_sc + facet_wrap(~ clade, nrow = 1) +
  labs(x = "Frontier bottleneck", y = "Soft / (hard + soft) sweeps") + theme_ch4(B) + theme(legend.position = "none", panel.spacing = unit(0.3, "cm"))


W <- function(p) wrap_elements(full = p)
fig <- W(pB) / W(pC) + plot_layout(heights = c(1, 1)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10, family = "Helvetica"))
OUTD <- Sys.getenv("OUTD", file.path(O, "figures"))
ggsave(file.path(OUTD, "S18_Fig_slim_sensitivity.png"), fig, width = 7.5, height = 5.5, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(OUTD, "S18_Fig_slim_sensitivity.pdf"), fig, width = 7.5, height = 5.5, device = grDevices::cairo_pdf)
cat("done\n")
