# Fig 5, focused on the main pattern.
#   A  fitted FSC histories with the four derived-bottleneck strengths and the two shift onsets (results_summary/fig5_demography_epochs.tsv).
#   B  SLiM soft share vs ancestral/derived shift ratio (broadened grid; derived shift 10 SD; effect SD 0.1; fitted bottleneck; onset 8,000
#      gen), North and South. Point area = sweeps per replicate; settings with < 0.2 sweeps per replicate omitted. Reference lines (dotted) = observed
#      diPloSHIC soft share (SNP-poor windows removed; P(hard)+P(soft) >= 0.9): thick translucent = 3-fold rule (as Fig 3); dotted = without
#      the 3-fold rule (comparable to SLiM, which types every sweep).
#   C  soft share vs effect SD (main grid; derived shift 10 SD; equal shifts or ancestral 5x; fitted bottleneck).
#   D-E LGM -> present climate at each North / South focal site in the WorldClim PCA (as climate_paleo_20261201/plot_niche_change.R).
#   F  in-situ climate change since the LGM per site, North and South (box plots), BH q from worldclim_anc_der_tests.tsv (Coast omitted
#      from the main figure by user choice, 10 Dec 2026; its test remains in S15 Table).
#   Moved to S18 Fig (software/S18_slim_sensitivity.R): derived shift 5 SD, bottleneck strength.
#   Earlier versions: software/archive_20261210/fig5_shift_v1.R, fig5_shift_v2.R.
# Run: module load R/4.4.1-foss-2022b; Rscript software/fig5_shift.R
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

# ---- A demography ----
de <- read.delim(file.path(SL, "fig5_demography_epochs.tsv")); de$clade <- factor(tools::toTitleCase(de$clade), levels = c("North", "South"))
step <- function(d) { d <- d[order(-d$t_old), ]; data.frame(t = c(rbind(d$t_old, pmax(d$t_young, 1))), N = rep(d$N_diploid, each = 2)) }
dl <- do.call(rbind, lapply(split(de, list(de$clade, de$founder, de$pop), drop = TRUE), function(d)
  cbind(step(d), clade = d$clade[1], founder = d$founder[1], pop = d$pop[1])))
dl$founder <- factor(dl$founder, levels = c("none", "weak", "fit", "strong"), labels = c("none", "weak (x4)", "fitted", "strong (x0.25)"))
dl$g <- factor(to_cf(paste(dl$clade, dl$pop)), levels = GROUP_ORDER)
anc <- dl[dl$pop == "anc" & dl$founder == "fitted", ]; der <- dl[dl$pop == "der", ]
bn <- data.frame(clade = factor(c("North", "South"), levels = c("North", "South")), a = c(4381, 245787), b = c(8127, 651328))
sh <- data.frame(clade = factor("North", levels = c("North", "South")), t = c(8000, 20000), lab = c("shift 8k", "shift 20k"), h = c(-0.06, 1.06))
pA <- ggplot() + geom_rect(data = bn, aes(xmin = a, xmax = b, ymin = 250, ymax = 3e6), fill = "grey92") +
  geom_vline(xintercept = c(8000, 20000), colour = "#E6AB02", linewidth = 0.5) +
  geom_text(data = sh, aes(t, 2.6e6, label = lab, hjust = h), vjust = 1, size = TXT, colour = "#9A7200") +
  geom_path(data = anc, aes(t, N, colour = g), linewidth = 0.55) +
  geom_path(data = der, aes(t, N, colour = g, linetype = founder, group = interaction(g, founder)), linewidth = 0.5) +
  facet_wrap(~ clade, nrow = 1) +
  scale_x_continuous(trans = scales::compose_trans("log10", "reverse"), breaks = c(1e6, 1e5, 1e4, 1e3, 1e2, 10, 1),
                     labels = c("1M", "100k", "10k", "1k", "100", "10", "1")) +
  scale_y_log10(breaks = c(1e3, 1e4, 1e5, 1e6), labels = c("1k", "10k", "100k", "1M"), limits = c(250, 3e6)) +
  scale_colour_manual(values = GROUP, name = NULL, drop = TRUE) +
  scale_linetype_manual(values = c("dotted", "dotdash", "solid", "longdash"), name = "Frontier bottleneck") +
  labs(x = "Generations ago (split at left; grey = bottleneck epoch)", y = "Ne (diploid)") + theme_ch4(B) +
  guides(colour = guide_legend(order = 1, ncol = 1), linetype = guide_legend(order = 2, ncol = 1)) +
  theme(legend.key.width = unit(0.6, "cm"), legend.key.height = unit(0.26, "cm"), panel.spacing = unit(0.4, "cm"))

# ---- B-D SLiM ----
cs <- read.delim(file.path(SL, "fig5_cells.tsv")); cs <- cs[cs$grid != "noshift", ]
cs$clade <- factor(tools::toTitleCase(cs$clade), levels = c("North", "South")); cs$g <- factor(to_cf(paste(cs$clade, cs$pop)), levels = GROUP_ORDER)
cs$lin <- cs$pop; cs <- cs[cs$sweeps_per_rep >= 0.2, ]
slim_sc <- list(scale_colour_manual(values = GROUP, name = NULL, drop = TRUE), scale_linetype_manual(values = LINETYPE, guide = "none"),
                scale_size_area(max_size = 3, breaks = c(1, 10, 40), name = "Sweeps per\nreplicate"),
                scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)))
pts <- list(geom_line(linewidth = 0.45), geom_point(aes(size = sweeps_per_rep), shape = 21, fill = "white", stroke = 0.5))
e <- cs[cs$grid == "broad" & cs$T_on == 8000 & cs$sigma == 0.1 & cs$founder == "fit" & cs$S_der == 10, ]
pB <- ggplot(e, aes(R, soft_share, colour = g, linetype = lin, group = g)) + obl(ob) + pts + slim_sc +
  facet_wrap(~ clade, ncol = 1) + scale_x_log10(breaks = c(0.2, 0.5, 1, 2, 5), labels = c("0.2", "0.5", "1", "2", "5")) +
  labs(x = "Core shift / frontier shift\n(frontier shift 10 SD)", y = "Soft / (hard + soft) sweeps") +
  theme_ch4(B) + theme(legend.position = "none", panel.spacing = unit(0.3, "cm"))
f <- cs[cs$grid == "main" & cs$T_on == 8000 & cs$founder == "fit" & cs$S == 10 & cs$pairing %in% c("eq", "anc5"), ]
f$pr <- factor(ifelse(f$pairing == "eq", "equal shifts", "core shift 5x"), levels = c("equal shifts", "core shift 5x"))
pC <- ggplot(f, aes(factor(sigma), soft_share, colour = g, linetype = lin, group = g)) + obl(ob) + pts + slim_sc + facet_grid(clade ~ pr) +
  labs(x = "Effect size SD\n(frontier shift 10 SD)", y = "Soft / (hard + soft) sweeps") +
  guides(colour = guide_legend(order = 1), size = guide_legend(order = 2)) + theme_ch4(B) + theme(panel.spacing = unit(0.3, "cm"))

# ---- E-G climate since the LGM ----
cp <- read.delim(file.path(CT, "worldclim_population_climate.tsv")); ct <- read.delim(file.path(CT, "worldclim_anc_der_tests.tsv"))
gm <- c("North ancestral" = "North core", "North derived" = "North frontier", "South ancestral" = "South core", "South derived" = "South frontier",
        "Coast ancestral" = "Coast core", "Coast derived" = "Coast frontier")
cp <- cp[cp$group %in% names(gm)[1:4], ]; cp$g <- factor(to_cf(gm[cp$group]), levels = GROUP_ORDER); cp$clade <- factor(sub(" .*", "", cp$g), levels = c("North", "South"))
cp$lin <- factor(ifelse(grepl("core", cp$g), "core", "frontier"), levels = c("core", "frontier")); stopifnot(nrow(cp) == 46)
bg <- read.delim(file.path(CL, "results/pca_env_background_sample.tsv"))
ref <- rbind(transform(read.delim(file.path(CL, "results/pca_env_refugium_northern.tsv")), clade = "North"),
             transform(read.delim(file.path(CL, "results/pca_env_refugium_southern.tsv")), clade = "South"))
var <- read.delim(file.path(CT, "worldclim_pca_variance.tsv"))$variance
ns <- cp
lims <- list(x = range(c(ns$PC1, ns$LGM_PC1)) + c(-0.5, 0.5), y = range(c(ns$PC2, ns$LGM_PC2)) + c(-0.5, 0.5))
arr <- function(cl) {
  x <- cp[cp$clade == cl, ]
  ggplot() + geom_point(data = bg, aes(PC1, PC2), colour = "grey88", size = 0.05) +
    geom_density_2d(data = ref[ref$clade == cl, ], aes(PC1, PC2), colour = "darkgreen", linewidth = 0.3, bins = 6) +
    geom_segment(data = x, aes(x = LGM_PC1, y = LGM_PC2, xend = PC1, yend = PC2, colour = g), linewidth = 0.4,
                 arrow = arrow(length = unit(1.3, "mm"), type = "closed")) +
    scale_colour_manual(values = GROUP, name = NULL, drop = TRUE) + coord_cartesian(xlim = lims$x, ylim = lims$y) +
    labs(subtitle = paste(cl, "clade"), x = sprintf("Climate PC1 (%.0f%%):\nwarmer <-> colder", 100 * var[1]),
         y = sprintf("Climate PC2 (%.0f%%):\ndrier <-> wetter", 100 * var[2])) + theme_ch4(B) +
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), plot.margin = margin(12, 3, 3, 3))
}
pD <- arr("North"); pE <- arr("South")
ctq <- ct[ct$measure == "insitu_change_PC12" & ct$clade %in% c("North", "South"), ]; ctq$clade <- factor(ctq$clade, levels = levels(cp$clade))
ctq$y <- tapply(cp$insitu_change_PC12, cp$clade, max)[as.character(ctq$clade)] + 0.12
fq <- function(q) ifelse(q < 0.001, "q < 0.001", sprintf("q = %.3f", q))
pF <- ggplot(cp, aes(lin, insitu_change_PC12, colour = g)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, fill = NA, linewidth = 0.35) +
  geom_point(aes(shape = g, fill = g), position = position_jitter(width = 0.12, height = 0, seed = 1), size = 1, stroke = 0.4) +
  geom_text(data = ctq, aes(x = 1.5, y = y, label = fq(q_BH)), inherit.aes = FALSE, size = TXT) +
  facet_wrap(~ clade, nrow = 1) + scale_colour_manual(values = GROUP, guide = "none") +
  scale_fill_manual(values = setNames(group_fill(GROUP_ORDER), GROUP_ORDER), guide = "none") +
  scale_shape_manual(values = setNames(group_shape(GROUP_ORDER), GROUP_ORDER), guide = "none") +
  scale_y_continuous(expand = expansion(c(0.03, 0.1))) +
  labs(x = NULL, y = "Climate change since the LGM\n(distance in PC1-PC2)") + theme_ch4(B) + theme(panel.spacing = unit(0.2, "cm"))

k <- c("clade", "pop", "S_der", "R", "sigma", "founder", "reps", "sweeps_per_rep", "soft_share")
write.table(rbind(cbind(panel = "B", e[, k]), cbind(panel = "C", f[, k])),
            file.path(O, "results/Fig5_BC_plotted_cells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

W <- function(p) wrap_elements(full = p)
fig <- W(pA) / ((W(pB) | W(pC)) + plot_layout(widths = c(1, 1.75))) / ((W(pD) | W(pE) | W(pF)) + plot_layout(widths = c(1, 1, 0.8))) +
  plot_layout(heights = c(0.85, 1.45, 1.6)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10, family = "Helvetica"))
OUTD <- Sys.getenv("OUTD", file.path(O, "figures"))
ggsave(file.path(OUTD, "Fig5_shift.png"), fig, width = 7.5, height = 7.25, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(OUTD, "Fig5_shift.pdf"), fig, width = 7.5, height = 7.25, device = grDevices::cairo_pdf)
print(ob); cat("done\n")
