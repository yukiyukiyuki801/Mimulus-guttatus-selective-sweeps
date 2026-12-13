# robustness figure (plan Fig 4), current rules (SNP-poor targets removed, P(H)+P(S) >= 0.9,
# 3-fold typing). Data: selection_scans/robustness_current_rules_20261205 (README) and H14 classifier swap.
# A  classifier swap: hard share of each group's windows scored by all six frozen CNNs (anc and der joined per clade).
# B  structured SLiM histories (500 per truth) through each group's own CNN: fraction called hard / soft / ambiguous / not a sweep.
# C  single sampling sites (>= 4 diploids, 10 km clusters) vs ten same-n random draws from the same group (range and mean).
# D  range-expansion simulations (calibrated stepping stone, native selfing): hard share of single-origin sweeps sampled in the core
#    vs the expanded range, next to the real anc / der hard share.
# E  South anc without the six selfed G2+ lines vs random draws of the same size.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204"); S <- file.path(F, "selection_scans")
R <- file.path(S, "robustness_current_rules_20261205/results"); H <- file.path(S, "hardsoft_colonization_hypotheses_20261112/results")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R"))   # >= 8 pt text (8 Dec 2026)
B <- 8
small <- small8
gl <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
        south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
clade_of <- function(g) factor(sub(" .*", "", g), levels = c("North", "South", "Coast"))

# ---- A: classifier swap ----
a <- read.delim(file.path(H, "H14_classifier_swap_current_rule.tsv")); a <- a[a$cutoff == 0.9, ]
a$data <- gl[a$features_of]; a$clf <- factor(to_cf(gl[a$classifier_of]), levels = GROUP_ORDER); a$clade <- clade_of(a$data)
a$lin <- ifelse(grepl("core", a$data), "core", "frontier"); a$share <- ifelse(a$n_hard + a$n_soft > 0, a$hard_share, NA)
pA <- ggplot(a, aes(clf, share, group = clade)) + geom_line(aes(group = interaction(clf, clade)), colour = "grey60", linewidth = 0.3) +
  geom_point(aes(fill = data, shape = lin), size = 1.8, stroke = 0.4) + facet_wrap(~ clade, nrow = 1) +
  scale_fill_manual(values = GROUP, guide = "none") + scale_shape_manual(values = c(core = 21, frontier = 24), name = "Data") +
  scale_y_continuous(limits = c(0, 0.75), breaks = c(0, 0.25, 0.5, 0.75)) + labs(x = "Classifier (trained on group)", y = "Hard / (hard + soft)") +
  theme_ch4(B) + small + theme(axis.text.x = element_text(size = B, angle = 50, hjust = 1), legend.position = "top", legend.margin = margin(0, 0, 0, 0))

# ---- B: structured SLiM histories ----
st <- read.delim(file.path(R, "structured_sims_current_rule.tsv")); st <- st[st$subset == "all", ]
sl <- do.call(rbind, lapply(c("hard", "soft", "ambiguous", "not_sweep"), function(k) data.frame(g = gl[st$group], truth = st$true_class, call = k, f = st[[k]])))
sl$g <- factor(to_cf(sl$g), levels = GROUP_ORDER); sl$truth <- factor(paste("True", sl$truth), levels = c("True neutral", "True hard", "True soft"))
sl$call <- factor(sub("not_sweep", "not a sweep", sl$call), levels = c("not a sweep", "ambiguous", "soft", "hard"))
pB <- ggplot(sl, aes(g, f, fill = call)) + geom_col(width = 0.75) + facet_wrap(~ truth, nrow = 1) +
  scale_fill_manual(values = c(hard = SWEEP[["hard"]], soft = SWEEP[["soft"]], ambiguous = SWEEP[["ambiguous"]], "not a sweep" = "grey93"),
                    breaks = c("hard", "soft", "ambiguous", "not a sweep"), name = "Called") +
  scale_y_continuous(breaks = c(0, 0.5, 1)) + labs(x = NULL, y = "Fraction of simulations") + theme_ch4(B) + small +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top", legend.margin = margin(0, 0, 0, 0))

# ---- C: single sites vs same-n pooled draws ----
pc <- read.delim(file.path(R, "pooling_current_rules_summary.tsv")); pc$g <- gl[pc$group]
pc$lab <- paste0(pc$g, "\n", sub("\\+.*\\+", "+..+", pc$site), " (n=", pc$diploids, ")"); pc <- pc[order(match(pc$g, GROUP_ORDER), -pc$local_hard_share), ]
pc$lab <- factor(pc$lab, levels = rev(pc$lab))
pC <- ggplot(pc, aes(y = lab)) + geom_errorbarh(aes(xmin = random_hard_share_min, xmax = random_hard_share_max), height = 0.3, colour = "grey55", linewidth = 0.35) +
  geom_point(aes(x = random_hard_share_mean), shape = 124, size = 2.5, colour = "grey40") +
  geom_point(aes(x = local_hard_share, fill = g), shape = 21, size = 2, stroke = 0.4) + scale_fill_manual(values = GROUP, guide = "none") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + labs(x = "Hard / (hard + soft)\n(circle = single site;\ngrey = same-n random draws)", y = NULL) +
  theme_ch4(B) + small + theme(axis.text.y = element_text(size = B, lineheight = 0.85))

# ---- D: range expansion ----
ce <- read.delim(file.path(R, "c4b_expansion_current_rules.tsv"))
de <- ce[(ce$run_set == "B4" | ce$run_set == "real") & ce$sample_set %in% c("anc_core", "der_pooled"), ]
de$src <- factor(ifelse(de$run_set == "real", "Real\ndata", "Simulated\nsweep\nduring\nexpansion"), levels = c("Simulated\nsweep\nduring\nexpansion", "Real\ndata"))
de$pos <- factor(ifelse(de$sample_set == "anc_core", "core", "frontier"), levels = c("core", "frontier"))
de$clade <- factor(c(north = "North", south = "South", coast = "Coast")[de$region], levels = c("North", "South", "Coast"))
de$g <- paste(de$clade, de$pos)
de$ntyped <- round((de$frac_hard + de$frac_soft) * de$n)
pD <- ggplot(de, aes(pos, hard_share, fill = g)) + geom_col(width = 0.7, colour = "grey30", linewidth = 0.2) +
  geom_text(aes(label = ifelse(src == "Real data", "", paste0("n=\n", ntyped))), vjust = -0.2, size = TXT, lineheight = 0.85) + facet_grid(src ~ clade) +
  scale_fill_manual(values = GROUP, guide = "none") + scale_y_continuous(limits = c(0, 1.32), breaks = c(0, 0.5, 1)) +
  labs(x = "core = core sample, frontier = expanded range", y = "Hard / (hard + soft)") + theme_ch4(B) + small + theme(strip.text.y = element_text(size = B, angle = 0, hjust = 0), axis.text.x = element_text(angle = 40, hjust = 1))

# ---- E: lab-selfed G2+ lines removed (groups with G2+ plants that leave >= 16 plants: North anc, South anc, South der) ----
SF <- c("North anc" = "diploshic_noG2plus_north_anc_20261205", "South anc" = "diploshic_south_anc_noG2plus_20261204",
        "South der" = "diploshic_noG2plus_south_der_20261205")
se <- do.call(rbind, lapply(names(SF), function(g) { f <- file.path(S, SF[[g]], "results/summary_by_subset.tsv"); if (!file.exists(f)) return(NULL)
  x <- read.delim(f); x <- x[x$target_set == "keep_primary", ]; x$g <- g; x }))
se$g <- factor(to_cf(se$g), levels = to_cf(names(SF))); dr <- se[se$kind == "draw", ]; pts <- se[se$kind != "draw", ]
pts$lab <- factor(c(full = "All plants", noG2plus = "Without G2+ lines")[pts$kind], levels = c("All plants", "Without G2+ lines"))
pE <- ggplot(dr, aes(g, hard_share)) + geom_boxplot(width = 0.45, outlier.shape = NA, colour = "grey55", linewidth = 0.3, fill = "grey95") +
  geom_point(data = pts, aes(g, hard_share, fill = g, shape = lab), size = 2, stroke = 0.4, position = position_dodge(0.35)) +
  scale_fill_manual(values = GROUP, guide = "none") + scale_shape_manual(values = c("All plants" = 21, "Without G2+ lines" = 24), name = NULL) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + labs(x = "(box = random draws\nof the same size)", y = "Hard / (hard + soft)") +
  theme_ch4(B) + small + theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.direction = "vertical")

# ---- F: diPloSHIC accuracy on held-out simulations (AUC; confusion under the current rule) ----
au <- read.delim(file.path(R, "diploshic_heldout_AUC.tsv"))
al <- rbind(data.frame(g = au$group, m = "Sweep vs not", v = au$AUC_sweep_vs_nonsweep), data.frame(g = au$group, m = "Hard vs soft", v = au$AUC_hard_vs_soft))
al$g <- factor(to_cf(al$g), levels = rev(GROUP_ORDER)); al$m <- factor(al$m, levels = c("Sweep vs not", "Hard vs soft"))
pF1 <- ggplot(al, aes(v, g, shape = m)) + geom_point(aes(fill = g), size = 1.9, stroke = 0.4) + scale_fill_manual(values = GROUP, guide = "none") +
  scale_shape_manual(values = c("Sweep vs not" = 21, "Hard vs soft" = 24), name = NULL) + scale_x_continuous(limits = c(0.85, 1), breaks = c(0.85, 0.9, 0.95, 1)) +
  labs(x = "AUC (held-out simulations)", y = NULL) + theme_ch4(B) + small + theme(legend.position = "bottom", legend.direction = "vertical", legend.margin = margin(0, 0, 0, 0), plot.margin = margin(0, 0, 0, 0))
cf <- read.delim(file.path(R, "diploshic_heldout_confusion_4class_argmax.tsv"))   # symmetric: true vs argmax class, linked merged
L4 <- c("hard", "soft", "linked", "neutral")
cf$true_class <- factor(cf$true_class, levels = rev(L4)); cf$predicted <- factor(cf$predicted, levels = L4); cf$group <- factor(to_cf(cf$group), levels = GROUP_ORDER)
pF2 <- ggplot(cf, aes(predicted, true_class, fill = fraction)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", fraction), colour = fraction > 0.5), size = TXT) + facet_wrap(~ group, ncol = 3) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, 1), name = "Fraction\nof true\nclass") +
  labs(x = "Predicted class (diPloSHIC)", y = "True class (held-out simulations)") + theme_minimal(base_size = B, base_family = "Helvetica") + small +
  theme(panel.grid = element_blank(), strip.text = element_text(face = "bold"), legend.key.height = unit(6, "mm"), legend.key.width = unit(2.5, "mm"),
        legend.box.spacing = unit(2, "pt"), panel.spacing = unit(4, "pt"), plot.margin = margin(0, 0, 0, 0))
pF <- (pF2 | pF1) + plot_layout(widths = c(4.2, 1))

if (!exists("NO_SAVE")) {
W <- function(p) wrap_elements(full = p)
fig <- (W(pF) / ((W(pA) | W(pB)) + plot_layout(widths = c(1, 1.15))) / ((W(pC) | W(pD) | W(pE)) + plot_layout(widths = c(1.2, 1.3, 0.85)))) +
  plot_layout(heights = c(1.25, 1, 1.15)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10), plot.tag.position = c(0, 1.02), plot.margin = margin(10, 2, 2, 2))
ggsave(file.path(O, "figures/Fig4_robustness.png"), fig, width = 7.5, height = 8.75, dpi = 400, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/Fig4_robustness.pdf"), fig, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("done\n")
}
