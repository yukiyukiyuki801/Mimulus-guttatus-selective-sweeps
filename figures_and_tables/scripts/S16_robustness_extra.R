# S15 Fig, additional robustness tests for Results R4 (redraw from existing tables only).
# Current rules: SNP-poor targets removed (keep_primary), sweep = P(H)+P(S) >= 0.9, 3-fold hard/soft rule, hard share = H/(H+S).
# A C1 confusion-matrix (ACC) corrected vs observed hard share, discoal (primary) and structured SLiM (sensitivity) confusion,
#   1,000 paired block bootstraps (robustness_current_rules_20261205/results/c1_corrected_current_rules_summary.tsv).
# B C5 larger group of each pair downsampled 5x to the partner's n, scored with own and partner CNN (c5_sample_size_current_rules.tsv).
# C per-population hard share vs km from the clade core, n = 8 diploids per unit, North and South (Coast has 5 units, omitted);
#   units = the 55 GEA populations (8 Dec 2026 rerun; replaces the old new_pop units);
#   Spearman rho and lineage random-effect model p (population_sweeps_pop55_20261208/results/population_*_current_rules.tsv).
# D B8 harmonic-mean Ne (0-250k generations) and B9 F = 1 - Ho/He vs hard share across six groups (descriptive Spearman, n = 6).
# E B12 hard share, all targets vs outside the buffered Chr5/8/14 inversions.
# F B4 fraction of sweep-marker clines beyond the neutral (surfing) 95th percentile; dashed = 5% expected.
# Not shown (already elsewhere): classifier swap, structured SLiM, single sites, range-expansion null, no-G2+ (Fig 4); thresholds (S9).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204"); S <- file.path(F, "selection_scans")
source(file.path(O, "style/ch4_palette.R")); B <- 8
R1 <- file.path(S, "robustness_current_rules_20261205/results"); R2 <- file.path(S, "current_rule_retabulation_20261207/results")
R3 <- file.path(S, "population_sweeps_pop55_20261208/results")   # panel C: 55 GEA populations
gl <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
        south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
gfac <- function(x) factor(to_cf(x), levels = GROUP_ORDER); xg <- theme(axis.text.x = element_text(angle = 40, hjust = 1))
ysh <- scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1))
fmtp <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.2g", p))
used <- list()

# ---- A: confusion-matrix correction ----
c1 <- read.delim(file.path(R1, "c1_corrected_current_rules_summary.tsv"))
a <- do.call(rbind, lapply(c("anc", "der"), function(l) data.frame(clade = c1$clade, src = c1$confusion_source, method = c1$method,
  lin = c(anc = "core", der = "frontier")[[l]], est = c1[[l]], lo = c1[[paste0(l, "_lo")]], hi = c1[[paste0(l, "_hi")]], p_anc_gt_der = c1$frac_anc_gt_der)))
a$g <- gfac(paste(tools::toTitleCase(a$clade), a$lin))
a$method <- factor(ifelse(a$method == "raw", "observed", "corrected"), levels = c("observed", "corrected"))
a$src <- factor(ifelse(a$src == "discoal", "confusion: discoal", "confusion: SLiM"), levels = c("confusion: discoal", "confusion: SLiM"))
used$A <- a
pA <- ggplot(a, aes(g, est, colour = g, shape = method)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.4, position = position_dodge(0.6)) +
  geom_point(size = 1.7, fill = "white", position = position_dodge(0.6)) + facet_wrap(~ src, nrow = 1) +
  scale_colour_manual(values = GROUP, guide = "none") + scale_shape_manual(values = c(observed = 1, corrected = 16), name = NULL) + ysh +
  labs(x = NULL, y = "Hard / (hard + soft)\n(95% bootstrap interval)") + theme_ch4(B) + xg + theme(legend.position = "top")

# ---- B: sample size ----
c5 <- read.delim(file.path(R1, "c5_sample_size_current_rules.tsv"))
c5$g <- gl[c5$group]; c5$cnn <- ifelse(c5$classifier_role == "own", "own\nCNN", paste0("partner\n(", gl[c5$classifier], ")"))
nfull <- c(north_der_node968 = 28, south_anc_node1145_noSCH = 23, coast_anc_node997 = 23)   # full diploid n (README C5)
nn <- tapply(c5$n_diploids[c5$sample == "downsampled"], c5$group[c5$sample == "downsampled"], function(x) x[1])
c5$fac <- paste0(c5$g, "\nn ", nfull[c5$group], " to ", nn[c5$group])
c5$fac <- factor(c5$fac, levels = unique(c5$fac[order(match(c5$g, GROUP_ORDER))]))
c5$cnn <- factor(c5$cnn, levels = unique(c5$cnn[order(c5$classifier_role != "own")]))
c5$sample <- factor(c5$sample, levels = c("full", "downsampled"))
used$B <- c5
pB <- ggplot(c5, aes(cnn, hard_share, shape = sample, colour = gfac(g))) +
  geom_point(data = c5[c5$sample == "downsampled", ], size = 1.3, position = position_jitter(width = 0.12, height = 0, seed = 1), alpha = 0.8) +
  geom_point(data = c5[c5$sample == "full", ], size = 2.6, stroke = 0.7) + facet_wrap(~ fac, nrow = 1, scales = "free_x") +
  scale_shape_manual(values = c(full = 4, downsampled = 16), labels = c(full = "full group", downsampled = "downsampled (5 draws)"), name = NULL) +
  scale_colour_manual(values = GROUP, guide = "none") + ysh +
  labs(x = NULL, y = "Hard / (hard + soft)") + theme_ch4(B) + theme(legend.position = "top", strip.text = element_text(size = B))

# ---- C: per-population gradient ----
pu <- read.delim(file.path(R3, "population_unit_vs_control_current_rules.tsv"))
pu <- pu[pu$rule == "P0.9_3fold_filter" & pu$design == "n8" & pu$clade3 %in% c("northern", "southern"), ]
pu$clade <- factor(ifelse(pu$clade3 == "northern", "North", "South"), levels = c("North", "South"))
pu$cls <- factor(ifelse(pu$classifier_role == "anc_classifier", "core-group CNN", "frontier-group CNN"), levels = c("core-group CNN", "frontier-group CNN"))
dc <- read.delim(file.path(R3, "population_distance_correlations_current_rules.tsv"))
dc <- dc[dc$rule == "P0.9_3fold_filter" & dc$design == "n8" & dc$metric == "hard_share" & dc$clade3 %in% c("northern", "southern"), ]
lc <- read.delim(file.path(R3, "population_lineage_controlled_current_rules.tsv"))
lc <- lc[lc$rule == "P0.9_3fold_filter" & lc$design == "n8" & lc$metric == "hard_share", ]
lab <- merge(dc[, c("clade3", "classifier_role", "n_units", "spearman_rho", "p")],
             lc[, c("clade3", "classifier_role", "slope_per_100km", "p")], by = c("clade3", "classifier_role"), suffixes = c("", "_lin"), all.x = TRUE)
lab$clade <- factor(ifelse(lab$clade3 == "northern", "North", "South"), levels = c("North", "South"))
lab$cls <- factor(ifelse(lab$classifier_role == "anc_classifier", "core-group CNN", "frontier-group CNN"), levels = levels(pu$cls))
lab$txt <- paste0("rho = ", sprintf("%.2f", lab$spearman_rho), ", ", fmtp(lab$p), "\nlineage model ", fmtp(lab$p_lin))
lab$txt[lab$clade == "North" & lab$classifier_role == "der_classifier"] <- paste0("rho = ", sprintf("%.2f", lab$spearman_rho[lab$clade == "North" & lab$classifier_role == "der_classifier"]),
  "; 0-3 hard calls\nper unit (uninformative)")
used$C <- lab
pC <- ggplot(pu, aes(km_from_core, hard_share, colour = clade)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4, linetype = "dashed") +
  geom_point(aes(fill = ifelse(cls == "frontier-group CNN", "white", CLADE[as.character(clade)])), shape = 21, size = 1.6, stroke = 0.6) +
  geom_text(data = lab, aes(x = Inf, y = 1, label = txt), hjust = 1.02, vjust = 1, size = B / .pt, colour = "black", lineheight = 0.9) +
  facet_grid(clade ~ cls) + scale_fill_identity() + scale_colour_manual(values = CLADE, guide = "none") +
  scale_y_continuous(limits = c(0, 1.12), breaks = c(0, 0.5, 1)) +
  labs(x = "Distance from clade core (km)", y = "Hard / (hard + soft)\nper population (n = 8)") + theme_ch4(B)

# ---- D: Ne and F ----
b8 <- read.delim(file.path(R2, "B8_Ne_vs_current_hard_share.tsv")); b9 <- read.delim(file.path(R2, "B9_inbreeding_vs_current_hard_share.tsv"))
sp <- read.delim(file.path(R2, "B8_B9_spearman_descriptive.tsv")); sp <- sp[sp$hard_share == "hard_share_P0.9_filter", ]
d <- rbind(data.frame(g = b8$label, x = b8$hmNe_0k_250k / 1e3, y = b8$hard_share_P0.9_filter, v = "Ne (x 1,000)"),
           data.frame(g = b9$label, x = b9$F_group, y = b9$hard_share_P0.9_filter, v = "Inbreeding F"))
d$v <- factor(d$v, levels = unique(d$v)); d$g <- gfac(d$g)
dl <- data.frame(v = factor(levels(d$v), levels = levels(d$v)),
  txt = c(sprintf("rho = %.2f\np = %.3f", sp$spearman_rho[sp$variable == "hmNe_0k_250k"], sp$p[sp$variable == "hmNe_0k_250k"]),
          sprintf("rho = %.2f\np = %.3f", sp$spearman_rho[sp$variable == "F_group"], sp$p[sp$variable == "F_group"])))
used$D <- d
gsc <- list(scale_colour_manual(values = GROUP, name = NULL, drop = FALSE), scale_fill_manual(values = setNames(group_fill(GROUP_ORDER), GROUP_ORDER), name = NULL, drop = FALSE),
            scale_shape_manual(values = setNames(group_shape(GROUP_ORDER), GROUP_ORDER), name = NULL, drop = FALSE))
pD <- ggplot(d, aes(x, y)) + geom_point(aes(colour = g, fill = g, shape = g), size = 2, stroke = 0.8) + gsc +
  geom_text(data = dl, aes(x = -Inf, y = 1.12, label = txt), hjust = -0.05, vjust = 1, size = B / .pt, lineheight = 0.9) +
  facet_wrap(~ v, scales = "free_x", strip.position = "bottom") +
  scale_y_continuous(limits = c(0, 1.12), breaks = c(0, 0.5, 1)) + scale_x_continuous(breaks = function(l) if (max(l) < 1) c(0.04, 0.06) else c(200, 400, 600)) + labs(x = NULL, y = "Hard / (hard + soft)") +
  theme_ch4(B) + theme(strip.placement = "outside", strip.text = element_text(face = "plain"), legend.position = "bottom", panel.spacing.x = unit(1.2, "lines")) +
  guides(colour = guide_legend(nrow = 3, byrow = FALSE), fill = guide_legend(nrow = 3, byrow = FALSE), shape = guide_legend(nrow = 3, byrow = FALSE))

# ---- E: inversions ----
iv <- read.delim(file.path(R2, "B12_inversions_hard_share_current_rules.tsv"))
iv <- iv[iv$support_cutoff == 0.9 & iv$scope %in% c("all", "outside_inversions"), ]
iv$g <- gfac(iv$label); iv$scope <- factor(ifelse(iv$scope == "all", "all", "no inversions"), levels = c("all", "no inversions"))
used$E <- iv
pE <- ggplot(iv, aes(g, hard_share, colour = g, shape = scope)) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0, linewidth = 0.4, position = position_dodge(0.6)) +
  geom_point(size = 1.7, fill = "white", position = position_dodge(0.6)) +
  scale_colour_manual(values = GROUP, guide = "none") + scale_shape_manual(values = c("all" = 16, "no inversions" = 1), name = NULL) + ysh +
  labs(x = NULL, y = "Hard / (hard + soft)\n(binomial 95% CI)") + theme_ch4(B) + xg + theme(legend.position = "top")

# ---- F: surfing ----
b4 <- read.delim(file.path(R2, "B4_surfing_current_rules_pop55.tsv"))   # 55 GEA populations (t3_b4_surfing_current_rules_pop55.py, 8 Dec 2026)
b4 <- b4[b4$rule == "P0.9_3fold_filter" & b4$type == "all_sweep", ]
ci <- t(mapply(function(k, n) binom.test(k, n)$conf.int, b4$n_beyond_null95, b4$n_with_null)); b4$lo <- ci[, 1]; b4$hi <- ci[, 2]
b4$g <- gfac(gl[b4$group])
used$F <- b4
pF <- ggplot(b4, aes(g, frac_beyond_null95, colour = g)) + geom_hline(yintercept = 0.05, linetype = "dashed", linewidth = 0.3) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.4) +
  geom_point(aes(fill = g, shape = g), size = 2, stroke = 0.8) + gsc +
  geom_text(aes(y = 0.74, label = n_markers), size = B / .pt, colour = "black") +
  annotate("text", x = 0.5, y = 0.81, label = "markers:", hjust = 0, size = B / .pt) +
  scale_y_continuous(limits = c(0, 0.83), breaks = seq(0, 0.6, 0.2)) +
  labs(x = NULL, y = "Sweep-marker clines beyond\nneutral 95th percentile") + theme_ch4(B) + xg + theme(legend.position = "none")

# ---- assemble ----
des <- "AAAAAABBBBBB\nCCCCCCCCCCCC\nDDDDDDEEEFFF"
p <- pA + pB + pC + pD + pE + pF + plot_layout(design = des, heights = c(1, 1.25, 0.95)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10), strip.text = element_text(size = B),
        axis.text = element_text(size = B), legend.text = element_text(size = B))   # theme_classic defaults these to 0.8 x base (6.4 pt)
ggsave(file.path(O, "figures/S16_Fig_robustness_extra.png"), p, width = 7.5, height = 8.6, dpi = 300, device = agg_png)
ggsave(file.path(O, "figures/S16_Fig_robustness_extra.pdf"), p, width = 7.5, height = 8.6, device = cairo_pdf)
for (k in names(used)) { x <- used[[k]]; x[] <- lapply(x, function(z) if (is.factor(z)) as.character(z) else z)
  write.table(x, file.path(O, paste0("results/S13_panel", k, "_used.tsv")), sep = "\t", quote = FALSE, row.names = FALSE) }
cat("done\n")
