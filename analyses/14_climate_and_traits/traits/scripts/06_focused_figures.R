# Step 6 (4 Dec 2026): focused figures requested by the user.
# F1: PC1-PC2 of the six-group PCA (same PCA as 02_pca.R: 16 traits, greenhouse-adjusted, imputed) with the 8 longest loading arrows.
# F2: PC1-PC4 scores per group; derived vs ancestral within each clade tested with a mixed model
#     score ~ clade * lineage + (1|population), Kenward-Roger df (PCA inputs are already batch/bench/tray adjusted).
# F3: violins of 9 polygenic / ecologically important traits (raw scale; floral size = floral PC1), with the derived - ancestral
#     contrast from the primary per-trait mixed models (04_tests.R, results/LMM_contrasts.tsv: trait ~ clade*lineage + Batch +
#     (1|pop) + (1|Bench) + (1|Tray)); label = p, '*' = BH q < 0.05 across the 22 traits.
# Germination time is left out of F3 (possible seed-age effect, see README).
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/morphology_six_groups_20261204/software/00_common.R")
suppressPackageStartupMessages({library(lme4); library(lmerTest); library(emmeans)})
emm_options(lmer.df = "kenward-roger")
g <- P$g
lab_p <- function(p, q = NULL) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "n.s."))))   # stars from the per-contrast p (exact p and BH q in results/F2_*, F3_*)
clade_x <- c(North = 1.5, South = 3.5, Coast = 5.5)

# ---- F1
S <- read.delim("results/PCA_six_groups_scores.tsv"); S$group_label <- factor(S$group_label, levels = names(grp_cols))
L <- read.delim("results/PCA_six_groups_loadings.tsv"); V <- read.delim("results/PCA_six_groups_variance.tsv")
L$len <- sqrt(L$PC1^2 + L$PC2^2); L <- L[order(-L$len), ][1:8, ]; L$lab <- trait_lab[L$trait]
sc <- 0.85 * max(abs(c(S$PC1, S$PC2))) / max(L$len); L$x <- L$PC1 * sc; L$y <- L$PC2 * sc
f1 <- ggplot(S, aes(PC1, PC2)) +
  stat_ellipse(aes(colour = group_label, linetype = group_label), level = 0.68, linewidth = 0.8) +
  geom_point(aes(colour = group_label, shape = group_label, fill = group_label), size = 2.4, stroke = 0.8) +
  geom_segment(data = L, aes(0, 0, xend = x, yend = y), arrow = arrow(length = unit(0.15, "cm")), colour = "grey30", linewidth = 0.45) +
  geom_label_repel(data = L, aes(x, y, label = lab), size = 3.3, colour = "grey10", fill = scales::alpha("white", 0.85), label.size = 0, seed = 1, min.segment.length = 0.3) +
  scale_colour_manual(values = grp_cols, name = NULL) + scale_shape_manual(values = grp_shapes, name = NULL) +
  scale_fill_manual(values = grp_fill, name = NULL, na.value = NA) + scale_linetype_manual(values = grp_lty, name = NULL) +
  labs(x = sprintf("PC1 (%.1f%%)", V$variance_pct[1]), y = sprintf("PC2 (%.1f%%)", V$variance_pct[2]),
       caption = "Ellipses: 68% normal. Arrows: 8 traits with the longest PC1-PC2 loadings. Solid/filled = ancestral, dashed/open = derived.") +
  theme(plot.caption = element_text(size = 8.5, hjust = 0))
save_fig(f1, "F1_PCA_PC1_PC2_six_groups", 8, 6)

# ---- F2
S$pop <- g$pop[match(S$Code, g$Code)]; S$clade <- factor(sub(" .*", "", S$group_label), levels = c("North", "South", "Coast"))
S$lineage <- factor(sub(".* ", "", S$group_label), levels = c("anc", "der"))
res <- do.call(rbind, lapply(paste0("PC", 1:4), function(pc) {
  m <- suppressMessages(lmer(as.formula(paste(pc, "~ clade * lineage + (1|pop)")), data = S))
  e <- as.data.frame(summary(contrast(emmeans(m, ~ lineage | clade), list(der_minus_anc = c(-1, 1)))))
  a <- anova(m, ddf = "Kenward-Roger")
  data.frame(PC = pc, clade = e$clade, estimate = round(e$estimate, 3), SE = round(e$SE, 3), df = round(e$df, 1), p = signif(e$p.value, 3),
             p_clade = signif(a["clade", "Pr(>F)"], 3), p_lineage = signif(a["lineage", "Pr(>F)"], 3), p_interaction = signif(a["clade:lineage", "Pr(>F)"], 3))
}))
res$p_BH <- signif(p.adjust(res$p, "BH"), 3)
write.table(res, "results/F2_PCscore_der_vs_anc.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
long <- do.call(rbind, lapply(paste0("PC", 1:4), function(pc) data.frame(PC = pc, group_label = S$group_label, clade = S$clade, score = S[[pc]])))
lab2 <- merge(res, aggregate(score ~ PC, long, max), by = "PC"); lab2$x <- clade_x[as.character(lab2$clade)]; lab2$lab <- lab_p(lab2$p, lab2$p_BH)
lab2$PC_lab <- paste0(lab2$PC, " (", V$variance_pct[match(lab2$PC, V$PC)], "%)"); long$PC_lab <- paste0(long$PC, " (", V$variance_pct[match(long$PC, V$PC)], "%)")
f2 <- ggplot(long, aes(group_label, score)) +
  geom_violin(aes(fill = group_label), colour = NA, alpha = 0.35, scale = "width") +
  geom_boxplot(aes(colour = group_label), width = 0.18, outlier.shape = NA, fill = NA) +
  geom_jitter(aes(colour = group_label, shape = group_label), width = 0.1, size = 1.1) +
  geom_segment(data = lab2, aes(x = x - 0.4, xend = x + 0.4, y = score * 1.08, yend = score * 1.08), linewidth = 0.3) +
  geom_text(data = lab2, aes(x, score * 1.18, label = lab), size = 4) +
  facet_wrap(~ PC_lab, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = grp_cols, guide = "none") + scale_colour_manual(values = grp_cols, guide = "none") +
  scale_shape_manual(values = c(16, 1, 15, 0, 17, 2), guide = "none") + scale_y_continuous(expand = expansion(c(0.05, 0.12))) +
  labs(x = NULL, y = "PC score", caption = "Derived vs ancestral within clade (mixed model score ~ clade x lineage + (1|population)): * p < 0.05, ** p < 0.01, *** p < 0.001, n.s. not significant.
Exact p and BH q: results/F2_PCscore_der_vs_anc.tsv") +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), strip.background = element_blank(), strip.text = element_text(face = "bold"), plot.caption = element_text(size = 8.5, hjust = 0))
save_fig(f2, "F2_PCscores_PC1to4_der_vs_anc", 12, 4.6)

# ---- F3
traits <- c("Flowering", "Node", "FloralPC1", "StemThick", "Stolons", "sla", "trichomes", "d13C", "proportion.absorbing")
C <- read.delim("results/LMM_contrasts.tsv"); C <- C[C$analysis == "primary_population_level" & grepl(": der - anc$", C$contrast) & !grepl("^all", C$contrast), ]
C$clade <- sub(":.*", "", C$contrast)
six <- !is.na(g$group_label)
vals <- do.call(rbind, lapply(traits, function(v) {
  y <- if (v == "FloralPC1") P$G[[v]][six] else g[[v]][six]
  data.frame(trait = v, group_label = g$group_label[six], value = y)
}))
vals <- vals[!is.na(vals$value), ]; vals$group_label <- factor(vals$group_label, levels = names(grp_cols))
units <- c(Flowering = "Flowering time (days)", Node = "Node of first flower", FloralPC1 = "Floral size (PC1)", StemThick = "Stem thickness",
           Stolons = "Stolons (count)", sla = "SLA", trichomes = "Trichome density", d13C = "d13C (WUE)", proportion.absorbing = "UV-absorbing proportion")
vals$tl <- factor(units[vals$trait], levels = units[traits])
tp <- merge(C[C$trait %in% traits, ], aggregate(value ~ trait, vals, function(v) max(v)), by = "trait")
rng <- aggregate(value ~ trait, vals, function(v) diff(range(v))); tp$r <- rng$value[match(tp$trait, rng$trait)]
tp$x <- clade_x[tp$clade]; tp$lab <- lab_p(tp$p.value, tp$p_BH); tp$tl <- factor(units[tp$trait], levels = units[traits])
write.table(tp[, c("trait", "clade", "estimate", "SE", "df", "p.value", "p_BH")], "results/F3_selected_traits_der_vs_anc.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
f3 <- ggplot(vals, aes(group_label, value)) +
  geom_violin(aes(fill = group_label), colour = NA, alpha = 0.35, scale = "width") +
  geom_boxplot(aes(colour = group_label), width = 0.18, outlier.shape = NA, fill = NA) +
  geom_jitter(aes(colour = group_label, shape = group_label), width = 0.1, size = 1) +
  geom_segment(data = tp, aes(x = x - 0.4, xend = x + 0.4, y = value + 0.06 * r, yend = value + 0.06 * r), linewidth = 0.3) +
  geom_text(data = tp, aes(x, value + 0.15 * r, label = lab), size = 3.8) +
  facet_wrap(~ tl, ncol = 3, scales = "free_y") +
  scale_fill_manual(values = grp_cols, guide = "none") + scale_colour_manual(values = grp_cols, guide = "none") +
  scale_shape_manual(values = c(16, 1, 15, 0, 17, 2), guide = "none") + scale_y_continuous(expand = expansion(c(0.05, 0.15))) +
  labs(x = NULL, y = NULL, caption = "Raw values. Derived vs ancestral within clade (mixed model with batch, population, bench, tray):
* p < 0.05, ** p < 0.01, *** p < 0.001, n.s. not significant. Exact p and BH q: results/F3_selected_traits_der_vs_anc.tsv") +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 8.5), strip.background = element_blank(), strip.text = element_text(face = "bold"), plot.caption = element_text(size = 8.5, hjust = 0))
save_fig(f3, "F3_selected_traits_der_vs_anc", 11, 10)
print(res); print(tp[, c("trait", "clade", "estimate", "p.value", "p_BH")])
