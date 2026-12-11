# H13/H14 figures: cross-demography (simulations) and classifier swap (real data), current rules.
suppressPackageStartupMessages({library(ggplot2)})
W <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112"
lab <- c(north_anc_node672 = "North anc", north_der_node968 = "North der", south_anc_node1145_noSCH = "South anc",
         south_der_node1194 = "South der", coast_anc_node997 = "Coast anc", coast_der_node1057 = "Coast der")
th <- theme_bw(base_size = 8, base_family = "Helvetica") + theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 9),
      plot.subtitle = element_text(size = 6.8), strip.text = element_text(size = 7.5), axis.text.x = element_text(angle = 35, hjust = 1))
S <- read.delim(file.path(W, "results/H13_crossdemography_current_rule.tsv"))
S$own <- as.character(S$own) %in% c("True", "TRUE"); S$sim <- factor(lab[S$sims_of], levels = rev(lab)); S$cls <- factor(lab[S$classifier_of], levels = lab)
m <- rbind(transform(S[S$true_class == "hard", ], metric = "True HARD: detected", v = detected),
           transform(S[S$true_class == "hard", ], metric = "True HARD: typed hard (correct)", v = typed_hard),
           transform(S[S$true_class == "hard", ], metric = "True HARD: typed soft (wrong)", v = typed_soft),
           transform(S[S$true_class == "standing05", ], metric = "True SOFT: detected", v = detected),
           transform(S[S$true_class == "standing05", ], metric = "True SOFT: typed soft (correct)", v = typed_soft),
           transform(S[S$true_class == "standing05", ], metric = "True SOFT: typed hard (wrong)", v = typed_hard))
m$metric <- factor(m$metric, levels = unique(m$metric))
p <- ggplot(m, aes(cls, sim, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", v)), size = 2) +
  geom_tile(data = m[m$own, ], fill = NA, colour = "black", linewidth = .5) + facet_wrap(~metric, ncol = 3) +
  scale_fill_gradient(low = "white", high = "#2166AC", limits = c(0, 1), name = "Fraction of\n300 histories") +
  labs(x = "Classifier (frozen CNN trained on this group's demography)", y = "Simulated demography (discoal, group's own history)",
       title = "Sensitivity of diPloSHIC to demography: each group's simulations classified by every group's classifier",
       subtitle = "Detection P(hard)+P(soft) >= 0.9; type by 3-fold rule. Black boxes = own classifier. Neutral histories: <= 2% detected under every pair.") + th
ggsave(file.path(W, "figures/H13_crossdemography_heatmaps.pdf"), p, width = 8.5, height = 6, device = cairo_pdf)
ggsave(file.path(W, "figures/H13_crossdemography_heatmaps.png"), p, width = 8.5, height = 6, dpi = 220)
R <- read.delim(file.path(W, "results/H14_classifier_swap_current_rule.tsv")); R <- R[R$cutoff == 0.9, ]
R$own <- as.character(R$own) %in% c("True", "TRUE"); R$feat <- factor(lab[R$features_of], levels = rev(lab)); R$cls <- factor(lab[R$classifier_of], levels = lab)
q <- rbind(transform(R, metric = "Hard outliers (n)", v = n_hard, txt = as.character(n_hard)),
           transform(R, metric = "Soft outliers (n)", v = n_soft, txt = as.character(n_soft)))
p1 <- ggplot(q, aes(cls, feat, fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = txt), size = 2.1) +
  geom_tile(data = q[q$own, ], fill = NA, colour = "black", linewidth = .5) + facet_wrap(~metric) +
  scale_fill_gradient(low = "white", high = "#B2182B", name = "Windows") +
  labs(x = "Classifier", y = "Real windows of group (SNP-poor removed)") + th
h <- transform(R, txt = ifelse(is.na(hard_share), "NA", sprintf("%.2f", hard_share)))
p2 <- ggplot(h, aes(cls, feat, fill = hard_share)) + geom_tile(colour = "white") + geom_text(aes(label = txt), size = 2.1) +
  geom_tile(data = h[h$own, ], fill = NA, colour = "black", linewidth = .5) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = .5, limits = c(0, 1), name = "Hard share\nH/(H+S)") +
  labs(x = "Classifier", y = NULL, title = "Hard share") + th
r <- rbind(transform(R, metric = "Hard outliers: ratio vs own classifier", v = n_hard_ratio_vs_own),
           transform(R, metric = "Soft outliers: ratio vs own classifier", v = n_soft_ratio_vs_own))
r$lv <- log2(pmax(pmin(r$v, 16), 1/16)); r$txt <- ifelse(is.na(r$v), "NA", ifelse(is.infinite(r$v), "inf", sprintf("%.2f", r$v)))
p3 <- ggplot(r, aes(cls, feat, fill = lv)) + geom_tile(colour = "white") + geom_text(aes(label = txt), size = 2.1) +
  geom_tile(data = r[r$own, ], fill = NA, colour = "black", linewidth = .5) + facet_wrap(~metric) +
  scale_fill_gradient2(low = "#4393C3", mid = "white", high = "#D6604D", midpoint = 0, limits = c(-4, 4), name = "log2 ratio\n(capped)") +
  labs(x = "Classifier", y = "Real windows of group") + th
library(grid)
f <- file.path(W, "figures/H14_classifier_swap_real_outliers")
cairo_pdf(paste0(f, ".pdf"), width = 8.5, height = 10)
grid.newpage(); pushViewport(viewport(layout = grid.layout(3, 2, heights = unit(c(.06, .47, .47), "npc"))))
grid.text("Real data: hard/soft outliers when each group's windows are classified by every classifier (support >= 0.9, 3-fold rule, SNP-poor removed)",
          gp = gpar(fontsize = 8.5, fontface = "bold", fontfamily = "Helvetica"), vp = viewport(layout.pos.row = 1, layout.pos.col = 1:2))
print(p1, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:2)); print(p3, vp = viewport(layout.pos.row = 3, layout.pos.col = 1:2)); dev.off()
png(paste0(f, ".png"), width = 8.5, height = 10, units = "in", res = 200)
grid.newpage(); pushViewport(viewport(layout = grid.layout(3, 2, heights = unit(c(.06, .47, .47), "npc"))))
grid.text("Real data: hard/soft outliers when each group's windows are classified by every classifier (support >= 0.9, 3-fold rule, SNP-poor removed)",
          gp = gpar(fontsize = 8.5, fontface = "bold", fontfamily = "Helvetica"), vp = viewport(layout.pos.row = 1, layout.pos.col = 1:2))
print(p1, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:2)); print(p3, vp = viewport(layout.pos.row = 3, layout.pos.col = 1:2)); dev.off()
ggsave(file.path(W, "figures/H14_classifier_swap_hard_share.pdf"), p2 + labs(title = "Real data: hard share of high-confidence outliers under each classifier",
       subtitle = "Rows = real windows of each group; black box = own classifier. North der classifier calls no hard windows in any group."), width = 6, height = 4.2, device = cairo_pdf)
ggsave(file.path(W, "figures/H14_classifier_swap_hard_share.png"), p2 + labs(title = "Real data: hard share of high-confidence outliers under each classifier",
       subtitle = "Rows = real windows of each group; black box = own classifier. North der classifier calls no hard windows in any group."), width = 6, height = 4.2, dpi = 220)
