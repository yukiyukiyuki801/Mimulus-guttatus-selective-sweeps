# Step 2: PCAs (six-group plants, all guttatus, population means) and sensitivities.
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/morphology_six_groups_20261204/software/00_common.R")
g <- P$g; A <- P$A; G <- P$G

run_pca <- function(X) {
  p <- prcomp(X, scale. = TRUE)
  # orient: PC1 positive with FloralPC1 if present, PC2 positive with Flowering
  if ("FloralPC1" %in% colnames(X) && p$rotation["FloralPC1", 1] < 0) { p$rotation[, 1] <- -p$rotation[, 1]; p$x[, 1] <- -p$x[, 1] }
  if ("Flowering" %in% colnames(X) && p$rotation["Flowering", 2] < 0) { p$rotation[, 2] <- -p$rotation[, 2]; p$x[, 2] <- -p$x[, 2] }
  p
}
ve <- function(p) round(100 * p$sdev^2 / sum(p$sdev^2), 1)

biplot <- function(p, df, title, bg = NULL, n_arrows = 10, ellipse = TRUE, arrow_frac = 0.85) {
  v <- ve(p); L <- as.data.frame(p$rotation[, 1:2]); L$trait <- trait_lab[rownames(L)]
  L$len <- sqrt(L$PC1^2 + L$PC2^2); L <- L[order(-L$len), ][seq_len(min(n_arrows, nrow(L))), ]
  sc <- arrow_frac * max(abs(c(df$PC1, df$PC2))) / max(L$len)
  L$x <- L$PC1 * sc; L$y <- L$PC2 * sc
  gg <- ggplot()
  if (!is.null(bg)) gg <- gg + geom_point(data = bg, aes(PC1, PC2), colour = "grey82", size = 1.1)
  gg <- gg + geom_point(data = df, aes(PC1, PC2, colour = group_label, shape = group_label, fill = group_label), size = 2.2, stroke = 0.8)
  if (ellipse) gg <- gg + stat_ellipse(data = df, aes(PC1, PC2, colour = group_label, linetype = group_label), level = 0.68, linewidth = 0.8)
  gg + geom_segment(data = L, aes(0, 0, xend = x, yend = y), arrow = arrow(length = unit(0.15, "cm")), colour = "grey25", linewidth = 0.45) +
    geom_label_repel(data = L, aes(x, y, label = trait), size = 3.2, colour = "grey10", fill = scales::alpha("white", 0.85), label.size = 0, label.padding = unit(0.12, "lines"), seed = 1, min.segment.length = 0.3, max.overlaps = 30, nudge_x = 0.01) +
    scale_colour_manual(values = grp_cols, name = NULL) + scale_shape_manual(values = grp_shapes, name = NULL) +
    scale_fill_manual(values = grp_fill, name = NULL, na.value = NA) + scale_linetype_manual(values = grp_lty, name = NULL) +
    labs(x = sprintf("PC1 (%.1f%%)", v[1]), y = sprintf("PC2 (%.1f%%)", v[2]), title = title) +
    theme(legend.position = "right", plot.title = element_text(size = 11))
}

# ---------- primary: imputed, greenhouse-adjusted, >=80% complete traits ----------
I <- P$I1; keep <- I$keep
meta <- g[keep, P$meta]
six <- !is.na(meta$group)
X6 <- I$X[six, ]; p6 <- run_pca(X6)
d6 <- cbind(meta[six, ], p6$x[, 1:4])
pall <- run_pca(I$X); dall <- cbind(meta, pall$x[, 1:4])

f1 <- biplot(p6, d6, sprintf("Six focal groups (n = %d plants, %d traits)", nrow(d6), ncol(X6)))
save_fig(f1, "01_PCA_six_groups_biplot", 8.2, 6.2)
f2 <- biplot(pall, dall[!is.na(dall$group), ], sprintf("All M. guttatus (n = %d plants; six groups coloured)", nrow(dall)),
             bg = dall[is.na(dall$group), ])
save_fig(f2, "02_PCA_all_guttatus_biplot", 8.2, 6.2)

# PC3/PC4 panel for the six groups
f1b <- ggplot(d6, aes(PC3, PC4, colour = group_label, shape = group_label, fill = group_label)) + geom_point(size = 2.2, stroke = 0.8) +
  stat_ellipse(aes(linetype = group_label), level = 0.68, linewidth = 0.8, fill = NA) +
  scale_colour_manual(values = grp_cols, name = NULL) + scale_shape_manual(values = grp_shapes, name = NULL) +
  scale_fill_manual(values = grp_fill, name = NULL, na.value = NA) + scale_linetype_manual(values = grp_lty, name = NULL) +
  labs(x = sprintf("PC3 (%.1f%%)", ve(p6)[3]), y = sprintf("PC4 (%.1f%%)", ve(p6)[4]))
pcbox <- do.call(rbind, lapply(1:4, function(k) data.frame(group_label = d6$group_label, PC = paste0("PC", k, " (", ve(p6)[k], "%)"), score = d6[[paste0("PC", k)]])))
f1c <- ggplot(pcbox, aes(group_label, score, colour = group_label)) + geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.7) + facet_wrap(~PC, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = grp_cols, guide = "none") + labs(x = NULL, y = "PC score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.background = element_blank(), strip.text = element_text(size = 10))
save_fig(f1b / f1c + plot_layout(heights = c(1.2, 1)), "01b_PCA_six_groups_PC1to4", 9, 9)

# loadings / variance
wl <- function(p, file) {
  L <- data.frame(trait = rownames(p$rotation), round(p$rotation[, 1:5], 4))
  write.table(L, file.path("results", paste0(file, "_loadings.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(data.frame(PC = paste0("PC", seq_along(p$sdev)), variance_pct = ve(p), cumulative_pct = cumsum(ve(p))),
              file.path("results", paste0(file, "_variance.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
}
wl(p6, "PCA_six_groups"); wl(pall, "PCA_all_guttatus")
write.table(cbind(d6[, c("Code", "Population.1", "group_label", "match_level")], round(d6[, c("PC1", "PC2", "PC3", "PC4")], 4)),
            "results/PCA_six_groups_scores.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(cbind(dall[, c("Code", "Population.1", "group_label", "match_level")], round(dall[, c("PC1", "PC2", "PC3", "PC4")], 4)),
            "results/PCA_all_guttatus_scores.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# ---------- population-mean PCA (six-group populations) ----------
Xs <- as.data.frame(X6); Xs$pop <- d6$popkey; Xs$group_label <- d6$group_label
pmn <- aggregate(. ~ pop + group_label, data = Xs, FUN = mean)
pmn$n_plants <- as.vector(table(Xs$pop)[pmn$pop])
sg <- read.delim("../sample_crosstype_audit_20261203/results/six_group_sample_crosstype.tsv", stringsAsFactors = FALSE)
sg$key <- toupper(gsub("[^A-Za-z0-9]", "", sub("^[0-9]+ +", "", sg$PopCode))); sg$key[sg$key == "OBR"] <- "OPR"
disp <- tapply(sub("^[0-9]+ +", "", sg$PopCode), sg$key, function(z) z[1])
pmn$pop <- ifelse(pmn$pop %in% names(disp), disp[pmn$pop], pmn$pop)
pp <- run_pca(as.matrix(pmn[, colnames(X6)])); dp <- cbind(pmn[, c("pop", "group_label", "n_plants")], pp$x[, 1:4])
f5a <- ggplot(dp, aes(PC1, PC2, colour = group_label, shape = group_label, fill = group_label)) + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(size = 2.4, stroke = 0.8) +
  geom_text_repel(aes(label = pop), size = 2.7, seed = 2, show.legend = FALSE, max.overlaps = Inf, box.padding = 0.2, segment.size = 0.2) +
  scale_colour_manual(values = grp_cols, name = NULL) + scale_shape_manual(values = grp_shapes, name = NULL) +
  scale_fill_manual(values = grp_fill, name = NULL, na.value = NA) +
  labs(x = sprintf("PC1 (%.1f%%)", ve(pp)[1]), y = sprintf("PC2 (%.1f%%)", ve(pp)[2]), title = sprintf("Population means (%d six-group populations)", nrow(dp))) +
  theme(legend.position = "bottom", plot.title = element_text(size = 11)) + guides(colour = guide_legend(nrow = 1))
Lp <- as.data.frame(pp$rotation[, 1:2]); Lp$trait <- trait_lab[rownames(Lp)]
f5b <- ggplot(Lp) + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  annotate("path", x = cos(seq(0, 2 * pi, length.out = 200)) * 0.6, y = sin(seq(0, 2 * pi, length.out = 200)) * 0.6, colour = "grey90") +
  geom_segment(aes(0, 0, xend = PC1, yend = PC2), arrow = arrow(length = unit(0.15, "cm")), colour = "grey25", linewidth = 0.45) +
  geom_text_repel(aes(PC1, PC2, label = trait), size = 3, seed = 3, max.overlaps = Inf, box.padding = 0.25, segment.size = 0.2) +
  coord_equal(xlim = c(-0.62, 0.62), ylim = c(-0.62, 0.62)) + labs(x = "PC1 loading", y = "PC2 loading", title = "Trait loadings")
f5 <- f5a + f5b + plot_layout(widths = c(1.6, 1))
save_fig(f5, "05_PCA_population_means", 12.5, 6.6)
wl(pp, "PCA_population_means")
write.table(cbind(dp[, 1:3], round(dp[, 4:7], 4)), "results/PCA_population_means_scores.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# ---------- sensitivities ----------
sens <- list()
centroids <- function(p, lab, name) {
  cc <- aggregate(p$x[, 1:2], list(group = lab), mean)
  data.frame(analysis = name, group = cc$group, PC1 = round(cc$PC1, 3), PC2 = round(cc$PC2, 3))
}
cmp <- function(p, name, n) {
  common <- intersect(rownames(p6$rotation), rownames(p$rotation))
  data.frame(analysis = name, n_plants = n, n_traits = nrow(p$rotation), PC1_pct = ve(p)[1], PC2_pct = ve(p)[2],
             abs_r_loadings_PC1 = round(abs(cor(p6$rotation[common, 1], p$rotation[common, 1])), 3),
             abs_r_loadings_PC2 = round(abs(cor(p6$rotation[common, 2], p$rotation[common, 2])), 3))
}
cen <- list(centroids(p6, d6$group_label, "primary_imputed_adjusted_80pct"))
sens[[1]] <- cmp(p6, "primary_imputed_adjusted_80pct", nrow(d6))
# (a) complete cases, adjusted, no imputation
Araw <- as.matrix(A[, P$pca_traits]); cc <- complete.cases(Araw) & !is.na(g$group)
pa <- run_pca(Araw[cc, ]); sens[[2]] <- cmp(pa, "complete_case_adjusted", sum(cc)); cen[[2]] <- centroids(pa, g$group_label[cc], "complete_case_adjusted")
# (b) >=70% traits imputed
k2 <- P$I2$keep; m2 <- g[k2, ]; s2 <- !is.na(m2$group)
pb <- run_pca(P$I2$X[s2, ]); sens[[3]] <- cmp(pb, "imputed_adjusted_70pct_traits", sum(s2)); cen[[3]] <- centroids(pb, m2$group_label[s2], "imputed_adjusted_70pct_traits")
# (c) no greenhouse adjustment
k0 <- P$I0$keep; m0 <- g[k0, ]; s0 <- !is.na(m0$group)
pc <- run_pca(P$I0$X[s0, ]); sens[[4]] <- cmp(pc, "imputed_unadjusted_80pct", sum(s0)); cen[[4]] <- centroids(pc, m0$group_label[s0], "imputed_unadjusted_80pct")
# (d) sample-level matched plants only
ss <- d6$match_level == "sample"
pd <- run_pca(X6[ss, ]); sens[[5]] <- cmp(pd, "sample_level_only", sum(ss)); cen[[5]] <- centroids(pd, d6$group_label[ss], "sample_level_only")
k3 <- P$I3$keep; m3 <- g[k3, ]; s3 <- !is.na(m3$group)
pe <- run_pca(P$I3$X[s3, ]); sens[[6]] <- cmp(pe, "imputed_adjusted_min35pct_observed", sum(s3)); cen[[6]] <- centroids(pe, m3$group_label[s3], "imputed_adjusted_min35pct_observed")
write.table(do.call(rbind, sens), "results/PCA_sensitivity_summary.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(do.call(rbind, cen), "results/PCA_sensitivity_group_centroids.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
print(do.call(rbind, sens)); print(do.call(rbind, cen))

dcc <- data.frame(g[cc, P$meta], pa$x[, 1:2])
fs <- biplot(pa, dcc, sprintf("Sensitivity: complete cases, no imputation (n = %d)", nrow(dcc)))
save_fig(fs, "S1_PCA_six_groups_complete_case", 8.2, 6.2)
saveRDS(list(d6 = d6, X6 = X6, pmn = pmn, p6 = p6), "results/pca_objects.rds")
