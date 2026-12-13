# S9 Fig, diPloSHIC thresholds and SNP-poor targets.
# A hard share hard / (hard + soft) with exact (Clopper-Pearson) 95% CI under plain argmax and the 3-fold rule at P(H)+P(S) >= 0.7 / 0.9, without
#   and with the SNP-poor filter (>= 200 within-group segregating SNPs, >= 30% callable)
#   (current_rule_retabulation_20261207/results/hard_share_by_rule.tsv; panel skipped if the file is missing).
# B within-group segregating SNPs and C callable fraction of 50-kb targets by argmax class, all eligible targets before the filter
#   (hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv; dashed = filter cut-offs).
# D genome tracks of P(H)+P(S) on kept targets (keep_primary); windows >= 0.9 coloured by 3-fold type.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204"); S <- file.path(F, "selection_scans")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R")); B <- 8
gl <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
        south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
gfac <- function(x) factor(to_cf(x), levels = GROUP_ORDER); xg <- theme(axis.text.x = element_text(angle = 40, hjust = 1))

# ---- A ----
HR <- file.path(S, "current_rule_retabulation_20261207/results/hard_share_by_rule.tsv")
pA <- NULL
if (file.exists(HR)) {
  r <- read.delim(HR); r$g <- gfac(gl[r$group])
  rl <- c(a_argmax_nofilter = "argmax", b_argmax_filter = "argmax", c0_P0.7_3fold_nofilter = ">= 0.7, 3-fold", c_P0.7_3fold_filter = ">= 0.7, 3-fold",
          d0_P0.9_3fold_nofilter = ">= 0.9, 3-fold", d_P0.9_3fold_filter = ">= 0.9, 3-fold")
  r$rl <- factor(rl[r$rule], levels = unique(rl)); r$filt <- factor(ifelse(r$snp_filter %in% c(TRUE, "True"), "SNP filter", "no filter"), levels = c("no filter", "SNP filter"))
  r$lab <- paste0(r$hard, "/", r$soft)
  pA <- ggplot(r, aes(rl, hard_share, colour = g, shape = filt, group = filt)) +
    geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0, position = position_dodge(0.5), linewidth = 0.4) +
    geom_point(aes(fill = filt), size = 1.6, position = position_dodge(0.5)) + facet_wrap(~ g, nrow = 1) +
    scale_colour_manual(values = GROUP, guide = "none") + scale_shape_manual(values = c("no filter" = 1, "SNP filter" = 16), name = NULL) +
    scale_fill_manual(values = c("no filter" = "white", "SNP filter" = "white"), guide = "none") +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + labs(x = NULL, y = "Hard / (hard + soft)\n(exact 95% CI)") +
    theme_ch4(B) + xg + theme(legend.position = "top", strip.text = element_text(size = B))
  write.table(r[, c("label", "rule", "snp_filter", "eligible_targets", "hard", "soft", "ambiguous", "hard_share", "ci_low", "ci_high")],
              file.path(O, "results/S7_hard_share_by_rule_used.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

# ---- B, C ----
h <- read.delim(file.path(S, "hardsoft_colonization_hypotheses_20261112/results/H6_targets_with_SNP_counts.tsv"))
h$g <- gfac(gl[h$group]); h$cls <- factor(ifelse(h$predicted_class %in% c("hard", "soft"), h$predicted_class, "other"), levels = c("hard", "soft", "other"))
cf <- c(hard = SWEEP[["hard"]], soft = SWEEP[["soft"]], other = "grey85")
pB <- ggplot(h, aes(g, pmax(S, 1), fill = cls)) + geom_boxplot(outlier.size = 0.2, linewidth = 0.25, width = 0.75) +
  geom_hline(yintercept = 200, linetype = "dashed", linewidth = 0.3) + scale_y_log10() +
  scale_fill_manual(values = cf, name = "diPloSHIC argmax class (all targets)") +
  labs(x = NULL, y = "Segregating SNPs per 50 kb") + theme_ch4(B) + xg + theme(legend.position = "top")
pC <- ggplot(h, aes(g, callable_fraction, fill = cls)) + geom_boxplot(outlier.size = 0.2, linewidth = 0.25, width = 0.75) +
  geom_hline(yintercept = 0.3, linetype = "dashed", linewidth = 0.3) + scale_fill_manual(values = cf, guide = "none") +
  labs(x = NULL, y = "Callable fraction") + theme_ch4(B) + xg
fr <- aggregate(cbind(poor = !(keep_primary %in% c(TRUE, "True"))) ~ g + cls, h, mean)
write.table(fr, file.path(O, "results/S7_snp_poor_fraction_by_class.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- D ----
k <- h[h$keep_primary %in% c(TRUE, "True"), ]
k$type <- ifelse(k$central_sweep_score < 0.9, "below 0.9", ifelse(k$prob_hard >= 3 * k$prob_soft, "hard", ifelse(k$prob_soft >= 3 * k$prob_hard, "soft", "ambiguous")))
k$type <- factor(k$type, levels = c("hard", "soft", "ambiguous", "below 0.9"))
cl <- aggregate(start0 ~ chrom, h, max); cl$off <- c(0, cumsum(as.numeric(cl$start0 + 5e4))[-nrow(cl)]); cl$mid <- cl$off + cl$start0 / 2
k$x <- (k$start0 + cl$off[match(k$chrom, cl$chrom)]) / 1e6
k$shade <- match(k$chrom, cl$chrom) %% 2
pD <- ggplot(k, aes(x, central_sweep_score)) +
  geom_vline(xintercept = cl$off[-1] / 1e6, colour = "grey75", linewidth = 0.25) +
  geom_point(data = k[k$type == "below 0.9", ], colour = "grey82", size = 0.15) +
  geom_point(data = k[k$type != "below 0.9", ], aes(colour = type), size = 0.6) +
  geom_hline(yintercept = 0.9, linetype = "dashed", linewidth = 0.25) + facet_wrap(~ g, ncol = 1, strip.position = "right") +
  scale_colour_manual(values = c(hard = SWEEP[["hard"]], soft = SWEEP[["soft"]], ambiguous = "#636363"), name = "Type (>= 0.9, 3-fold)") +
  scale_x_continuous(breaks = cl$mid / 1e6, labels = sub("Chr_0?", "", cl$chrom), expand = c(0.005, 0)) +
  scale_y_continuous(breaks = c(0, 0.9)) + labs(x = "Chromosome", y = "P(hard) + P(soft), kept 50-kb targets") +
  theme_ch4(B) + theme(legend.position = "top", strip.text.y = element_text(angle = 0, size = B), panel.spacing.y = unit(6, "pt"))

mid <- (pB + labs(tag = if (is.null(pA)) "A" else "B")) | (pC + labs(tag = if (is.null(pA)) "B" else "C")); mid <- mid + plot_layout(widths = c(1.4, 1))
p <- if (is.null(pA)) mid / (pD + labs(tag = "C")) + plot_layout(heights = c(1, 1.7)) else
  (pA + labs(tag = "A")) / mid / (pD + labs(tag = "D")) + plot_layout(heights = c(0.85, 1, 1.9))
p <- p & theme(plot.tag = element_text(face = "bold", size = 10))
ggsave(file.path(O, "figures/S12_Fig_thresholds.png"), p, width = 7.5, height = 8.75, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/S12_Fig_thresholds.pdf"), p, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
print(fr); cat("done\n")
