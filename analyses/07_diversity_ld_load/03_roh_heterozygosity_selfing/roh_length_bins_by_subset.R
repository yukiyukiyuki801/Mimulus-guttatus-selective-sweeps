#!/usr/bin/env Rscript
# ROH length-class stacked bars (as six_focal_roh_length_bin_stacked_bars) for three sample sets
# per group: Full (all), No G2+ (outcrossed + field + G1), Outcrossed/field only. Same PLINK min-100-kb calls (MAF filter from all 131 plants);
# mean ROH length per sample (Mb) by length class = sum of segment lengths in the set / number of plants in the set.
suppressPackageStartupMessages({library(ggplot2); library(ragg)})
B <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; D <- file.path(B, "selection_scans/selfing_sensitivity_diversity_roh_20261204")
seg <- read.delim(file.path(B, "roh_six_focal_snpable_maf05_missing20/tables/six_focal_roh_segments.tsv"))
seg <- seg[seg$roh_min_kb == 100, ]
ct <- read.delim(file.path(B, "selection_scans/sample_crosstype_audit_20261203/results/six_group_sample_crosstype.tsv"))
cls <- ifelse(grepl("^(Crossed|Field)", ct$cross_type), "out", ifelse(grepl("^G1", ct$cross_type), "G1", "G2plus"))
sets <- list("Full" = ct$BAM, "No G2+" = ct$BAM[cls != "G2plus"], "Outcrossed/field only" = ct$BAM[cls == "out"])
lab <- c(north_anc_node672 = "North anc", north_der_node968 = "North der", south_anc_node1145_noSCH = "South anc",
         south_der_node1194 = "South der", coast_anc_node997 = "Coast anc", coast_der_node1057 = "Coast der")
bins <- c("100-300 kb", "300-500 kb", ">500 kb")
rows <- list()
for (s in names(sets)) for (g in names(lab)) {
  keep <- intersect(sets[[s]], ct$BAM[ct$group == g]); n <- length(keep)
  x <- seg[seg$BAM %in% keep, ]
  for (b in bins) rows[[length(rows) + 1]] <- data.frame(set = s, group = lab[g], n = n, length_bin = b,
                                                          mb_per_sample = if (n) sum(x$length_bp[x$length_bin == b]) / 1e6 / n else NA)
}
R <- do.call(rbind, rows)
R$set <- factor(R$set, levels = names(sets)); R$group <- factor(R$group, levels = lab); R$length_bin <- factor(R$length_bin, levels = rev(bins))
write.table(R, file.path(D, "results/roh_length_bins_by_subset.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
N <- aggregate(cbind(n, mb_per_sample) ~ set + group, R, function(v) c(v[1], sum(v)), na.action = na.pass)
N <- unique(R[, c("set", "group", "n")]); tot <- aggregate(mb_per_sample ~ set + group, R, sum); N <- merge(N, tot, all.x = TRUE)
N$mb_per_sample[is.na(N$mb_per_sample)] <- 0; N$lab <- paste0("n=", N$n)
p <- ggplot(R[!is.na(R$mb_per_sample), ], aes(set, mb_per_sample, fill = length_bin)) +
  geom_col(width = 0.72, colour = "grey25", linewidth = 0.2) +
  geom_text(data = N, aes(set, mb_per_sample, label = lab), inherit.aes = FALSE, vjust = -0.4, size = 3.2) +
  facet_wrap(~ group, nrow = 1) +
  scale_fill_manual(values = c("100-300 kb" = "#A6CEE3", "300-500 kb" = "#1F78B4", ">500 kb" = "#B2DF8A"), breaks = bins, name = "ROH length") +
  scale_y_continuous(expand = expansion(c(0, 0.1))) +
  labs(x = NULL, y = "Mean ROH length per sample (Mb)", title = "ROH length classes (min 100 kb calls) by sample set",
       caption = "Full = all plants; No G2+ = outcrossed + field + G1; Outcrossed/field only = no lab selfing. Coast der has no outcrossed plants (n=0). Same PLINK calls for all sets.") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1),
        strip.background = element_rect(fill = "grey92"), strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"),
        plot.caption = element_text(size = 8.5, hjust = 0), legend.position = "right")
ggsave(file.path(D, "figures/roh_length_bins_by_subset.png"), p, width = 13, height = 5.6, dpi = 250, device = agg_png, bg = "white")
grDevices::pdf(file.path(D, "figures/roh_length_bins_by_subset.pdf"), width = 13, height = 5.6, family = "Helvetica", useDingbats = FALSE); print(p); invisible(dev.off())
print(tot)

# ---- Single-panel version (like six_focal_roh_length_bin_stacked_bars): x = group, three side-by-side stacked bars per group
gi <- setNames(seq_along(lab), lab); si <- setNames(c(-0.28, 0, 0.28), names(sets))
R2 <- R[!is.na(R$mb_per_sample), ]; R2$x <- gi[as.character(R2$group)] + si[as.character(R2$set)]
N2 <- N; N2$x <- gi[as.character(N2$group)] + si[as.character(N2$set)]
N2$short <- c("Full" = "All", "No G2+" = "No G2+", "Outcrossed/field only" = "Out")[as.character(N2$set)]
ymax <- max(N2$mb_per_sample)
p2 <- ggplot(R2, aes(x, mb_per_sample, fill = length_bin)) +
  geom_col(width = 0.25, colour = "grey25", linewidth = 0.2) +
  geom_text(data = N2, aes(x, mb_per_sample, label = n), inherit.aes = FALSE, vjust = -0.4, size = 2.9) +
  geom_text(data = N2, aes(x, -0.03 * ymax, label = short), inherit.aes = FALSE, angle = 90, hjust = 1, size = 2.9) +
  scale_x_continuous(breaks = gi, labels = names(gi), expand = expansion(add = 0.5)) +
  scale_y_continuous(expand = expansion(c(0, 0.08))) +
  coord_cartesian(ylim = c(-0.2 * ymax, ymax * 1.08), clip = "off") +
  scale_fill_manual(values = c("100-300 kb" = "#A6CEE3", "300-500 kb" = "#1F78B4", ">500 kb" = "#B2DF8A"), breaks = bins, name = "ROH length") +
  labs(x = NULL, y = "Mean ROH length per sample (Mb)", title = "ROH length classes (min 100 kb calls): full vs selfed plants removed",
       caption = "Bars per group: All = all plants; No G2+ = outcrossed + field + G1; Out = outcrossed/field only. Number above bar = plants.\nCoast der has no outcrossed plants. Same PLINK calls for all sets.") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), axis.text.x = element_text(face = "bold", size = 11, margin = margin(t = 2)),
        plot.title = element_text(face = "bold"), plot.caption = element_text(size = 8.5, hjust = 0))
ggsave(file.path(D, "figures/roh_length_bins_by_subset_single_panel.png"), p2, width = 10, height = 6.5, dpi = 250, device = agg_png, bg = "white")
grDevices::pdf(file.path(D, "figures/roh_length_bins_by_subset_single_panel.pdf"), width = 10, height = 6.5, family = "Helvetica", useDingbats = FALSE); print(p2); invisible(dev.off())
