#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
base <- ifelse(length(args) >= 1, args[[1]], "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4")
out <- ifelse(length(args) >= 2, args[[2]], file.path(base, "roh_six_focal_snpable_maf05_missing20"))
table_dir <- file.path(out, "tables")
plot_dir <- file.path(out, "plots")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

group_levels <- c(
  "coast_anc_node997", "coast_der_node1057",
  "north_anc_node672", "north_der_node968",
  "south_anc_node1145_noSCH", "south_der_node1194"
)
group_labels <- c("coast anc", "coast der", "north anc", "north der", "south anc", "south der")
group_palette <- c(
  north_anc_node672 = "#1B9E77",
  north_der_node968 = "#66C2A5",
  coast_anc_node997 = "#2C7FB8",
  coast_der_node1057 = "#7FCDBB",
  south_anc_node1145_noSCH = "#D95F02",
  south_der_node1194 = "#FDB863"
)
clade_palette <- c(coast = "#2C7FB8", north = "#1B9E77", south = "#D95F02")
role_palette <- c(ancestral = "#4C78A8", derived = "#F58518")

decorate <- function(x) {
  if ("group_id" %in% names(x)) {
    x$group_id <- factor(x$group_id, levels = group_levels)
    x$group_label <- factor(x$group_id, levels = group_levels, labels = group_labels)
  }
  if ("broad_clade" %in% names(x)) x$broad_clade <- factor(x$broad_clade, levels = c("coast", "north", "south"))
  if ("role" %in% names(x)) x$role <- factor(x$role, levels = c("ancestral", "derived"))
  x
}

popmap <- read.delim(
  file.path(base, "selection_scans/window_selection_stats_100kb/samples/final_six_anc_der_groups.popmap.tsv"),
  header = FALSE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
names(popmap) <- c("BAM", "group_id")
popmap$sample_id <- popmap$BAM
popmap$broad_clade <- sub("_.*", "", popmap$group_id)
popmap$role <- ifelse(grepl("_anc_", popmap$group_id), "ancestral", "derived")
popmap <- decorate(popmap)

filter_summary <- read.delim(
  file.path(table_dir, "six_focal_roh_filter_summary.tsv"),
  header = FALSE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
callable_bp <- as.numeric(filter_summary[filter_summary[[1]] == "callable_bp_denominator", 2])
if (!is.finite(callable_bp) || callable_bp <= 0) stop("Could not read callable bp denominator")

hom_paths <- Sys.glob(file.path(out, "roh", "six_focal.snpable.maf05.missing_lt20.min*kb.hom"))
if (!length(hom_paths)) stop("Missing PLINK .hom outputs under: ", file.path(out, "roh"))

seg_list <- list()
for (hom_path in hom_paths) {
  min_kb <- sub(".*\\.min([0-9]+)kb\\.hom$", "\\1", hom_path)
  hom <- read.table(hom_path, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  if (!nrow(hom)) next
  segments <- hom
  segments$roh_min_kb <- as.integer(min_kb)
  segments$BAM <- segments$IID
  segments$length_bp <- as.numeric(segments$KB) * 1000
  segments$length_mb <- as.numeric(segments$KB) / 1000
  segments$length_bin <- cut(
    segments$length_bp,
    breaks = c(100000, 300000, 500000, Inf),
    labels = c("100-300 kb", "300-500 kb", ">500 kb"),
    include.lowest = TRUE,
    right = FALSE
  )
  seg_list[[length(seg_list) + 1]] <- segments
}
segments <- if (length(seg_list)) do.call(rbind, seg_list) else data.frame()
if (nrow(segments)) {
  segments <- merge(segments, popmap, by = "BAM", all.x = TRUE)
  segments <- decorate(segments)
}
write_tsv(segments, file.path(table_dir, "six_focal_roh_segments.tsv"))

min_kb_values <- as.integer(sort(unique(sub(".*\\.min([0-9]+)kb\\.hom$", "\\1", hom_paths))))

summarize_sample <- function(bam, min_kb) {
  x <- segments[segments$BAM == bam & segments$roh_min_kb == min_kb, , drop = FALSE]
  total_bp <- if (nrow(x)) sum(x$length_bp, na.rm = TRUE) else 0
  long_bp <- if (nrow(x)) sum(x$length_bp[x$length_bp >= 500000], na.rm = TRUE) else 0
  data.frame(
    BAM = bam,
    roh_min_kb = min_kb,
    n_roh = nrow(x),
    total_roh_bp = total_bp,
    total_roh_mb = total_bp / 1e6,
    mean_roh_kb = ifelse(nrow(x), mean(as.numeric(x$KB), na.rm = TRUE), 0),
    median_roh_kb = ifelse(nrow(x), median(as.numeric(x$KB), na.rm = TRUE), 0),
    max_roh_kb = ifelse(nrow(x), max(as.numeric(x$KB), na.rm = TRUE), 0),
    long_roh_bp_ge500kb = long_bp,
    long_roh_mb_ge500kb = long_bp / 1e6,
    F_ROH = total_bp / callable_bp,
    F_ROH_ge500kb = long_bp / callable_bp,
    stringsAsFactors = FALSE
  )
}
per_ind <- do.call(rbind, lapply(min_kb_values, function(k) {
  do.call(rbind, lapply(popmap$BAM, summarize_sample, min_kb = k))
}))
per_ind <- merge(popmap, per_ind, by = "BAM", all.x = TRUE)
per_ind <- decorate(per_ind)
write_tsv(per_ind, file.path(table_dir, "six_focal_roh_per_individual.tsv"))

summarize_numeric <- function(x) {
  x <- x[is.finite(x)]
  data.frame(
    n = length(x),
    mean = ifelse(length(x), mean(x), NA_real_),
    sd = ifelse(length(x) > 1, sd(x), NA_real_),
    se = ifelse(length(x) > 1, sd(x) / sqrt(length(x)), NA_real_),
    median = ifelse(length(x), median(x), NA_real_),
    q025 = ifelse(length(x), unname(quantile(x, 0.025)), NA_real_),
    q975 = ifelse(length(x), unname(quantile(x, 0.975)), NA_real_)
  )
}

metrics <- c("F_ROH", "total_roh_mb", "n_roh", "mean_roh_kb", "long_roh_mb_ge500kb", "F_ROH_ge500kb")
metric_labels <- c(
  F_ROH = "F_ROH",
  total_roh_mb = "Total ROH (Mb)",
  n_roh = "Number of ROH",
  mean_roh_kb = "Mean ROH length (kb)",
  long_roh_mb_ge500kb = "ROH >=500 kb (Mb)",
  F_ROH_ge500kb = "F_ROH >=500 kb"
)

make_summary <- function(by_cols, out_name) {
  rows <- list()
  group_cols <- c("roh_min_kb", by_cols)
  split_key <- interaction(per_ind[, group_cols, drop = FALSE], drop = TRUE)
  for (key in levels(split_key)) {
    idx <- which(split_key == key)
    base_row <- per_ind[idx[1], group_cols, drop = FALSE]
    for (m in metrics) {
      rows[[length(rows) + 1]] <- cbind(base_row, metric = m, summarize_numeric(per_ind[[m]][idx]))
    }
  }
  ans <- do.call(rbind, rows)
  ans <- decorate(ans)
  write_tsv(ans, file.path(table_dir, out_name))
  ans
}

group_summary <- make_summary(c("group_id", "broad_clade", "role"), "six_focal_roh_group_summary.tsv")
clade_summary <- make_summary(c("broad_clade"), "six_focal_roh_three_clade_summary.tsv")
role_summary <- make_summary(c("role"), "six_focal_roh_ancestral_derived_summary.tsv")
role_by_clade_summary <- make_summary(c("broad_clade", "role"), "six_focal_roh_role_by_clade_summary.tsv")

bin_summary <- data.frame()
if (nrow(segments)) {
  # Length-bin composition should be calculated once from the most permissive
  # 100 kb call set; the 300/500 kb calls are nested subsets and otherwise
  # repeat the same long segments in multiple panels.
  bin_segments <- segments[segments$roh_min_kb == min(min_kb_values), , drop = FALSE]
  bin_summary <- aggregate(length_bp ~ group_id + broad_clade + role + length_bin, bin_segments, sum)
  bin_groups <- unique(popmap[, c("group_id", "broad_clade", "role")])
  bin_grid <- merge(
    bin_groups,
    data.frame(length_bin = levels(bin_segments$length_bin), stringsAsFactors = FALSE),
    by = NULL
  )
  bin_summary <- merge(bin_grid, bin_summary, by = c("group_id", "broad_clade", "role", "length_bin"), all.x = TRUE)
  bin_summary$length_bp[is.na(bin_summary$length_bp)] <- 0
  bin_n <- aggregate(BAM ~ group_id, popmap, function(z) length(unique(z)))
  names(bin_n)[names(bin_n) == "BAM"] <- "n_samples"
  bin_summary <- merge(bin_summary, bin_n, by = "group_id", all.x = TRUE)
  bin_summary$length_mb <- bin_summary$length_bp / 1e6
  bin_summary$length_mb_per_sample <- bin_summary$length_mb / bin_summary$n_samples
  bin_summary$length_bp_per_sample <- bin_summary$length_bp / bin_summary$n_samples
  bin_summary <- decorate(bin_summary)
}
write_tsv(bin_summary, file.path(table_dir, "six_focal_roh_length_bin_bp_by_group.tsv"))

plot_long <- do.call(rbind, lapply(metrics, function(m) {
  data.frame(
    BAM = per_ind$BAM,
    roh_min_kb = per_ind$roh_min_kb,
    group_id = per_ind$group_id,
    group_label = per_ind$group_label,
    broad_clade = per_ind$broad_clade,
    role = per_ind$role,
    metric = metric_labels[[m]],
    value = per_ind[[m]],
    stringsAsFactors = FALSE
  )
}))
plot_long$metric <- factor(plot_long$metric, levels = unname(metric_labels))
plot_long$roh_min_kb <- factor(plot_long$roh_min_kb, levels = min_kb_values, labels = paste0("min ", min_kb_values, " kb"))

fmt_stat <- function(x) {
  ifelse(abs(x) < 0.01 & x != 0, sprintf("%.2e", x), sprintf("%.3f", x))
}
add_label_positions <- function(label_df, group_cols, metric_name = "metric", value_col = "value") {
  ranges <- aggregate(plot_long[[value_col]], plot_long[, c(group_cols, metric_name), drop = FALSE], function(z) {
    z <- z[is.finite(z)]
    if (!length(z)) return(0)
    diff(range(z))
  })
  names(ranges)[ncol(ranges)] <- "yrange"
  label_df <- merge(label_df, ranges, by = c(group_cols, metric_name), all.x = TRUE)
  label_df$yrange[!is.finite(label_df$yrange) | label_df$yrange == 0] <- pmax(abs(label_df$mean[!is.finite(label_df$yrange) | label_df$yrange == 0]), 1)
  label_df$label_y <- label_df$q975 + 0.10 * label_df$yrange
  label_df$label <- paste0("mean ", fmt_stat(label_df$mean), "\nSD ", fmt_stat(label_df$sd))
  label_df
}

group_annot <- group_summary
group_annot$metric <- factor(metric_labels[group_annot$metric], levels = unname(metric_labels))
group_annot$roh_min_kb <- factor(group_annot$roh_min_kb, levels = min_kb_values, labels = paste0("min ", min_kb_values, " kb"))
group_annot <- add_label_positions(group_annot, c("roh_min_kb"))

clade_annot <- clade_summary
clade_annot$metric <- factor(metric_labels[clade_annot$metric], levels = unname(metric_labels))
clade_annot$roh_min_kb <- factor(clade_annot$roh_min_kb, levels = min_kb_values, labels = paste0("min ", min_kb_values, " kb"))
clade_annot <- add_label_positions(clade_annot, c("roh_min_kb"))

role_annot <- role_by_clade_summary
role_annot$metric <- factor(metric_labels[role_annot$metric], levels = unname(metric_labels))
role_annot$roh_min_kb <- factor(role_annot$roh_min_kb, levels = min_kb_values, labels = paste0("min ", min_kb_values, " kb"))
role_annot <- role_annot[role_annot$metric %in% c("F_ROH", "Total ROH (Mb)", "ROH >=500 kb (Mb)"), ]
role_annot <- add_label_positions(role_annot, c("roh_min_kb", "broad_clade"))

p1 <- ggplot(plot_long, aes(x = group_label, y = value, fill = group_id)) +
  geom_violin(width = 0.82, alpha = 0.75, color = "grey25", linewidth = 0.25, scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.88, color = "grey20", linewidth = 0.25) +
  geom_jitter(aes(color = group_id), width = 0.12, size = 0.8, alpha = 0.55, show.legend = FALSE) +
  geom_text(
    data = group_annot,
    aes(x = group_label, y = label_y, label = label),
    inherit.aes = FALSE,
    size = 2.0,
    lineheight = 0.88,
    color = "grey15"
  ) +
  facet_grid(metric ~ roh_min_kb, scales = "free_y") +
  scale_fill_manual(values = group_palette, guide = "none") +
  scale_color_manual(values = group_palette, guide = "none") +
  labs(x = NULL, y = NULL, title = "ROH by six focal clades") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1),
    strip.background = element_rect(fill = "grey92", color = "grey70"),
    plot.title = element_text(face = "bold")
  )
ggsave(file.path(plot_dir, "six_focal_roh_metrics_violin_by_group.pdf"), p1, width = 13.5, height = 11.0, useDingbats = FALSE, bg = "white")
ggsave(file.path(plot_dir, "six_focal_roh_metrics_violin_by_group.png"), p1, width = 13.5, height = 11.0, dpi = 220, bg = "white")

bar_dat <- group_summary[group_summary$metric %in% c("F_ROH", "total_roh_mb", "long_roh_mb_ge500kb"), ]
bar_dat$metric_label <- factor(metric_labels[bar_dat$metric], levels = metric_labels[c("F_ROH", "total_roh_mb", "long_roh_mb_ge500kb")])
bar_dat$roh_min_kb <- factor(bar_dat$roh_min_kb, levels = min_kb_values, labels = paste0("min ", min_kb_values, " kb"))
p2 <- ggplot(bar_dat, aes(x = group_label, y = mean, fill = group_id)) +
  geom_col(width = 0.72, color = "grey25", linewidth = 0.25) +
  geom_errorbar(aes(ymin = pmax(0, mean - sd), ymax = mean + sd), width = 0.18, linewidth = 0.25) +
  geom_text(aes(label = paste0("mean ", fmt_stat(mean), "\nSD ", fmt_stat(sd)), y = mean + sd), vjust = -0.15, size = 2.2, lineheight = 0.9, color = "grey15") +
  facet_grid(metric_label ~ roh_min_kb, scales = "free_y") +
  scale_fill_manual(values = group_palette, guide = "none") +
  labs(x = NULL, y = "Mean +/- SD", title = "Mean ROH by six focal clades") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1),
    strip.background = element_rect(fill = "grey92", color = "grey70"),
    plot.title = element_text(face = "bold")
  )
ggsave(file.path(plot_dir, "six_focal_roh_mean_bars_by_group.pdf"), p2, width = 13.5, height = 8.5, useDingbats = FALSE, bg = "white")
ggsave(file.path(plot_dir, "six_focal_roh_mean_bars_by_group.png"), p2, width = 13.5, height = 8.5, dpi = 220, bg = "white")

clade_long <- plot_long
p3 <- ggplot(clade_long, aes(x = broad_clade, y = value, fill = broad_clade)) +
  geom_violin(width = 0.82, alpha = 0.75, color = "grey25", linewidth = 0.25, scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.88, color = "grey20", linewidth = 0.25) +
  geom_jitter(aes(color = broad_clade), width = 0.12, size = 0.8, alpha = 0.55, show.legend = FALSE) +
  geom_text(
    data = clade_annot,
    aes(x = broad_clade, y = label_y, label = label),
    inherit.aes = FALSE,
    size = 2.0,
    lineheight = 0.88,
    color = "grey15"
  ) +
  facet_grid(metric ~ roh_min_kb, scales = "free_y") +
  scale_fill_manual(values = clade_palette, guide = "none") +
  scale_color_manual(values = clade_palette, guide = "none") +
  labs(x = NULL, y = NULL, title = "ROH by coast, north, and south") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey92", color = "grey70"),
    plot.title = element_text(face = "bold")
  )
ggsave(file.path(plot_dir, "three_clade_roh_metrics_violin.pdf"), p3, width = 13.0, height = 10.5, useDingbats = FALSE, bg = "white")
ggsave(file.path(plot_dir, "three_clade_roh_metrics_violin.png"), p3, width = 13.0, height = 10.5, dpi = 220, bg = "white")

p4 <- ggplot(plot_long[plot_long$metric %in% c("F_ROH", "Total ROH (Mb)", "ROH >=500 kb (Mb)"), ],
             aes(x = role, y = value, fill = role)) +
  geom_violin(width = 0.8, alpha = 0.75, color = "grey25", linewidth = 0.25, scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.88, color = "grey20", linewidth = 0.25) +
  geom_jitter(aes(color = role), width = 0.10, size = 0.8, alpha = 0.55, show.legend = FALSE) +
  geom_text(
    data = role_annot,
    aes(x = role, y = label_y, label = label),
    inherit.aes = FALSE,
    size = 2.0,
    lineheight = 0.88,
    color = "grey15"
  ) +
  facet_grid(metric + roh_min_kb ~ broad_clade, scales = "free_y") +
  scale_fill_manual(values = role_palette, guide = "none") +
  scale_color_manual(values = role_palette, guide = "none") +
  labs(x = NULL, y = NULL, title = "ROH ancestral vs derived within clades") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey92", color = "grey70"),
    plot.title = element_text(face = "bold")
  )
ggsave(file.path(plot_dir, "roh_ancestral_derived_by_clade_violin.pdf"), p4, width = 9.5, height = 12.0, useDingbats = FALSE, bg = "white")
ggsave(file.path(plot_dir, "roh_ancestral_derived_by_clade_violin.png"), p4, width = 9.5, height = 12.0, dpi = 220, bg = "white")

if (nrow(bin_summary)) {
  p5 <- ggplot(bin_summary, aes(x = group_label, y = length_mb_per_sample, fill = length_bin)) +
    geom_col(width = 0.72, color = "grey25", linewidth = 0.2) +
    scale_fill_manual(values = c("100-300 kb" = "#A6CEE3", "300-500 kb" = "#1F78B4", ">500 kb" = "#B2DF8A"), name = "ROH length") +
    labs(
      x = NULL,
      y = "Mean ROH length per sample (Mb)",
      title = "Sample-size-scaled ROH length classes from min 100 kb ROH calls"
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 35, hjust = 1),
      legend.position = "right",
      plot.title = element_text(face = "bold")
    )
  ggsave(file.path(plot_dir, "six_focal_roh_length_bin_stacked_bars.pdf"), p5, width = 9.5, height = 9.5, useDingbats = FALSE, bg = "white")
  ggsave(file.path(plot_dir, "six_focal_roh_length_bin_stacked_bars.png"), p5, width = 9.5, height = 9.5, dpi = 220, bg = "white")
}

message("Wrote ROH tables and plots to: ", out)
