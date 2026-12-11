#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("usage: 342_plot_sift4g_porch_polarized_load.R <out_prefix> <plot_dir>")
}

out_prefix <- args[[1]]
plot_dir <- args[[2]]
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(ggplot2)
})

read_tsv <- function(path) read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

group_total <- read_tsv(paste0(out_prefix, ".per_group_total_load_ratios.tsv"))
ind_ratio <- read_tsv(paste0(out_prefix, ".per_individual_load_ratios.tsv"))

ratio_cats <- c("lof", "deleterious", "severe_deleterious", "tolerated")
group_order <- c(
  "coast_anc_node997", "coast_der_node1057",
  "south_anc_node1145_noSCH", "south_der_node1194",
  "north_anc_node672", "north_der_node968"
)
cat_labels <- c(
  lof = "LOF / synonymous",
  deleterious = "SIFT <= 0.05 / synonymous",
  severe_deleterious = "SIFT <= 0.01 / synonymous",
  tolerated = "SIFT > 0.05 / synonymous"
)

group_total <- group_total[group_total$category %in% ratio_cats, ]
group_total$group <- factor(group_total$group, levels = group_order)
group_total$category <- factor(group_total$category, levels = ratio_cats, labels = cat_labels[ratio_cats])
group_total$ratio_to_synonymous <- as.numeric(group_total$ratio_to_synonymous)

p1 <- ggplot(group_total, aes(group, ratio_to_synonymous, fill = group)) +
  geom_col(width = 0.78, color = "grey20", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.3f", ratio_to_synonymous)), angle = 90, hjust = -0.1, size = 2.4) +
  facet_wrap(~category, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c(
    coast_anc_node997 = "#2A9D8F",
    coast_der_node1057 = "#2A9D8F",
    south_anc_node1145_noSCH = "#E76F51",
    south_der_node1194 = "#E76F51",
    north_anc_node672 = "#457B9D",
    north_der_node968 = "#457B9D"
  ), guide = "none") +
  labs(x = NULL, y = "Group-total ratio to derived synonymous dosage") +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey92", color = "grey60"),
    panel.grid.minor = element_blank(),
    plot.margin = margin(8, 16, 8, 8)
  ) +
  coord_cartesian(clip = "off")

ind_ratio <- ind_ratio[ind_ratio$category %in% ratio_cats, ]
ind_ratio <- ind_ratio[ind_ratio$ratio_to_synonymous != "NA", ]
ind_ratio$ratio_to_synonymous <- as.numeric(ind_ratio$ratio_to_synonymous)
ind_ratio$group <- factor(ind_ratio$group, levels = group_order)
ind_ratio$category <- factor(ind_ratio$category, levels = ratio_cats, labels = cat_labels[ratio_cats])

p2 <- ggplot(ind_ratio, aes(group, ratio_to_synonymous, fill = group)) +
  geom_violin(width = 0.82, scale = "width", color = "grey25", linewidth = 0.25, na.rm = TRUE) +
  geom_boxplot(width = 0.18, outlier.shape = NA, color = "grey20", fill = "white", alpha = 0.75, na.rm = TRUE) +
  facet_wrap(~category, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c(
    coast_anc_node997 = "#2A9D8F",
    coast_der_node1057 = "#2A9D8F",
    south_anc_node1145_noSCH = "#E76F51",
    south_der_node1194 = "#E76F51",
    north_anc_node672 = "#457B9D",
    north_der_node968 = "#457B9D"
  ), guide = "none") +
  labs(x = NULL, y = "Per-individual ratio to derived synonymous dosage") +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "grey92", color = "grey60"),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(plot_dir, "sift4g_porch_polarized_group_total_load_ratios.pdf"), p1, width = 10.5, height = 7.2)
ggsave(file.path(plot_dir, "sift4g_porch_polarized_group_total_load_ratios.png"), p1, width = 10.5, height = 7.2, dpi = 300)
ggsave(file.path(plot_dir, "sift4g_porch_polarized_per_individual_load_ratios.pdf"), p2, width = 10.5, height = 7.2)
ggsave(file.path(plot_dir, "sift4g_porch_polarized_per_individual_load_ratios.png"), p2, width = 10.5, height = 7.2, dpi = 300)
