#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(purrr)
})

base <- Sys.getenv("BASE", "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4")
out <- Sys.getenv("OUT", file.path(base, "selection_scans/ld_decay_six_focal_poplddecay"))
plot_dir <- file.path(out, "plots")
summary_dir <- file.path(out, "summary")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

files <- c(
  list.files(file.path(out, "by_chr"), pattern = "\\.stat\\.gz$", full.names = TRUE),
  list.files(file.path(out, "by_chr"), pattern = "\\.stat$", full.names = TRUE)
)
files <- files[file.exists(files)]
stopifnot(length(files) > 0)

read_stat <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  x <- suppressWarnings(read.table(con, header = FALSE, comment.char = "#", stringsAsFactors = FALSE))
  if (ncol(x) < 2 || nrow(x) == 0) return(NULL)
  nm <- basename(path)
  group <- sub("\\.Chr_.*$", "", nm)
  chr <- sub("^.*\\.(Chr_[0-9]+)\\.max.*$", "\\1", nm)
  tibble(group_id = group, chromosome = chr, distance_bp = as.numeric(x[[1]]), r2 = as.numeric(x[[2]]))
}

dat <- bind_rows(map(files, read_stat)) %>%
  filter(is.finite(distance_bp), is.finite(r2), distance_bp >= 0, r2 >= 0)
write_tsv(dat, file.path(summary_dir, "six_focal_poplddecay_by_chr.tsv"))

bin_dat <- dat %>%
  mutate(distance_kb = distance_bp / 1000,
         bin_kb = floor(distance_kb / 5) * 5) %>%
  group_by(group_id, chromosome, bin_kb) %>%
  summarise(mean_r2 = mean(r2, na.rm = TRUE), n_pairs = n(), .groups = "drop")
write_tsv(bin_dat, file.path(summary_dir, "six_focal_poplddecay_5kb_bins_by_chr.tsv"))

plot_dat <- bin_dat %>%
  group_by(group_id, bin_kb) %>%
  summarise(mean_r2 = weighted.mean(mean_r2, w = pmax(n_pairs, 1), na.rm = TRUE),
            n_pairs = sum(n_pairs), .groups = "drop")
write_tsv(plot_dat, file.path(summary_dir, "six_focal_poplddecay_5kb_bins_group_mean.tsv"))

labels <- c(
  coast_anc_node997 = "Coast ancestral",
  coast_der_node1057 = "Coast derived",
  north_anc_node672 = "North ancestral",
  north_der_node968 = "North derived",
  south_anc_node1145_noSCH = "South ancestral",
  south_der_node1194 = "South derived"
)

p1 <- ggplot(plot_dat, aes(bin_kb, mean_r2, color = group_id)) +
  geom_line(linewidth = 0.8) +
  scale_color_brewer(palette = "Dark2", labels = labels, name = "Group") +
  labs(x = "Distance between SNPs (kb)", y = expression(mean~r^2), title = "LD decay by focal group") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

p2 <- ggplot(bin_dat, aes(bin_kb, mean_r2, group = chromosome)) +
  geom_line(alpha = 0.25, linewidth = 0.3, color = "grey45") +
  stat_summary(aes(group = group_id), fun = mean, geom = "line", linewidth = 1, color = "#1f2937") +
  facet_wrap(~group_id, labeller = as_labeller(labels)) +
  labs(x = "Distance between SNPs (kb)", y = expression(mean~r^2), title = "LD decay by chromosome") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))

ggsave(file.path(plot_dir, "six_focal_ld_decay_group_overlay.pdf"), p1, width = 8, height = 5)
ggsave(file.path(plot_dir, "six_focal_ld_decay_group_overlay.png"), p1, width = 8, height = 5, dpi = 300)
ggsave(file.path(plot_dir, "six_focal_ld_decay_by_chr_facets.pdf"), p2, width = 11, height = 7)
ggsave(file.path(plot_dir, "six_focal_ld_decay_by_chr_facets.png"), p2, width = 11, height = 7, dpi = 300)

message("Wrote LD summaries to ", summary_dir)
