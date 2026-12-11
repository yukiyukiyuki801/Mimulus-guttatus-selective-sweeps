#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
})

base_dir <- "/home/ps2327/ycga_work/mimulus/ch4"
fm_dir <- file.path(base_dir, "fastmixture_shared_snps_10rep")
fam_file <- file.path(base_dir, "fastmixture_shared_snps/guttatus_4fold_ldpruned_667.fam")
best_file <- file.path(fm_dir, "guttatus_4fold_ldpruned_667.10rep.best_by_k.tsv")
all_reps_file <- file.path(fm_dir, "guttatus_4fold_ldpruned_667.10rep.all_replicates.tsv")
annotation_file <- file.path(
  base_dir,
  "iqtree_plus_porch/clade_annotation/939_with_population_names_with_iqtree_porch_clades.csv"
)
out_dir <- file.path(base_dir, "fastmixture_shared_snps_10rep/plots_iqtree_clade_order")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

component_palette <- c(
  "#D95F5F", # K2 southern anchor
  "#1F78B4", # K2 northern anchor
  "#E69F00",
  "#009E73",
  "#CC79A7",
  "#F0E442",
  "#56B4E9",
  "#8B5A2B",
  "#7B3294",
  "#A6D854",
  "#E7298A",
  "#66A61E",
  "#E6AB02",
  "#A6761D",
  "#666666"
)

best <- read_tsv(best_file, show_col_types = FALSE) %>%
  arrange(K)
all_reps <- read_tsv(all_reps_file, show_col_types = FALSE) %>%
  arrange(K, seed)

fam <- read_tsv(
  fam_file,
  col_names = c("FID", "IID", "father", "mother", "sex", "phenotype"),
  show_col_types = FALSE
) %>%
  mutate(sample_index = row_number())

annotation <- read_csv(annotation_file, show_col_types = FALSE) %>%
  filter(
    final_classification == "guttatus",
    iqtree_major_clade %in% c("southern", "northern")
  ) %>%
  distinct(BAM, .keep_all = TRUE) %>%
  mutate(
    Lat = as.numeric(Lat),
    population_label = if_else(!is.na(PopCode) & PopCode != "", PopCode, as.character(new_pop))
  )

sample_meta <- fam %>%
  left_join(annotation, by = c("IID" = "BAM"))

missing_meta <- sample_meta %>%
  filter(is.na(iqtree_major_clade)) %>%
  select(sample_index, FID, IID)

write_tsv(missing_meta, file.path(out_dir, "fastmixture_samples_missing_iqtree_clade_annotation.tsv"))

if (nrow(missing_meta) > 0) {
  stop("Some fastmixture samples did not match IQ-TREE clade annotation. See missing annotation TSV.", call. = FALSE)
}

pop_order <- sample_meta %>%
  group_by(iqtree_major_clade, population_label) %>%
  summarize(
    pop_lat = median(Lat, na.rm = TRUE),
    pop_long = median(Long, na.rm = TRUE),
    n_samples = n(),
    .groups = "drop"
  ) %>%
  arrange(factor(iqtree_major_clade, levels = c("southern", "northern")), pop_lat, pop_long, population_label) %>%
  group_by(iqtree_major_clade) %>%
  mutate(pop_order = row_number()) %>%
  ungroup()

gap_width <- 10 / 3
sample_order <- sample_meta %>%
  left_join(pop_order, by = c("iqtree_major_clade", "population_label")) %>%
  arrange(factor(iqtree_major_clade, levels = c("southern", "northern")), pop_order, Lat, Long, IID) %>%
  mutate(
    order_no_gap = row_number(),
    x = if_else(iqtree_major_clade == "northern", order_no_gap + gap_width, order_no_gap),
    clade_label = recode(iqtree_major_clade, southern = "Southern clade", northern = "Northern clade")
  )

southern_max <- max(sample_order$x[sample_order$iqtree_major_clade == "southern"])
northern_min <- min(sample_order$x[sample_order$iqtree_major_clade == "northern"])
gap_mid <- mean(c(southern_max, northern_min))

label_df <- sample_order %>%
  group_by(iqtree_major_clade, population_label) %>%
  summarize(
    x = mean(x),
    n_samples = n(),
    lat = median(Lat, na.rm = TRUE),
    .groups = "drop"
  )

read_q <- function(path, k) {
  q <- read_table(path, col_names = paste0("raw", seq_len(k)), show_col_types = FALSE)
  if (nrow(q) != nrow(sample_meta)) {
    stop("Q row count does not match FAM sample count for: ", path, call. = FALSE)
  }
  as.matrix(q)
}

align_components <- function(q_by_k, meta) {
  aligned <- list()
  component_map <- list()

  q2 <- q_by_k[["2"]]
  southern_means <- colMeans(q2[meta$iqtree_major_clade == "southern", , drop = FALSE])
  northern_means <- colMeans(q2[meta$iqtree_major_clade == "northern", , drop = FALSE])
  southern_col <- which.max(southern_means - northern_means)
  northern_col <- setdiff(seq_len(ncol(q2)), southern_col)[1]
  ordered_cols <- c(southern_col, northern_col)
  aligned[["2"]] <- q2[, ordered_cols, drop = FALSE]
  colnames(aligned[["2"]]) <- c("C01", "C02")
  component_map[["2"]] <- tibble(K = 2, raw_component = ordered_cols, aligned_component = c("C01", "C02"))

  used_count <- 2
  for (k in sort(as.integer(names(q_by_k)))[sort(as.integer(names(q_by_k))) > 2]) {
    prev <- aligned[[as.character(k - 1)]]
    cur <- q_by_k[[as.character(k)]]
    cors <- abs(cor(cur, prev))
    matches <- tibble(
      raw_component = integer(),
      aligned_component = character(),
      score = numeric()
    )
    available_raw <- seq_len(ncol(cur))
    available_prev <- colnames(prev)

    while (length(available_prev) > 0 && length(available_raw) > 0) {
      sub <- cors[available_raw, available_prev, drop = FALSE]
      hit <- which(sub == max(sub, na.rm = TRUE), arr.ind = TRUE)[1, ]
      raw_hit <- available_raw[hit[1]]
      prev_hit <- available_prev[hit[2]]
      matches <- bind_rows(matches, tibble(raw_component = raw_hit, aligned_component = prev_hit, score = sub[hit[1], hit[2]]))
      available_raw <- setdiff(available_raw, raw_hit)
      available_prev <- setdiff(available_prev, prev_hit)
    }

    new_raw <- setdiff(seq_len(ncol(cur)), matches$raw_component)
    if (length(new_raw) > 0) {
      # New split components are ordered from south to north by weighted mean latitude.
      new_order <- tibble(raw_component = new_raw) %>%
        rowwise() %>%
        mutate(weighted_lat = weighted.mean(meta$Lat, cur[, raw_component], na.rm = TRUE)) %>%
        ungroup() %>%
        arrange(weighted_lat)
      for (raw in new_order$raw_component) {
        used_count <- used_count + 1
        matches <- bind_rows(matches, tibble(raw_component = raw, aligned_component = sprintf("C%02d", used_count), score = NA_real_))
      }
    }

    ordered <- matches %>%
      mutate(aligned_order = as.integer(str_remove(aligned_component, "^C"))) %>%
      arrange(aligned_order)

    aligned[[as.character(k)]] <- cur[, ordered$raw_component, drop = FALSE]
    colnames(aligned[[as.character(k)]]) <- ordered$aligned_component
    component_map[[as.character(k)]] <- ordered %>%
      transmute(K = k, raw_component, aligned_component, match_score = score)
  }

  list(aligned = aligned, map = bind_rows(component_map))
}

q_by_k <- setNames(
  lapply(seq_len(nrow(best)), function(i) read_q(best$q_path[i], best$K[i])),
  as.character(best$K)
)

aligned <- align_components(q_by_k, sample_meta)
component_map <- aligned$map %>%
  mutate(
    aligned_component = case_when(
      K >= 3 & aligned_component == "C01" ~ "C02",
      K >= 3 & aligned_component == "C02" ~ "C01",
      TRUE ~ aligned_component
    )
  ) %>%
  mutate(color = component_palette[as.integer(str_remove(aligned_component, "^C"))])

for (k_chr in names(aligned$aligned)) {
  if (as.integer(k_chr) >= 3) {
    cols <- colnames(aligned$aligned[[k_chr]])
    cols[cols == "C01"] <- "TMP_C01"
    cols[cols == "C02"] <- "C01"
    cols[cols == "TMP_C01"] <- "C02"
    colnames(aligned$aligned[[k_chr]]) <- cols
  }
}

write_tsv(component_map, file.path(out_dir, "fastmixture_best_by_k_component_alignment.tsv"))
write_tsv(best, file.path(out_dir, "fastmixture_best_by_k_used_runs.tsv"))
write_tsv(sample_order, file.path(out_dir, "fastmixture_sample_plot_order.tsv"))
write_tsv(label_df, file.path(out_dir, "fastmixture_population_label_positions.tsv"))

plot_df <- bind_rows(lapply(names(aligned$aligned), function(k_chr) {
  q <- aligned$aligned[[k_chr]]
  as_tibble(q) %>%
    mutate(sample_index = seq_len(nrow(q)), K = paste0("K=", k_chr)) %>%
    pivot_longer(starts_with("C"), names_to = "component", values_to = "ancestry")
})) %>%
  left_join(sample_order %>% select(sample_index, IID, x, iqtree_major_clade, population_label), by = "sample_index") %>%
  arrange(as.integer(str_remove(K, "^K=")), x, component) %>%
  group_by(K, sample_index) %>%
  mutate(
    ymin = cumsum(lag(ancestry, default = 0)),
    ymax = cumsum(ancestry)
  ) %>%
  ungroup() %>%
  mutate(K_num = as.integer(str_remove(K, "^K=")))

write_tsv(plot_df, file.path(out_dir, "fastmixture_best_by_k_plot_data.tsv"))

component_colors <- setNames(component_palette, sprintf("C%02d", seq_along(component_palette)))

k_levels <- paste0("K=", sort(best$K))
plot_df$K <- factor(plot_df$K, levels = k_levels)

clade_df <- tibble(
  x = c(mean(sample_order$x[sample_order$iqtree_major_clade == "southern"]), mean(sample_order$x[sample_order$iqtree_major_clade == "northern"])),
  label = c("Southern clade", "Northern clade")
)

p <- ggplot(plot_df, aes(x = x)) +
  geom_rect(
    aes(
      xmin = x - 0.5,
      xmax = x + 0.5,
      ymin = ymin,
      ymax = ymax,
      fill = component
    ),
    linewidth = 0
  ) +
  geom_vline(xintercept = gap_mid, color = "white", linewidth = 1.2) +
  facet_grid(K ~ ., switch = "y") +
  scale_fill_manual(values = component_colors, drop = FALSE, guide = "none") +
  scale_x_continuous(
    breaks = label_df$x,
    labels = label_df$population_label,
    expand = expansion(mult = c(0.002, 0.002))
  ) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 1.12), clip = "off") +
  labs(x = NULL, y = "Ancestry proportion") +
  theme_classic(base_size = 9) +
  theme(
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(angle = 0, size = 8),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 3.2),
    axis.text.y = element_text(size = 6),
    axis.title.y = element_text(size = 9),
    axis.ticks.x = element_blank(),
    panel.spacing.y = unit(0.05, "lines"),
    plot.margin = margin(6, 6, 38, 6)
  ) +
  geom_text(
    data = clade_df,
    aes(x = x, y = 1.08, label = label),
    inherit.aes = FALSE,
    size = 3,
    fontface = "bold"
  )

ggsave(
  file.path(out_dir, "fastmixture_best_by_k_iqtree_clade_latitude_order.pdf"),
  p,
  width = 18,
  height = 12,
  limitsize = FALSE
)
ggsave(
  file.path(out_dir, "fastmixture_best_by_k_K02_to_K15_iqtree_clade_latitude_order.pdf"),
  p,
  width = 18,
  height = 12,
  limitsize = FALSE
)
ggsave(
  file.path(out_dir, "fastmixture_best_by_k_iqtree_clade_latitude_order.png"),
  p,
  width = 18,
  height = 12,
  dpi = 300,
  limitsize = FALSE
)

for (k in sort(best$K)) {
  one <- plot_df %>% filter(K == paste0("K=", k))
  pk <- ggplot(one, aes(x = x)) +
    geom_rect(
      aes(xmin = x - 0.5, xmax = x + 0.5, ymin = ymin, ymax = ymax, fill = component),
      linewidth = 0
    ) +
    geom_vline(xintercept = gap_mid, color = "white", linewidth = 1.2) +
    scale_fill_manual(values = component_colors, drop = FALSE, guide = "none") +
    scale_x_continuous(breaks = label_df$x, labels = label_df$population_label, expand = expansion(mult = c(0.002, 0.002))) +
    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1.12), clip = "off") +
    labs(x = NULL, y = "Ancestry proportion", title = paste0("fastmixture ", "K=", k)) +
    theme_classic(base_size = 9) +
    theme(
      plot.title = element_text(hjust = 0.5),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 3.2),
      axis.text.y = element_text(size = 7),
      axis.title.y = element_text(size = 9),
      axis.ticks.x = element_blank(),
      plot.margin = margin(6, 6, 38, 6)
    ) +
    geom_text(
      data = clade_df,
      aes(x = x, y = 1.08, label = label),
      inherit.aes = FALSE,
      size = 3,
      fontface = "bold"
    )

  ggsave(file.path(out_dir, sprintf("fastmixture_best_K%02d_iqtree_clade_latitude_order.pdf", k)), pk, width = 18, height = 4, limitsize = FALSE)
  ggsave(file.path(out_dir, sprintf("fastmixture_best_K%02d_iqtree_clade_latitude_order.png", k)), pk, width = 18, height = 4, dpi = 300, limitsize = FALSE)
}

cv_summary <- all_reps %>%
  group_by(K) %>%
  summarize(
    n_reps = n(),
    mean_cv_error = mean(cv_error, na.rm = TRUE),
    sd_cv_error = sd(cv_error, na.rm = TRUE),
    min_cv_error = min(cv_error, na.rm = TRUE),
    best_seed = seed[which.min(cv_error)],
    .groups = "drop"
  )

write_tsv(all_reps, file.path(out_dir, "fastmixture_10rep_all_cv_errors.tsv"))
write_tsv(cv_summary, file.path(out_dir, "fastmixture_10rep_cv_by_k_summary.tsv"))

cv_plot <- ggplot(cv_summary, aes(x = K, y = mean_cv_error)) +
  geom_line(linewidth = 0.5, color = "grey45") +
  geom_point(size = 2.4, color = "grey25", fill = "grey70", shape = 21, stroke = 0.35) +
  scale_x_continuous(breaks = cv_summary$K) +
  theme_classic(base_size = 11) +
  labs(
    x = "K",
    y = "CV error",
    title = "fastmixture CV error across 10 replicates"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4)
  )

ggsave(file.path(out_dir, "fastmixture_10rep_cv_error_by_k.pdf"), cv_plot, width = 6.8, height = 4.6)
ggsave(file.path(out_dir, "fastmixture_10rep_cv_error_by_k.png"), cv_plot, width = 6.8, height = 4.6, dpi = 300)

summary_tbl <- tibble(
  metric = c("samples", "southern_samples", "northern_samples", "unique_population_labels", "k_min", "k_max", "clade_gap_width", "cv_replicates_per_k"),
  value = c(
    nrow(sample_order),
    sum(sample_order$iqtree_major_clade == "southern"),
    sum(sample_order$iqtree_major_clade == "northern"),
    nrow(label_df),
    min(best$K),
    max(best$K),
    gap_width,
    min(cv_summary$n_reps)
  )
)
write_tsv(summary_tbl, file.path(out_dir, "fastmixture_plot_summary.tsv"))
print(summary_tbl)
