# S3 Fig, local FEEMS migration per sampled grid node along latitude and in the six focal groups.
# Data: population_structure/feems_site_migration_20261210 (software/site_migration.R; CV-selected FEEMS fit of Fig 1B, 662 plants).
# Local migration = mean log10(w / mean w) of the edges touching a node; one point per sampled node (sites on one node share its value).
# A: latitude, Spearman rho per clade (node clade = majority clade). B: nodes of the six focal groups, 10,000-permutation test der vs anc.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204"); M <- file.path(F, "population_structure/feems_site_migration_20261210/results")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R")); B <- 8
nd <- read.delim(file.path(M, "node_local_migration_selected.tsv")); nd$clade <- factor(nd$clade, levels = c("North", "South", "Coast"))
gn <- read.delim(file.path(M, "group_nodes_selected.tsv")); gn$g <- factor(to_cf(gn$g), levels = GROUP_ORDER); gn$clade <- factor(gn$clade, levels = c("North", "South", "Coast"))
lt <- read.delim(file.path(M, "latitude_tests.tsv")); lt <- lt[lt$fit == "selected" & lt$clade != "All", ]
tt <- read.delim(file.path(M, "group_tests.tsv")); tt <- tt[tt$fit == "selected", ]; tt$clade <- factor(tt$clade, levels = levels(gn$clade))
stopifnot(nrow(nd) == 149, sum(nd$n_plants) == 662)
fp <- function(p) ifelse(p < 1e-4, "p < 0.0001", sprintf("p = %.2g", p))
lt$lab <- sprintf("%s: rho = %.2f, %s", lt$clade, lt$rho_latitude, fp(lt$p_latitude))
pA <- ggplot(nd, aes(lat, local_migration, colour = clade)) + geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_point(size = 1.2, alpha = 0.75) + geom_smooth(method = "loess", se = FALSE, linewidth = 0.5, formula = y ~ x, span = 0.9) +
  scale_colour_manual(values = CLADE, name = NULL) + labs(x = "Latitude (°N)", y = "Local migration\nlog10(w / mean w)", subtitle = paste(lt$lab, collapse = "\n")) +
  theme_ch4(B) + small8 + theme(legend.position = "none", plot.subtitle = element_text(size = B))
tt$lab <- ifelse(tt$p_permutation < 0.001, "perm. p < 0.001", sprintf("perm. p = %.2f", tt$p_permutation))
gn$lin <- ifelse(grepl("core", gn$g), "core", "frontier")
pB <- ggplot(gn, aes(lin, local, colour = g)) + geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_boxplot(fill = NA, width = 0.6, outlier.shape = NA, linewidth = 0.35) +
  geom_point(aes(shape = g), position = position_jitter(width = 0.12, height = 0, seed = 1), size = 1.2, fill = "white") +
  geom_text(data = tt, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE, vjust = 1.3, size = TXT) + facet_wrap(~ clade, nrow = 1) +
  scale_colour_manual(values = GROUP, guide = "none") + scale_shape_manual(values = c("North core" = 16, "North frontier" = 1, "South core" = 15, "South frontier" = 0, "Coast core" = 17, "Coast frontier" = 2), guide = "none") +
  scale_y_continuous(expand = expansion(c(0.05, 0.15))) + labs(x = NULL, y = "Local migration\nlog10(w / mean w)") + theme_ch4(B) + small8
fig <- (pA | pB) + plot_layout(widths = c(1.2, 1)) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 10, family = "Helvetica"))
OUTD <- Sys.getenv("OUTD", file.path(O, "figures"))
ggsave(file.path(OUTD, "S3_Fig_feems_local_migration.png"), fig, width = 7.5, height = 3.3, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(OUTD, "S3_Fig_feems_local_migration.pdf"), fig, width = 7.5, height = 3.3, device = grDevices::cairo_pdf)
cat("done\n")
