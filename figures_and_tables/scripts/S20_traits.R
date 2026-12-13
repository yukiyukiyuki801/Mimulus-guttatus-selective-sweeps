# S20 Fig "Common-garden traits of the six focal groups", rebuilt in the style of the user's
# morphology figures (selection_scans/morphology_six_groups_20261204/software/06_focused_figures.R, F1-F3): same data,
# statistics and plotting grammar; only text size (8 pt), panel arrangement and figure size changed for PLOS Biology.
#   A  F1: six-group trait PCA (16 traits, greenhouse-adjusted, imputed; 103 plants), 68% normal ellipses, 8 longest loading arrows.
#   B  F2: PC1-PC4 scores per group (violin + box + points); derived vs ancestral within clade (mixed model score ~ clade x lineage +
#      (1|population), Kenward-Roger), results/F2_PCscore_der_vs_anc.tsv.
#   C  F3: nine polygenic / ecologically important traits, raw values (violin + box + points); derived vs ancestral from the primary
#      per-trait mixed models (trait ~ clade x lineage + Batch + (1|pop) + (1|Bench) + (1|Tray)), results/F3_selected_traits_der_vs_anc.tsv.
#   Stars = per-contrast p as in the original figures (* < 0.05, ** < 0.01, *** < 0.001, n.s.); exact p and BH q are in S16 and S17 Tables.
# The previous all-27-trait S16 version is archived as software/archive_20261210/S17_traits_all27_points.R.
# Run: module load R/4.4.1-foss-2022b; Rscript software/S21_traits.R
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg); library(ggrepel)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
M <- file.path(F, "selection_scans/morphology_six_groups_20261204")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R")); B <- 8
P <- readRDS(file.path(M, "results/prepared.rds")); g <- P$g
trait_lab <- c(Flowering = "Flowering time", germ_time = "Germination time", Node = "Node of first flower", Stolons = "Stolons",
               Internode12 = "Internode 1-2", Internode23 = "Internode 2-3", StemThick = "Stem thickness", FloralPC1 = "Floral size PC1",
               PistilStamen = "Pistil - stamen", proportion.absorbing = "UV-absorbing proportion", gs = "gs (baseline)", sla = "SLA",
               d13C = "d13C", d15N = "d15N", CN = "C:N", stomata_density = "Stomatal density", Stomata_length = "Stomatal length",
               trichomes = "Trichomes", Lobing = "Leaf lobing", tlp = "Turgor loss point", Wilt = "Wilt", Gs_wilt = "gs at wilt")
star <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "n.s."))))
cx <- c(North = 1.5, South = 3.5, Coast = 5.5)
gsc <- list(scale_colour_manual(values = GROUP, name = NULL), scale_fill_manual(values = GROUP, name = NULL),
            scale_shape_manual(values = setNames(c(16, 1, 15, 0, 17, 2), GROUP_ORDER), name = NULL))   # solid = ancestral, open = derived (as F3)
vio <- function(d) list(geom_violin(aes(fill = g), colour = NA, alpha = 0.35, scale = "width"),
                       geom_boxplot(aes(colour = g), width = 0.22, outlier.shape = NA, fill = NA, linewidth = 0.35),
                       geom_point(aes(colour = g, shape = g), position = position_jitter(width = 0.1, height = 0, seed = 1), size = 0.8, stroke = 0.4))

# ---- A trait PCA biplot (F1) ----
S <- read.delim(file.path(M, "results/PCA_six_groups_scores.tsv")); S$g <- factor(to_cf(S$group_label), levels = GROUP_ORDER)
L <- read.delim(file.path(M, "results/PCA_six_groups_loadings.tsv")); V <- read.delim(file.path(M, "results/PCA_six_groups_variance.tsv"))
L$len <- sqrt(L$PC1^2 + L$PC2^2); L <- L[order(-L$len), ][1:8, ]; L$lab <- trait_lab[L$trait]
sc <- 0.85 * max(abs(c(S$PC1, S$PC2))) / max(L$len); L$x <- L$PC1 * sc; L$y <- L$PC2 * sc
pA <- ggplot(S, aes(PC1, PC2)) +
  stat_ellipse(aes(colour = g, linetype = g), level = 0.68, linewidth = 0.5) +
  geom_point(aes(colour = g, shape = g, fill = g), size = 1.4, stroke = 0.5) +
  geom_segment(data = L, aes(0, 0, xend = x, yend = y), arrow = arrow(length = unit(0.12, "cm")), colour = "grey30", linewidth = 0.35) +
  geom_text_repel(data = L, aes(x, y, label = lab), size = TXT, colour = "grey10", seed = 1, min.segment.length = 0.3, bg.color = "white", bg.r = 0.1) +
  scale_colour_manual(values = GROUP, name = NULL) + scale_shape_manual(values = setNames(group_shape(GROUP_ORDER), GROUP_ORDER), name = NULL) +
  scale_fill_manual(values = setNames(group_fill(GROUP_ORDER), GROUP_ORDER), name = NULL) +
  scale_linetype_manual(values = setNames(ifelse(grepl("core", GROUP_ORDER), "solid", "dashed"), GROUP_ORDER), name = NULL) +
  labs(x = sprintf("Trait PC1 (%.1f%%)", V$variance_pct[1]), y = sprintf("Trait PC2 (%.1f%%)", V$variance_pct[2])) + theme_ch4(B) +
  theme(legend.position = "right", legend.key.size = unit(0.35, "cm"))

# ---- B PC1-PC4 scores (F2) ----
res <- read.delim(file.path(M, "results/F2_PCscore_der_vs_anc.tsv"))
long <- do.call(rbind, lapply(paste0("PC", 1:4), function(pc) data.frame(PC = pc, g = S$g, score = S[[pc]])))
long$PCl <- paste0(long$PC, " (", V$variance_pct[match(long$PC, V$PC)], "%)")
mx <- aggregate(score ~ PC, long, max); rg <- aggregate(score ~ PC, long, function(v) diff(range(v)))
res$top <- mx$score[match(res$PC, mx$PC)]; res$r <- rg$score[match(res$PC, rg$PC)]; res$x <- cx[res$clade]; res$lab <- star(res$p)
res$PCl <- paste0(res$PC, " (", V$variance_pct[match(res$PC, V$PC)], "%)")
pB <- ggplot(long, aes(g, score)) + vio() +
  geom_segment(data = res, aes(x = x - 0.4, xend = x + 0.4, y = top + 0.06 * r, yend = top + 0.06 * r), linewidth = 0.3) +
  geom_text(data = res, aes(x, top + 0.09 * r, label = lab), size = TXT, vjust = 0) +
  facet_wrap(~ PCl, nrow = 1, scales = "free_y") + gsc + guides(colour = "none", fill = "none", shape = "none") +
  scale_x_discrete(labels = c("Nc", "Nf", "Sc", "Sf", "Cc", "Cf")) + scale_y_continuous(expand = expansion(c(0.05, 0.16))) +
  labs(x = NULL, y = "Trait PC score") + theme_ch4(B)

# ---- C selected traits (F3) ----
traits <- c("Flowering", "Node", "FloralPC1", "StemThick", "Stolons", "sla", "trichomes", "d13C", "proportion.absorbing")
units <- c(Flowering = "Flowering time (days)", Node = "Node of first flower", FloralPC1 = "Floral size (PC1)", StemThick = "Stem thickness",
           Stolons = "Stolons (count)", sla = "SLA", trichomes = "Trichome density", d13C = "d13C (WUE)", proportion.absorbing = "UV-absorbing proportion")
six <- !is.na(g$group_label)
vals <- do.call(rbind, lapply(traits, function(v) data.frame(trait = v, g = g$group_label[six], value = if (v == "FloralPC1") P$G[[v]][six] else g[[v]][six])))
vals <- vals[!is.na(vals$value), ]; vals$g <- factor(to_cf(vals$g), levels = GROUP_ORDER); vals$tl <- factor(units[vals$trait], levels = units[traits])
tp <- read.delim(file.path(M, "results/F3_selected_traits_der_vs_anc.tsv"))
tp$top <- tapply(vals$value, vals$trait, max)[tp$trait]; tp$r <- tapply(vals$value, vals$trait, function(v) diff(range(v)))[tp$trait]
tp$x <- cx[tp$clade]; tp$lab <- star(tp$p.value); tp$tl <- factor(units[tp$trait], levels = units[traits])
pC <- ggplot(vals, aes(g, value)) + vio() +
  geom_segment(data = tp, aes(x = x - 0.4, xend = x + 0.4, y = top + 0.06 * r, yend = top + 0.06 * r), linewidth = 0.3) +
  geom_text(data = tp, aes(x, top + 0.09 * r, label = lab), size = TXT, vjust = 0) +
  facet_wrap(~ tl, ncol = 3, scales = "free_y") + gsc + guides(colour = "none", fill = "none", shape = "none") +
  scale_x_discrete(labels = c("Nc", "Nf", "Sc", "Sf", "Cc", "Cf")) + scale_y_continuous(expand = expansion(c(0.05, 0.16))) +
  labs(x = NULL, y = "Observed value") + theme_ch4(B)

W <- function(p) wrap_elements(full = p)
fig <- W(pA) / W(pB) / W(pC) + plot_layout(heights = c(1.45, 1, 2.9)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10, family = "Helvetica"))
OUTD <- Sys.getenv("OUTD", file.path(O, "figures"))
ggsave(file.path(OUTD, "S20_Fig_traits.png"), fig, width = 7.5, height = 8.75, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(OUTD, "S20_Fig_traits.pdf"), fig, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("done\n")
