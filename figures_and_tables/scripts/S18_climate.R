# S18 Fig, present-day climate of the six focal groups. WorldClim 1.4 only (user).
# Inputs (read-only): climate_paleo_20261201/consistent_tests_20261208/results/ (worldclim_consistent_tests.py):
#   worldclim_population_climate.tsv  313 population IDs of the 662 M. guttatus; present WorldClim 1.4, 5 arc-min,
#                                     BIO5, BIO6, BIO8, BIO12, BIO15, BIO18 (the ENM variable set)
#   worldclim_anc_der_tests.tsv       one value per WorldClim cell per group, two-sided Wilcoxon, BH across 21 tests (S15 Table)
# A present-day climate PCA: centered, scaled PCA of the six present variables at the 313 populations (each once); grey = other
#   M. guttatus populations; arrows = correlations of the variables with PC1/PC2 (common scale). The LGM is not used here.
# B sampling map. C-H present-day value of each variable per focal population; q = BH-adjusted p (derived vs ancestral).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg); library(sf); library(rnaturalearth); library(ggrepel)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R")); B <- 8
R <- file.path(F, "climate_paleo_20261201/consistent_tests_20261208/results")
P <- read.delim(file.path(R, "worldclim_population_climate.tsv"), colClasses = c(PopID = "character"))
T <- read.delim(file.path(R, "worldclim_anc_der_tests.tsv"))
stopifnot(nrow(P) == 313, nrow(T) == 21)
gmap <- c("North ancestral" = "North anc", "North derived" = "North der", "South ancestral" = "South anc",
          "South derived" = "South der", "Coast ancestral" = "Coast anc", "Coast derived" = "Coast der")
P$g <- ifelse(P$group %in% names(gmap), gmap[P$group], NA)
VL <- c(bio5 = "Max. temperature of warmest month", bio6 = "Min. temperature of coldest month", bio8 = "Mean temperature of wettest quarter",
        bio12 = "Annual precipitation", bio15 = "Precipitation seasonality", bio18 = "Precipitation of warmest quarter")
UN <- c(bio5 = "°C", bio6 = "°C", bio8 = "°C", bio12 = "mm", bio15 = "CV (%)", bio18 = "mm")
SC <- c(bio5 = 0.1, bio6 = 0.1, bio8 = 0.1, bio12 = 1, bio15 = 1, bio18 = 1)      # WorldClim 1.4 temperatures are degC x 10
gscale <- list(scale_colour_manual(values = GROUP, name = NULL, drop = FALSE),
               scale_fill_manual(values = setNames(group_fill(GROUP_ORDER), GROUP_ORDER), name = NULL, drop = FALSE),
               scale_shape_manual(values = setNames(group_shape(GROUP_ORDER), GROUP_ORDER), name = NULL, drop = FALSE))

# ---- A present-day climate PCA (fitted only on the present WorldClim values of the 313 populations; no LGM) ----
pv6 <- paste0("present_", c("bio5", "bio6", "bio8", "bio12", "bio15", "bio18"))
stopifnot(all(complete.cases(P[pv6])))
fit <- prcomp(P[pv6], center = TRUE, scale. = TRUE); ve <- 100 * fit$sdev^2 / sum(fit$sdev^2)
P$cPC1 <- fit$x[, 1]; P$cPC2 <- fit$x[, 2]
foc <- P[!is.na(P$g), ]; foc$g <- factor(foc$g, levels = GROUP_ORDER); bg <- P[is.na(P$g), ]
r <- cor(P[pv6], fit$x[, 1:2]); k <- 0.85 * max(abs(fit$x[, 1:2])) / max(sqrt(rowSums(r^2)))
L <- data.frame(lab = toupper(sub("present_bio", "BIO", pv6)), x = r[, 1] * k, y = r[, 2] * k)
write.table(data.frame(variable = pv6, cor_PC1 = r[, 1], cor_PC2 = r[, 2], var_PC1 = ve[1], var_PC2 = ve[2]),
            file.path(O, "figures/S18_Fig_climate_present_PCA_loadings.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pA <- ggplot() + geom_hline(yintercept = 0, colour = "grey90", linewidth = 0.25) + geom_vline(xintercept = 0, colour = "grey90", linewidth = 0.25) +
  geom_point(data = bg, aes(cPC1, cPC2), colour = BACKGROUND_SAMPLE, size = 0.9) +
  geom_point(data = foc, aes(cPC1, cPC2, colour = g, fill = g, shape = g), size = 1.8, stroke = 0.6) +
  geom_segment(data = L, aes(0, 0, xend = x, yend = y), arrow = grid::arrow(length = grid::unit(1.6, "mm"), type = "closed"),
               colour = "grey25", linewidth = 0.35) +
  geom_label_repel(data = L, aes(x, y, label = lab), size = TXT, colour = "grey15", seed = 3, min.segment.length = 0, label.size = 0,
                   fill = alpha("white", 0.8), label.padding = grid::unit(0.1, "lines"), segment.size = 0.2, box.padding = 0.3, family = "Helvetica") +
  gscale + coord_equal() + labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2])) +
  theme_ch4(B) + theme(legend.position = "none")

# ---- B map ----
land <- ne_countries(scale = 50, continent = "North America", returnclass = "sf")
pB <- ggplot() + geom_sf(data = land, fill = "grey96", colour = "grey65", linewidth = 0.2) +
  geom_point(data = bg, aes(lon, lat), colour = BACKGROUND_SAMPLE, size = 0.7) +
  geom_point(data = foc, aes(lon, lat, colour = g, fill = g, shape = g), size = 1.6, stroke = 0.55) +
  gscale + coord_sf(xlim = c(-168, -104), ylim = c(29, 63), expand = FALSE) +
  scale_x_continuous(breaks = c(-160, -140, -120)) + scale_y_continuous(breaks = c(30, 40, 50, 60)) +
  labs(x = NULL, y = NULL) + theme_ch4(B) +
  theme(panel.background = element_rect(fill = "aliceblue", colour = NA), legend.position = "none")

# ---- C-H variables ----
cl <- c("North", "South", "Coast"); xpos <- c("North anc" = 1, "North der" = 2, "South anc" = 3.5, "South der" = 4.5, "Coast anc" = 6, "Coast der" = 7)
foc$x <- xpos[as.character(foc$g)]; set.seed(20261208); foc$xj <- foc$x + runif(nrow(foc), -0.12, 0.12)
fq <- function(q) ifelse(q < 0.001, "q < 0.001", sprintf("q = %s", formatC(signif(q, 2), format = "fg")))
pv <- function(v) {
  d <- foc; d$val <- d[[paste0("present_", v)]] * SC[[v]]
  t <- T[T$measure == paste0("present_", v), ]; t <- t[match(cl, t$clade), ]
  top <- tapply(d$val, sub(" .*", "", as.character(d$g)), max)[cl]; span <- diff(range(d$val))
  lab <- data.frame(x = c(1.5, 4, 6.5), y = top + 0.10 * span, txt = SIG(t$q_BH))
  ggplot(d, aes(x, val, group = g)) +
    geom_boxplot(aes(colour = g), fill = NA, width = 0.6, outlier.shape = NA, linewidth = 0.35, show.legend = FALSE) +   # box plots (user, 10 Dec 2026)
    geom_point(aes(xj, val, colour = g, fill = g, shape = g), size = 1.2, stroke = 0.45) +
    geom_segment(data = lab, aes(x = x - 0.45, xend = x + 0.45, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.25, colour = "grey40") +
    geom_text(data = lab, aes(x, y + 0.04 * span, label = txt), inherit.aes = FALSE,
              size = TXT, vjust = 0, family = "Helvetica") +
    gscale + scale_x_continuous(breaks = c(1.5, 4, 6.5), labels = cl, limits = c(0.4, 7.6), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.16))) +
    labs(x = NULL, y = UN[[v]], subtitle = sprintf("%s\n(%s)", VL[[v]], toupper(v))) + theme_ch4(B) +
    theme(legend.position = "none", axis.ticks.x = element_blank())
}
vars <- c("bio5", "bio6", "bio8", "bio12", "bio15", "bio18")
leg <- cowplot::get_plot_component(ggplot(foc, aes(cPC1, cPC2, colour = g, fill = g, shape = g)) + geom_point(size = 2, stroke = 0.6) + gscale +
  guides(colour = guide_legend(nrow = 1)) + theme_ch4(B) + theme(legend.position = "bottom"), "guide-box-bottom")
fig <- (pA + pB + plot_layout(widths = c(1.15, 1))) / wrap_plots(lapply(vars, pv), ncol = 3) /
  wrap_elements(full = leg) + plot_layout(heights = c(1.25, 1.35, 0.07)) +
  plot_annotation(tag_levels = list(c("A", "B", LETTERS[3:8]))) & theme(plot.tag = element_text(face = "bold", size = 12, family = "Helvetica"))
ggsave(file.path(O, "figures/S18_Fig_climate.png"), fig, width = 7.5, height = 8.75, dpi = 400, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/S18_Fig_climate.pdf"), fig, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
