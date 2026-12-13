# S10 Fig, sweep-method performance. De-duplicated 7 Dec 2026: structured SLiM diPloSHIC
#   outcomes removed from A and B (shown in Fig 4B); former panel E (HaploSweep WZA top-5% x diPloSHIC overlap, observed vs expected)
#   removed (shown in Fig 3E). Old versions: figures/archive_20261207/S10_Fig_method_performance_before_dedup.*.
# A diPloSHIC outcome of simulated neutral / hard / soft histories under the current rule (detected if P(H)+P(S) >= 0.9, 3-fold
#   typing): discoal model-selection panel only (300/class, training demography)
#   (hardsoft_colonization_hypotheses_20261112/results/H7_diploshic_detection_typing.tsv).
# B diPloSHIC type precision (true type among calls of that type, neutral + hard + soft simulated in equal numbers) and recall
#   (calls of the true type / all simulated of that type), discoal panel, from the same table.
# C HaploSweep on Mimulus partial-sweep simulations (own-group demography, true phase): detection of the selected SNP at
#   P(iHSL) < 0.01 (haplosweep_paper_evaluation_20261122/results/detection.tsv) and precision / recall of hard / soft typing
#   among significant SNPs (results_summary/six_group_paper_scope_summary.tsv).
# D Real data: hard share from HaploSweep significant SNPs (3-fold vote rule)
#   (haplosweep_empirical_typing_20261126/results/hard_share_haplosweep_vs_diploshic.tsv). Second pass 7 Dec 2026: diPloSHIC
#   window bars removed (they equal the diPloSHIC hard share in Fig 3C; noted in the panel). Previous version: *_before_dedup2.*.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204"); S <- file.path(F, "selection_scans")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R")); B <- 8
gl <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
        south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
gfac <- function(x) factor(to_cf(x), levels = GROUP_ORDER); xg <- theme(axis.text.x = element_text(angle = 40, hjust = 1))
pan <- c("discoal (training demography)" = "discoal", "structured SLiM (chosen backgrounds)" = "structured SLiM")

# ---- A ----
h <- read.delim(file.path(S, "hardsoft_colonization_hypotheses_20261112/results/H7_diploshic_detection_typing.tsv"))
h <- h[h$cutoff == 0.9 & h$truth %in% c("neutral", "hard", "soft"), ]; h$g <- gfac(gl[h$group]); h$panel <- pan[h$panel]
h <- h[h$panel == "discoal", ]; stopifnot(nrow(h) == 18)   # structured SLiM part is Fig 4B
a <- do.call(rbind, lapply(c("typed_hard", "typed_soft", "typed_ambiguous", "nd"), function(k) data.frame(h[, c("g", "panel", "truth")],
  call = k, f = if (k == "nd") (h$n - h$detected) / h$n else h[[k]] / h$n)))
a$call <- factor(c(typed_hard = "hard", typed_soft = "soft", typed_ambiguous = "ambiguous", nd = "not detected")[a$call],
                 levels = c("hard", "soft", "ambiguous", "not detected"))
a$truth <- factor(paste("true", a$truth), levels = c("true hard", "true soft", "true neutral"))
pA <- ggplot(a, aes(g, f, fill = call)) + geom_col(width = 0.75, colour = "grey40", linewidth = 0.15) + facet_wrap(~ truth, nrow = 1) +
  scale_fill_manual(values = c(hard = SWEEP[["hard"]], soft = SWEEP[["soft"]], ambiguous = SWEEP[["ambiguous"]], "not detected" = "white"), name = "diPloSHIC call") +
  scale_y_continuous(breaks = c(0, 0.5, 1)) + labs(x = NULL, y = "Fraction of discoal\nsimulations") + theme_ch4(B) + xg + theme(legend.position = "top")

# ---- B ----
pr <- do.call(rbind, lapply(split(h, list(h$g, h$panel), drop = TRUE), function(d) do.call(rbind, lapply(c("hard", "soft"), function(t) {
  tp <- d[[paste0("typed_", t)]][d$truth == t]; data.frame(g = d$g[1], panel = d$panel[1], type = t,
    metric = c("precision", "recall"), v = c(tp / sum(d[[paste0("typed_", t)]]), tp / d$n[d$truth == t])) }))))
pB <- ggplot(pr, aes(g, v, colour = type, shape = metric)) + geom_point(size = 1.8, position = position_dodge(0.5)) +
  scale_colour_manual(values = SWEEP[c("hard", "soft")], name = NULL) + scale_shape_manual(values = c(precision = 16, recall = 1), name = NULL) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + labs(x = NULL, y = "diPloSHIC typing\n(discoal)") + theme_ch4(B) + xg +
  theme(legend.position = "top", legend.box = "vertical", legend.spacing.y = unit(0, "pt"))

# ---- C ----
de <- read.delim(file.path(S, "haplosweep_paper_evaluation_20261122/results/detection.tsv"))
de <- de[de$signal == "iHSL" & de$alpha == 0.01 & de$cohort %in% names(gl), ]; de$g <- gfac(gl[de$cohort])
de$truth <- factor(tolower(de$truth), levels = c("hard", "soft", "neutral"))
pC1 <- ggplot(de, aes(g, all_attempted_rate, fill = truth)) + geom_col(position = position_dodge(0.8), width = 0.75, colour = "grey40", linewidth = 0.15) +
  scale_fill_manual(values = c(hard = SWEEP[["hard"]], soft = SWEEP[["soft"]], neutral = "white"), name = "Simulated") +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + labs(x = NULL, y = "HaploSweep: selected SNP\nP(iHSL) < 0.01") +
  theme_ch4(B) + xg + theme(legend.position = "top")
hs <- read.delim(file.path(S, "haplosweep_paper_evaluation_20261122/results_summary/six_group_paper_scope_summary.tsv")); hs$g <- gfac(gl[hs$cohort])
hl <- rbind(data.frame(g = hs$g, type = "hard", metric = "precision", v = hs$precision_HARD), data.frame(g = hs$g, type = "soft", metric = "precision", v = hs$precision_SOFT),
            data.frame(g = hs$g, type = "hard", metric = "recall", v = hs$recall_HARD), data.frame(g = hs$g, type = "soft", metric = "recall", v = hs$recall_SOFT))
pC2 <- ggplot(hl, aes(g, v, colour = type, shape = metric)) + geom_point(size = 1.8, position = position_dodge(0.5)) +
  scale_colour_manual(values = SWEEP[c("hard", "soft")], guide = "none") + scale_shape_manual(values = c(precision = 16, recall = 1), guide = "none") +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + labs(x = NULL, y = "HaploSweep typing\n(significant SNPs)") + theme_ch4(B) + xg

# ---- D ----
E <- file.path(S, "haplosweep_empirical_typing_20261126/results")
hsh <- read.delim(file.path(E, "hard_share_haplosweep_vs_diploshic.tsv")); hsh$g <- gfac(hsh$g)
hsh <- hsh[grepl("Haplo", hsh$method), ]; stopifnot(nrow(hsh) == 6)   # diPloSHIC hard share is Fig 3C
pD <- ggplot(hsh, aes(g, share)) + geom_col(width = 0.6, fill = METHOD[["HaploSweep"]]) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(x = NULL, y = "Real data, HaploSweep\nsignificant SNPs:\nhard / (hard + soft)", subtitle = "diPloSHIC: Fig 3C") + theme_ch4(B) + xg +
  theme(plot.subtitle = element_text(size = B))

top <- (pA + labs(tag = "A")) | (pB + labs(tag = "B")); top <- top + plot_layout(widths = c(2.6, 1))
mid <- ((pC1 + labs(tag = "C")) | pC2 | (pD + labs(tag = "D"))) + plot_layout(widths = c(1.3, 1, 0.9))
p <- top / mid + plot_layout(heights = c(1.1, 1)) & theme(plot.tag = element_text(face = "bold", size = 10))
ggsave(file.path(O, "figures/S11_Fig_method_performance.png"), p, width = 7.5, height = 8.75, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/S11_Fig_method_performance.pdf"), p, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("done\n")
