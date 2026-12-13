# S4 Fig, demography supporting figure. Redrawn from source tables (no Stairway Plot).
# A SMC++ Ne through time for the three full clades (30 representative individuals each; smcpp_hierarchical_subsampled_20261117 final fits).
# B SMC++ regularization (penalty 4 / 5 / 6) sensitivity: training fits (11 chromosomes) of every dataset, exported from each
#   tuning model.final.json with the run's own export_curve.py (results/S3_smcpp_penalty_curves/); selected penalty = highest native
#   held-out-chromosome likelihood (results/regularization_comparison/*.tsv).
# (7 Dec 2026: the FSC histories moved to S8 Fig; old D is now C.) Old C: FSC histories used for the SLiM simulations as diploid Ne through time with values, and migration rate per epoch
#   below (point estimates; bootstrap CIs go to the S Table). D the six one-population moments histories used for diPloSHIC training.
# (old C text:) FSC point estimates with conditional 95% block-bootstrap intervals (100 resamples) of the histories used for simulations:
#   diploid Ne per epoch (epoch 0 = present) and forward migration rates (MA into ancestral, MD into derived; young / old epoch).
#   North IM_N3, Coast IM_N3, South SC_N3 (fsc_*/results/bootstrap_conditional_intervals.tsv).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R"))
SM <- file.path(F, "smcpp_runs/smcpp_hierarchical_subsampled_20261117/results")
B <- 8; grid <- theme(panel.grid.major = element_line(colour = "grey92", linewidth = 0.25))
xlog <- scale_x_log10(breaks = 10^(2:6), labels = c("100", "1k", "10k", "100k", "1M"))
ylog <- scale_y_log10(breaks = 10^(3:8), labels = c("1k", "10k", "100k", "1M", "10M", "100M"))

# ---- A ----
a <- read.delim(gzfile(file.path(SM, "comparison_source_three_clades.tsv.gz"))); a <- a[a$year > 0, ]
a$clade <- factor(a$label, levels = c("North", "South", "Coast"))
pA <- ggplot(a, aes(year, Ne, colour = clade)) + geom_step(linewidth = 0.6) + scale_colour_manual(values = CLADE, name = NULL) +
  xlog + ylog + coord_cartesian(xlim = c(100, 2e6)) + labs(x = "Years ago", y = "Ne (SMC++)") + theme_ch4(B) + grid +
  theme(legend.position = "inside", legend.position.inside = c(0.8, 0.85), legend.background = element_blank())

# ---- B ----
ds <- c(north_anc = "North core", north_der = "North frontier", south_anc = "South core", south_der = "South frontier", coast_anc = "Coast core",
        coast_der = "Coast frontier", north_clade = "North clade", south_clade = "South clade", coast_clade = "Coast clade")
pc <- do.call(rbind, lapply(names(ds), function(d) {
  sel <- jsonlite::fromJSON(file.path(SM, "selected", paste0(d, ".json")))$regularization
  do.call(rbind, lapply(4:6, function(r) { x <- read.delim(file.path(O, "results/S3_smcpp_penalty_curves", sprintf("%s_rp%d.tsv", d, r)))
    data.frame(x, ds = ds[[d]], rp = factor(r), selected = r == sel) }))
}))
pc <- pc[pc$year > 0, ]; sl <- unique(pc[pc$selected, c("ds", "rp")]); dl <- setNames(paste0(sl$ds, " (sel. ", sl$rp, ")"), sl$ds)
pc$ds <- factor(dl[pc$ds], levels = dl[ds])
pB <- ggplot(pc, aes(year, Ne, colour = rp, linewidth = selected)) + geom_step() + facet_wrap(~ ds, ncol = 3) +
  scale_colour_manual(values = c("4" = "#BDBDBD", "5" = "#737373", "6" = "#000000"), name = "Penalty") +
  scale_linewidth_manual(values = c("FALSE" = 0.35, "TRUE" = 0.8), guide = "none") +
  scale_x_log10(breaks = 10^c(2, 4, 6), labels = c("100", "10k", "1M")) + scale_y_log10(breaks = 10^c(3, 5, 7), labels = c("1k", "100k", "10M")) + coord_cartesian(xlim = c(100, 2e6), ylim = c(500, 2e8)) +
  labs(x = "Years ago", y = "Ne (SMC++ training fit)") + theme_ch4(B) + grid + theme(legend.position = "top", strip.text = element_text(size = B))

kfmt <- function(v) ifelse(v >= 1e6, sprintf("%.1fM", v / 1e6), ifelse(v >= 1e3, sprintf("%.0fk", v / 1e3), sprintf("%.0f", v)))
ltyC <- setNames(ifelse(grepl("frontier", GROUP_ORDER), "22", "solid"), GROUP_ORDER)
# ---- C (was D): one-population moments histories used to train diPloSHIC (discoal) ----
mo <- read.delim(file.path(F, "selection_scans/diploshic_single_cnn_s001_20261101/figures/diploshic_training_demographies_six_groups.tsv"))
gl <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core", south_der_node1194 = "South frontier",
        coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
mseg <- do.call(rbind, lapply(split(mo, mo$group), function(z) { z <- z[order(z$epoch), ]; t0 <- pmax(z$start_generations_ago, 1)
  data.frame(who = gl[[z$group[1]]], t0 = t0, t1 = c(t0[-1], 1e6), Ne = z$diploid_Ne) }))
mseg$clade <- sub(" .*", "", mseg$who); mseg$xm <- sqrt(mseg$t0 * mseg$t1); mseg$lab <- kfmt(mseg$Ne)
mstp <- do.call(rbind, lapply(split(mseg, mseg$who), function(z) data.frame(who = z$who[1], clade = z$clade[1], x = as.vector(rbind(z$t0, z$t1)), y = rep(z$Ne, each = 2))))
mstp$clade <- factor(mstp$clade, levels = c("North", "South", "Coast")); mseg$clade <- factor(mseg$clade, levels = levels(mstp$clade))
pD <- ggplot(mstp, aes(x, y, colour = who, linetype = who)) + geom_line(linewidth = 0.6) +
  ggrepel::geom_label_repel(data = mseg, aes(xm, Ne, label = lab), size = B / 2.845, family = "Helvetica", show.legend = FALSE,
    nudge_y = 0.18 * ifelse(grepl("frontier", mseg$who), -1, 1), min.segment.length = 0.3, segment.size = 0.2, box.padding = 0.1, label.padding = 0.05,
    label.size = 0, fill = alpha("white", 0.85), max.overlaps = Inf, seed = 1) +
  facet_wrap(~ clade, ncol = 3) + scale_colour_manual(values = GROUP, name = NULL) + scale_linetype_manual(values = ltyC, name = NULL) +
  scale_x_log10(breaks = 10^c(0, 2, 4, 6), labels = c("1", "100", "10k", "1M"), expand = c(0.01, 0)) +
  scale_y_log10(breaks = 10^(2:7), labels = c("100", "1k", "10k", "100k", "1M", "10M")) +
  labs(x = "Generations ago", y = "Diploid Ne (moments)", subtitle = "One-population moments histories used to simulate diPloSHIC training data (discoal)") +
  theme_ch4(B) + grid + theme(strip.text = element_text(size = B), legend.position = "right", legend.key.width = unit(0.6, "cm"), plot.subtitle = element_text(size = B), panel.spacing.x = unit(0.6, "cm"))

pAB <- (pA + labs(tag = "A") + theme(plot.tag = element_text(face = "bold", size = 10))) | (pB + labs(tag = "B") + theme(plot.tag = element_text(face = "bold", size = 10))); pAB <- pAB + plot_layout(widths = c(1, 1.7))
p <- wrap_elements(full = pAB) / (pD + labs(tag = "C")) + plot_layout(heights = c(1.7, 1.0)) &
  theme(plot.tag = element_text(face = "bold", size = 10))
ggsave(file.path(O, "figures/S7_Fig_demography.png"), p, width = 7.5, height = 6, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/S7_Fig_demography.pdf"), p, width = 7.5, height = 6, device = grDevices::cairo_pdf)
cat("done\n")
