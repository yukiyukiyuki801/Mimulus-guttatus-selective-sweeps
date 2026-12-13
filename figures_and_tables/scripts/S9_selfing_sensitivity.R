# S5 Fig, lab-selfing sensitivity. Redrawn from
# selection_scans/selfing_sensitivity_diversity_roh_20261204/results (README there) and the diPloSHIC no-G2+ reruns.
# A pi, Watterson's theta and Tajima's D of the subsets without selfed G2+ lines (NO_G2PLUS) and outcrossed/field plants only
#   (OUTCROSSED_ONLY), as a ratio to (pi, theta) or difference from (D) the full group, with the 95% range of 100 size-matched
#   random subsets of the full group (diversity_group_set_summary.tsv). Coast not interpretable (n 3-6).
# B FROH (PLINK min 100 kb) by cross type of the sequenced plant (roh_het_per_individual.tsv, existing calls with MAF on all 131).
# C ROH Mb per individual by length class, all plants only (roh_length_bins_by_subset.tsv, set "Full"); the version without
#   selfed G2+ lines is Fig 2F.
# De-duplicated 7 Dec 2026: the no-G2+ facet of D removed (= Fig 2F) and former panel E (diPloSHIC hard / soft calls and hard share
#   with all plants vs without G2+ lines vs random draws, North anc / South anc / South der) removed (same three groups in Fig 4E).
#   Old versions: figures/archive_20261207/S8_Fig_selfing_sensitivity_before_dedup.*.
#   Second pass 7 Dec 2026: per-individual heterozygosity panel (old B) removed (same data as Fig 2E); C, D re-lettered B, C.
#   Previous version: archive_20261207/S8_Fig_selfing_sensitivity_before_dedup2.*.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204"); S <- file.path(F, "selection_scans")
source(file.path(O, "style/ch4_palette.R")); source(file.path(O, "software/theme_min8.R")); B <- 8
R <- file.path(S, "selfing_sensitivity_diversity_roh_20261204/results")
gl <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
        south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
gfac <- function(x) factor(to_cf(x), levels = GROUP_ORDER)
xg <- theme(axis.text.x = element_text(angle = 40, hjust = 1))
setl <- c(NO_G2PLUS = "Without G2+ lines", OUTCROSSED_ONLY = "Outcrossed / field only")

# ---- A ----
d <- read.delim(file.path(R, "diversity_group_set_summary.tsv")); full <- d[d$sample_set == "FULL", ]; d <- d[d$sample_set != "FULL", ]
fv <- function(st) full[[st]][match(d$group, full$group)]
mk <- function(st, nm, ratio) { f <- fv(st); tr <- if (ratio) function(x) x / f else function(x) x - f
  data.frame(g = gfac(gl[d$group]), set = setl[d$sample_set], n = d$n, stat = nm, obs = tr(d[[st]]),
             lo = tr(d[[paste0(st, "_null_lo95")]]), hi = tr(d[[paste0(st, "_null_hi95")]])) }
a <- rbind(mk("pi", "pi (ratio to all plants)", TRUE), mk("theta_w", "Watterson's theta (ratio)", TRUE),
           mk("tajimas_d_mean_window", "Tajima's D (difference)", FALSE))
a$stat <- factor(a$stat, levels = unique(a$stat)); a$set <- factor(a$set, levels = setl)
ref <- data.frame(stat = factor(levels(a$stat), levels = levels(a$stat)), y = c(1, 1, 0))
pA <- ggplot(a, aes(g, obs, colour = set)) + geom_hline(data = ref, aes(yintercept = y), colour = "grey60", linewidth = 0.3) +
  geom_linerange(aes(ymin = lo, ymax = hi), position = position_dodge(0.6), linewidth = 2.2, alpha = 0.3) +
  geom_point(aes(shape = set), position = position_dodge(0.6), size = 1.6) + facet_wrap(~ stat, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = c("#525252", "#E6AB02"), name = NULL) + scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(x = NULL, y = "Subset vs all plants\n(band = size-matched random subsets)") + theme_ch4(B) + xg + theme(legend.position = "top")

# ---- B (FROH; heterozygosity per individual is Fig 2E) ----
iv <- read.delim(file.path(R, "roh_het_per_individual.tsv")); iv <- iv[iv$callset == "existing_MAF_on_131", ]
iv$g <- gfac(gl[iv$group]); iv$cls <- factor(iv$selfing_class, levels = c("outcrossed", "field", "G1", "G2+"))
cc <- c(outcrossed = "#D95F02", field = "#7570B3", G1 = "#E6AB02", "G2+" = "#252525")
bc <- function(y, lab, sc = 1) ggplot(iv, aes(g, .data[[y]] * sc, colour = cls)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75, seed = 1), size = 0.9, alpha = 0.85) +
  scale_colour_manual(values = cc, name = "Sequenced plant", drop = FALSE) + labs(x = NULL, y = lab) + theme_ch4(B) + xg +
  theme(legend.position = "top")
pB <- bc("FROH", "FROH (ROH >= 100 kb)") + guides(colour = guide_legend(ncol = 2, title.position = "top"))

# ---- C ----
ro <- read.delim(file.path(R, "roh_length_bins_by_subset.tsv")); ro <- ro[ro$set == "Full", ]   # no-G2+ version is Fig 2F
ro$set <- factor(c(Full = "All plants", "No G2+" = "Without G2+ lines")[ro$set], levels = c("All plants", "Without G2+ lines"))
ro$g <- gfac(gl[ro$group]); if (all(is.na(ro$g))) ro$g <- gfac(ro$group)
ro$length_bin <- factor(ro$length_bin, levels = rev(c("100-300 kb", "300-500 kb", ">500 kb")))
nn <- unique(ro[, c("g", "set", "n")])
pC <- ggplot(ro, aes(g, mb_per_sample, fill = length_bin)) + geom_col(width = 0.72) +
  geom_text(data = nn, aes(g, -0.12, label = n), inherit.aes = FALSE, size = TXT, colour = "grey35") +
  scale_fill_manual(values = c("100-300 kb" = "grey82", "300-500 kb" = "grey50", ">500 kb" = "grey15"),
                    breaks = c("100-300 kb", "300-500 kb", ">500 kb"), name = "ROH length") +
  labs(x = NULL, y = "ROH (Mb per individual;\nnumber = plants)", subtitle = "All plants (without G2+ lines: Fig 2F)") + theme_ch4(B) + xg +
  theme(legend.position = "top", plot.subtitle = element_text(size = B))

p <- (pA + labs(tag = "A")) / ((pB + labs(tag = "B")) | (pC + labs(tag = "C"))) +
  plot_layout(heights = c(1, 1.1)) & theme(plot.tag = element_text(face = "bold", size = 10))
ggsave(file.path(O, "figures/S9_Fig_selfing_sensitivity.png"), p, width = 7.5, height = 8.75, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(O, "figures/S9_Fig_selfing_sensitivity.pdf"), p, width = 7.5, height = 8.75, device = grDevices::cairo_pdf)
cat("done\n")
