# S13 Fig, supporting selection statistics.
# 10 Dec 2026 (user): simulation-based H12 calibration removed from the paper; old panel A dropped, B-D relettered A-C.
#   Previous script: software/archive_20261210/S12_other_statistics_with_H12.R. Panel notes below keep the old letters B-D = new A-C.
# A H12 neutral calibration (descriptive): fraction of real 500-SNP windows (step 100) whose H12 exceeds the simulated neutral 95th /
#   99th percentile of structured SLiM histories, Beagle-phased simulated data only (background structured_observed; revised 7 Dec 2026:
#   true-phase points dropped). Library = same 500-family structured SLiM libraries/seeds as Fig 4C (diploshic_structured_neutral_20261121).
#   (h12_structured_six_scales_20261121/results/empirical_summary.tsv, scale K500). Expected 5% / 1% if the neutral model fitted.
# B SweepFinder2 CLR (revised 7 Dec 2026): unmasked-base-weighted fraction of 2-kb scan positions above each group's nominal 1% neutral
#   threshold under the two main nulls (sweepfinder2_two_nulls_20261120/results/primary_point_q99_summary.tsv): own-group moments history
#   in discoal (diPloSHIC background) and the structured SLiM neutral histories (same libraries as Fig 4C / H12). 95% CIs (neutral-family
#   threshold + 1-Mb block bootstrap); derived - ancestral difference with Bonferroni-3 interval printed per clade.
# C GEA (BayPass WZA top windows) overlap with sweep windows, observed / expected, circular-shift p
#   (H18_GEA_overlap_diploshic_haplosweep.tsv): HaploSweep WZA top 5% windows and the union (diPloSHIC keep_primary >= 0.9 or
#   HaploSweep top 5%) only. De-duplicated 7 Dec 2026: diPloSHIC-only GEA bars removed (GEA enrichment at diPloSHIC windows is
#   in Fig 3E). Old versions: figures/archive_20261207/S12_Fig_other_statistics_before_dedup.*.
# D PBS top-5% tail enrichment in diPloSHIC sweep windows for each branch of three derived-vs-ancestral triads
#   (pbs_moments_joint_trios_20261119/continuation_20261204/results/pbs_top_tail_enrichment_diploshic.tsv).
#   De-duplicated 7 Dec 2026 (second pass): "all windows" bars of the focal and comparison branches removed (they equal Fig 3E's
#   PBS (high) row); hard / soft bars and the reference-branch "all" bars kept. Previous version: archive_20261207/*_before_dedup2.*.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ragg)})
F <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4"; O <- file.path(F, "paper_figures_plosbio_20261204"); S <- file.path(F, "selection_scans")
source(file.path(O, "style/ch4_palette.R")); B <- 8
gl <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
        south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")
gfac <- function(x) factor(to_cf(x), levels = GROUP_ORDER); xg <- theme(axis.text.x = element_text(angle = 40, hjust = 1))
theme_ch4_base <- theme_ch4; theme_ch4 <- function(base = 9) theme_ch4_base(base) + theme(axis.text = element_text(size = base), strip.text = element_text(size = base), legend.text = element_text(size = base))
gsc <- list(scale_fill_manual(values = setNames(group_fill(GROUP_ORDER), GROUP_ORDER), guide = "none"),
            scale_colour_manual(values = GROUP, guide = "none"))

# ---- B ----
sf <- read.delim(file.path(S, "sweepfinder2_two_nulls_20261120/results/primary_point_q99_summary.tsv"))
stopifnot(nrow(sf) == 6, all(sf$statistic == "point"), all(sf$nominal_FPR == 0.01))
CL <- c(north = "North", south = "South", coast = "Coast"); NUL <- c(discoal = "own-group moments history (discoal)", slim_structure = "structured SLiM")
sb <- rbind(data.frame(clade = CL[sf$pair], lin = "core", null = NUL[sf$background], v = sf$anc_fraction, lo = sf$anc_fraction_CI025, hi = sf$anc_fraction_CI975),
            data.frame(clade = CL[sf$pair], lin = "frontier", null = NUL[sf$background], v = sf$der_fraction, lo = sf$der_fraction_CI025, hi = sf$der_fraction_CI975))
sb$g <- gfac(paste(sb$clade, sb$lin)); sb$null <- factor(sb$null, levels = NUL)
dl <- data.frame(clade = CL[sf$pair], null = NUL[sf$background], txt = sprintf("%.1f (%.1f, %.1f)", 100 * sf$derived_minus_ancestral,
                 100 * sf$difference_Bonferroni3_CI025, 100 * sf$difference_Bonferroni3_CI975))
dl <- aggregate(txt ~ clade, dl[order(match(dl$null, NUL)), ], paste, collapse = "\n")
dl$x <- c(North = 1.5, South = 3.5, Coast = 5.5)[dl$clade]
pB <- ggplot(sb, aes(g, 100 * v)) +
  geom_col(aes(fill = g, alpha = null), position = position_dodge(0.8), width = 0.75, colour = "grey25", linewidth = 0.15) +
  geom_errorbar(aes(ymin = 100 * lo, ymax = 100 * hi, group = null), position = position_dodge(0.8), width = 0.25, linewidth = 0.3) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3) +
  geom_text(data = dl, aes(x = x, y = 15.4, label = txt), size = B / 2.845, lineheight = 0.9, vjust = 1) +
  scale_fill_manual(values = GROUP, guide = "none") + scale_alpha_manual(values = c(1, 0.4), name = "Neutral null (dark / light bars and text lines)") +
  scale_y_continuous(limits = c(0, 15.5), breaks = seq(0, 12, 4), expand = c(0, 0)) +
  labs(x = NULL, y = "Genome above 1% neutral\nSF2 CLR threshold (%)", subtitle = "Text: frontier - core, % points (Bonferroni 95% CI)") +
  guides(alpha = guide_legend(override.aes = list(fill = "grey30"), ncol = 1)) +
  theme_ch4(B) + xg + theme(legend.position = "top", legend.direction = "vertical", plot.subtitle = element_text(size = B))

# ---- C ----
gg <- read.delim(file.path(S, "hardsoft_colonization_hypotheses_20261112/results/H18_GEA_overlap_diploshic_haplosweep.tsv"))
gg <- gg[gg$sweep_set %in% c("HaploSweep_top5", "union_top5"), ]; gg$g <- gfac(gl[gg$group])   # diPloSHIC-only GEA is Fig 3E
gg$set <- factor(c(HaploSweep_top5 = "HaploSweep", union_top5 = "diPloSHIC or HaploSweep")[gg$sweep_set], levels = c("HaploSweep", "diPloSHIC or HaploSweep"))
gg$st <- SIG(gg$p_enrichment); gg$st[gg$st == "n.s."] <- ""
pC <- ggplot(gg, aes(g, ratio, fill = set)) + geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_text(aes(label = st, y = ratio + 0.15), position = position_dodge(0.8), size = 3, vjust = 0) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3) +
  scale_fill_manual(values = c(HaploSweep = METHOD[["HaploSweep"]], "diPloSHIC or HaploSweep" = "grey60"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "GEA windows in sweep windows\n(observed / expected)") + theme_ch4(B) + xg + theme(legend.position = "top")

# ---- D ----
pb <- read.delim(file.path(S, "pbs_moments_joint_trios_20261119/continuation_20261204/results/pbs_top_tail_enrichment_diploshic.tsv"))
tri <- c(north_der_vs_anc_ref_southanc = "North frontier vs core\n(ref. South core)", south_der_vs_anc_ref_northanc = "South frontier vs core\n(ref. North core)",
         coast_der_vs_anc_ref_northanc = "Coast frontier vs core\n(ref. North core)")
pb$tri <- factor(tri[pb$pbs_id], levels = tri); pb$g <- gfac(gl[pb$group])
pb$branch <- factor(pb$branch, levels = c("focal", "comparison", "reference"))
pb$set <- factor(pb$sweep_set, levels = c("all", "hard", "soft")); pb$st <- SIG(pb$p_top5); pb$st[pb$st == "n.s."] <- ""
pb <- pb[!(pb$set == "all" & pb$branch %in% c("focal", "comparison")), ]   # = Fig 3E PBS (high)
pb <- merge(expand.grid(tri = levels(pb$tri), branch = levels(pb$branch), set = levels(pb$set)), pb[, c("tri", "branch", "set", "enrich_top5", "st")], all.x = TRUE)
pb$tri <- factor(pb$tri, levels = tri); pb$branch <- factor(pb$branch, levels = c("focal", "comparison", "reference"))
pb$set <- factor(pb$set, levels = c("all", "hard", "soft")); pb$st[is.na(pb$st)] <- ""
pD <- ggplot(pb, aes(branch, enrich_top5, fill = set)) + geom_col(position = position_dodge(0.8), width = 0.75, colour = "grey30", linewidth = 0.15) +
  geom_text(aes(label = st, y = ifelse(is.na(enrich_top5), 0, enrich_top5) + 0.1), position = position_dodge(0.8), size = 3, vjust = 0) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3) + facet_wrap(~ tri, nrow = 1) +
  scale_fill_manual(values = c(all = "grey60", hard = SWEEP[["hard"]], soft = SWEEP[["soft"]]), name = "Sweep windows of that branch's group") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "PBS branch (frontier = focal)", y = "Top-5% PBS windows\n(observed / expected)",
       subtitle = "All-window bars of focal and comparison branches: Fig 3E") + theme_ch4(B) + theme(legend.position = "top", plot.subtitle = element_text(size = B))

p <- (pB + labs(tag = "A")) / (pC + labs(tag = "B")) / (pD + labs(tag = "C")) +
  plot_layout(heights = c(1.05, 0.9, 1)) & theme(plot.tag = element_text(face = "bold", size = 10))
OUTD <- Sys.getenv("OUTD", file.path(O, "figures")); ggsave(file.path(OUTD, "S13_Fig_other_statistics.png"), p, width = 7.5, height = 8.5, dpi = 300, device = agg_png, bg = "white")
ggsave(file.path(OUTD, "S13_Fig_other_statistics.pdf"), p, width = 7.5, height = 8.5, device = grDevices::cairo_pdf)
print(sb); cat("done\n")
