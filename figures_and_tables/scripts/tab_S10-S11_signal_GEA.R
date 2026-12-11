source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
# enrichment of other signals at sweep windows (Fig 3F and S12 Fig GEA panel).
# Sources:
#   selection_scans/sweep_window_stat_enrichment_20261205/results/all_enrichment_at_diploshic_sweeps.tsv (Fig 3F; built by
#     software/combine.py there from stat_tail, clr_tail, extra_stat_tail, PBS (pbs_top_tail_enrichment_diploshic.tsv, own branch)
#     and H18 GEA)
#   selection_scans/hardsoft_colonization_hypotheses_20261112/results/H18_GEA_overlap_diploshic_haplosweep.tsv (S12 Fig GEA panel)
SS <- file.path(F, "selection_scans")
en <- read.delim(file.path(SS, "sweep_window_stat_enrichment_20261205/results/all_enrichment_at_diploshic_sweeps.tsv"), check.names = FALSE)
fig <- c("FST (high)" = 5, "PBS (high)" = 5, "XP-EHH (der vs anc)" = 5, "GEA WZA (top 1%, any PC)" = 1, "SweepFinder2 CLR (high)" = 5,
         "pi (low)" = 5, "Tajima's D (low)" = 5, "dxy (low)" = 5, "Fis (high)" = 5)            # rows of Fig 3F (fig3_sweeps.R)
lab <- c("FST (high)" = "FST, high tail", "PBS (high)" = "PBS (own branch), high tail", "XP-EHH (der vs anc)" = "XP-EHH (derived vs ancestral), group-oriented tail",
         "GEA WZA (top 1%, any PC)" = "GEA (BayPass WZA, any climate PC)", "SweepFinder2 CLR (high)" = "SweepFinder2 CLR (50-kb maximum), high tail",
         "pi (low)" = "pi, low tail", "Tajima's D (low)" = "Tajima's D, low tail", "dxy (low)" = "dxy, low tail", "dxy (high)" = "dxy, high tail", "Fis (high)" = "Fis, high tail")
stopifnot(all(en$statistic %in% names(lab)), all(en$group %in% names(GL)))
en$key <- paste(en$statistic, en$tail_pct)
keys <- unique(en$key[order(match(en$statistic, names(lab)), -en$tail_pct)])
tab <- do.call(rbind, lapply(keys, function(k) { x <- en[en$key == k, ]
  r <- data.frame(Statistic = lab[[x$statistic[1]]], `Tail (%)` = x$tail_pct[1],
    `Classifier input` = ifelse(x$classifier_input[1] %in% c(TRUE, "True"), "yes", "no"),
    `Shown in Fig 3` = ifelse(x$statistic[1] %in% names(fig) && fig[[x$statistic[1]]] == x$tail_pct[1], "yes", "no"), check.names = FALSE)
  for (g in names(GL)) { y <- x[x$group == g, ]; stopifnot(nrow(y) == 1)
    r[[paste(GL[[g]], "fold")]] <- round(y$enrichment, 2); r[[paste(GL[[g]], "p")]] <- signif(y$p, 2) }
  r }))
stopifnot(sum(tab$`Shown in Fig 3` == "yes") == length(fig), nrow(tab) == 19)
tab <- tab[tab$`Shown in Fig 3` == "no", ]; tab$`Shown in Fig 3` <- NULL; stopifnot(nrow(tab) == 10)
write_tab(tab, "T_signal_enrichment", "<NUM> Table. Enrichment of other selection signals at high-confidence diPloSHIC sweep windows: stricter (1%) tails and high dxy.",
  c("Sweep windows: each group's 50-kb diPloSHIC targets with P(hard)+P(soft) >= 0.9 after removing SNP-poor targets (< 200 within-group segregating SNPs or < 30% callable), any type. Background: all other kept targets of the group.",
    "Fold = fraction of sweep windows in the group's genome-wide tail divided by the tail size (5% or 1%). 25-kb statistics: each 25-kb window takes the label of its 50-kb target. SweepFinder2 CLR: maximum CLR per 50-kb target. GEA: 50-kb targets with either 25-kb half in the BayPass WZA empirical top 1% for any of climate PC1-3.",
    "FST and dxy: between the group and its sister (ancestral vs derived of the same clade). PBS: this group's branch in its derived-ancestral-reference trio. XP-EHH: derived vs ancestral, standardized genome-wide; tail = long haplotypes in this group.",
    "p: one-sided, from chromosome-wise circular shifts of the sweep labels (1,000 shifts; GEA 10,000), which keep the clustering of neighbouring windows; smallest possible p = 0.001 (GEA 0.0001).",
    "Classifier input: pi and Tajima's D are among the diPloSHIC input features, so their enrichment is partly built in; the other statistics are not seen by the classifier.",
    "The main tails (5% for FST, PBS, XP-EHH, CLR, pi, Tajima's D, low dxy and Fis; 1% for GEA) are shown in Fig 3E and are not repeated here. p values are not corrected for multiple tests."))
cat("T_signal_enrichment", dim(tab), "\n")
# ---- GEA overlap by sweep method (S12 Fig) ----
gg <- read.delim(file.path(SS, "hardsoft_colonization_hypotheses_20261112/results/H18_GEA_overlap_diploshic_haplosweep.tsv"))
SL <- c(diPloSHIC = "diPloSHIC (P(hard)+P(soft) >= 0.9)", HaploSweep_top1 = "HaploSweep WZA top 1%", HaploSweep_top5 = "HaploSweep WZA top 5%",
        union_top1 = "diPloSHIC or HaploSweep top 1%", union_top5 = "diPloSHIC or HaploSweep top 5%", both_top1 = "diPloSHIC and HaploSweep top 1%",
        both_top5 = "diPloSHIC and HaploSweep top 5%")
stopifnot(all(gg$sweep_set %in% names(SL)), nrow(gg) == 6 * 7)
gt <- data.frame(Group = GL[gg$group], `Sweep set` = SL[gg$sweep_set], `Kept targets` = gg$windows, `GEA targets` = gg$gea_windows,
  `Sweep targets` = gg$sweep_windows, `Sweep targets with GEA` = gg$overlap, Expected = gg$expected, `Observed / expected` = gg$ratio,
  `Circular-shift p` = signif(gg$p_enrichment, 3), check.names = FALSE)
gt$Group <- factor(gt$Group, levels = GL); gt <- gt[order(gt$Group, match(gg$sweep_set, names(SL))), ]; gt$Group <- as.character(gt$Group)
# check: diPloSHIC rows equal the GEA row of the enrichment table
for (g in names(GL)) stopifnot(abs(gt$`Observed / expected`[gt$Group == GL[[g]] & gt$`Sweep set` == SL[["diPloSHIC"]]] -
  tab[tab$Statistic == lab[["GEA WZA (top 1%, any PC)"]], paste(GL[[g]], "fold")]) < 0.01)
keep <- c("HaploSweep_top1", "union_top1", "both_top1", "both_top5")   # diPloSHIC row = Fig 3E; HaploSweep top 5% and union top 5% = S12 Fig B
gt <- gt[gg$sweep_set[match(rownames(gt), rownames(gg))] %in% keep | FALSE, ]
write_tab(gt, "T_GEA_overlap_by_method", "<NUM> Table. Overlap of GEA outlier windows with HaploSweep top-1% windows and with windows called by both sweep methods.",
  c("Kept targets: 50-kb targets passing the SNP filter (>= 200 within-group segregating SNPs, >= 30% callable) with GEA data. GEA targets: either 25-kb half in the BayPass WZA empirical top 1% for any of climate PC1-3 (25-kb windows with >= 30% callable sequence).",
    "Sweep sets: diPloSHIC = P(hard)+P(soft) >= 0.9 (any type); HaploSweep = WZA empirical top 1% or 5% of the same targets; 'or' = union; 'and' = targets called by both.",
    "Expected = sweep targets x GEA targets / kept targets. p: one-sided, 10,000 chromosome-wise circular shifts of the sweep labels (same shifts for all sets within a group); smallest possible p = 0.0001.",
    "Not repeated here: diPloSHIC windows (Fig 3E), HaploSweep top 5% and the top-5% union (S12 Fig B). p values are not corrected for multiple tests."))
cat("T_GEA_overlap_by_method", dim(gt), "\n")
