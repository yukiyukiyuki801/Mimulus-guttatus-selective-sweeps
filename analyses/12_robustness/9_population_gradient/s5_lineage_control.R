# step 5: is the per-population distance gradient explained by 22-clade lineage?
# (1) lmer(metric ~ km/100 + (1 | lineage)) per clade x classifier x design (lmerTest Satterthwaite p); (2) Spearman within lineages
# with >= 4 populations. Writes results/lineage_controlled_gradient.tsv and results/within_lineage_gradient.tsv.
suppressMessages({library(lme4); library(lmerTest)})
R <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208"
U <- read.delim(file.path(R, "results/unit_vs_control_summary.tsv")); U$km100 <- U$km_from_core / 100
rows <- list(); wl <- list()
for (k in split(U, list(U$design, U$clade3, U$classifier_role), drop = TRUE)) {
  for (y in c("hard_share", "soft", "hard_share_minus_ctrl")) {
    g <- k[!is.na(k[[y]]), ]
    if (nrow(g) < 6 || length(unique(g$lineage)) < 2) next
    m <- tryCatch(suppressMessages(lmer(as.formula(paste(y, "~ km100 + (1 | lineage)")), data = g)), error = function(e) NULL)
    if (is.null(m)) next
    co <- summary(m)$coefficients
    rows[[length(rows) + 1]] <- data.frame(design = g$design[1], clade3 = g$clade3[1], classifier_role = g$classifier_role[1], metric = y,
      n_pops = nrow(g), n_lineages = length(unique(g$lineage)), slope_per_100km = co["km100", "Estimate"], p = co["km100", "Pr(>|t|)"],
      lineage_sd = attr(VarCorr(m)$lineage, "stddev"), singular = isSingular(m))
  }
  for (h in split(k, k$lineage)) if (nrow(h) >= 4) {
    ct <- suppressWarnings(cor.test(h$km_from_core, h$hard_share, method = "spearman"))
    wl[[length(wl) + 1]] <- data.frame(design = h$design[1], clade3 = h$clade3[1], classifier_role = h$classifier_role[1], lineage = h$lineage[1],
      n_pops = nrow(h), km_range = diff(range(h$km_from_core)), rho_hard_share = unname(ct$estimate), p = ct$p.value)
  }
}
A <- do.call(rbind, rows); B <- do.call(rbind, wl)
write.table(A, file.path(R, "results/lineage_controlled_gradient.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(B, file.path(R, "results/within_lineage_gradient.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
options(width = 250); print(format(A, digits = 3)); print(format(B, digits = 3))
