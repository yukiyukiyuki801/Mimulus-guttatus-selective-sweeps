# task 4b: lineage-controlled gradient (same model as
# population_sweeps_existing_classifiers_20261114/software/s5_lineage_control.R), per window rule.
# lmer(metric ~ km/100 + (1 | lineage)), lmerTest Satterthwaite p. Run: module load R/4.4.1-foss-2022b; Rscript t4b_lineage_control.R
suppressMessages({library(lme4); library(lmerTest)})
R <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_pop55_20261208"
U <- read.delim(file.path(R, "results/population_unit_vs_control_current_rules.tsv")); U$km100 <- U$km_from_core / 100
rows <- list()
for (k in split(U, list(U$rule, U$design, U$clade3, U$classifier_role), drop = TRUE)) {
  for (y in c("hard_share", "soft", "hard_share_minus_ctrl")) {
    g <- k[!is.na(k[[y]]), ]
    if (nrow(g) < 6 || length(unique(g$lineage)) < 2) next
    m <- tryCatch(suppressMessages(lmer(as.formula(paste(y, "~ km100 + (1 | lineage)")), data = g)), error = function(e) NULL)
    if (is.null(m)) next
    co <- summary(m)$coefficients
    rows[[length(rows) + 1]] <- data.frame(rule = g$rule[1], design = g$design[1], clade3 = g$clade3[1], classifier_role = g$classifier_role[1], metric = y,
      n_pops = nrow(g), n_lineages = length(unique(g$lineage)), slope_per_100km = co["km100", "Estimate"], p = co["km100", "Pr(>|t|)"],
      lineage_sd = attr(VarCorr(m)$lineage, "stddev"), singular = isSingular(m))
  }
}
A <- do.call(rbind, rows)
write.table(A, file.path(R, "results/population_lineage_controlled_current_rules.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
options(width = 250); print(format(A[A$metric != "soft" | TRUE, ], digits = 3))
