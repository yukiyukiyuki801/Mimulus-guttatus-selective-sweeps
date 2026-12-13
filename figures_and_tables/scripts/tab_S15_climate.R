# S15 Table, present-day climate and LGM-to-present in-situ climate change of derived vs
# ancestral groups within each clade. WorldClim only (user). Source (read-only):
# climate_paleo_20261201/consistent_tests_20261208/results/worldclim_anc_der_tests.tsv (worldclim_consistent_tests.py).
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
x <- read.delim(file.path(F, "climate_paleo_20261201/consistent_tests_20261208/results/worldclim_anc_der_tests.tsv"))
stopifnot(nrow(x) == 21)
VL <- c(present_bio5 = "Max. temperature of warmest month (BIO5, degC)", present_bio6 = "Min. temperature of coldest month (BIO6, degC)",
        present_bio8 = "Mean temperature of wettest quarter (BIO8, degC)", present_bio12 = "Annual precipitation (BIO12, mm)",
        present_bio15 = "Precipitation seasonality (BIO15, CV %)", present_bio18 = "Precipitation of warmest quarter (BIO18, mm)",
        insitu_change_PC12 = "In-situ change, LGM to present (PC1-PC2 distance)")
sc <- ifelse(x$measure %in% c("present_bio5", "present_bio6", "present_bio8"), 0.1, 1)
T <- data.frame(Clade = x$clade, Measure = VL[x$measure], `Populations core/frontier` = sprintf("%d / %d", x$n_pop_anc, x$n_pop_der),
                `Cells core/frontier` = sprintf("%d / %d", x$n_cell_anc, x$n_cell_der),
                `Median core` = signif(x$median_anc * sc, 3), `Median frontier` = signif(x$median_der * sc, 3),
                `Rank-biserial r (der - anc)` = round(x$rank_biserial_der_minus_anc, 2), p = signif(x$p, 2), `q (BH)` = signif(x$q_BH, 2), check.names = FALSE)
T <- T[order(match(T$Clade, c("North", "South", "Coast")), match(x$measure, names(VL))), ]
write_tab(T, "T_climate", "<NUM> Table. Present-day climate and climate change since the Last Glacial Maximum at frontier vs core sites within each clade.",
  c("Climate: WorldClim 1.4 at 5 arc-min; present (1960-1990) and LGM (mean of CCSM4, MIROC-ESM and MPI-ESM-P), sampled at the 313 population coordinates of the 662 M. guttatus plants.",
    "In-situ change: Euclidean distance between the present and LGM scores of the same grid cell on PC1 and PC2 of a PCA of the six variables over all regional cells of both periods pooled (PC1 47.2%, PC2 30.2%); no ice mask.",
    "Tests: one value per WorldClim cell within each group (no cell was shared by the two groups of a clade); two-sided Wilcoxon rank-sum; rank-biserial r > 0 means frontier higher. q: Benjamini-Hochberg across all 21 tests.",
    "Tests do not model spatial autocorrelation among sites."))
print(T)
