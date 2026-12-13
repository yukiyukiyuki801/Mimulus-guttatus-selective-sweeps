source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
# S6 Table, diversity, LD, ROH, heterozygosity and genetic load per group, with
# ancestral-vs-derived tests, for all plants and without selfed G2+ lines.
# Sources (same as Fig 2 and S9 Fig):
#   results/six_group_anc_der_tests.tsv (software/six_group_tests.py): medians and tests used for the Fig 2 stars
#     (pi, Tajima's D: medians of 1-Mb block means of 25-kb primary-pass windows, Wilcoxon signed-rank on paired blocks;
#      heterozygosity, total ROH, load: per-individual medians, Mann-Whitney U, all plants and without G2+ lines)
#   selection_scans/selfing_sensitivity_diversity_roh_20261204/results/diversity_group_set_summary.tsv (genome-wide pi,
#     Watterson's theta, mean window Tajima's D; FULL and NO_G2PLUS sets; S9 Fig A)
#   selection_scans/ld_decay_figure_20261124/results/LD_decay_distances.tsv (50% / 90% LD decay; Fig 2B)
SS <- file.path(F, "selection_scans")
P <- list(North = c("north_anc_node672", "north_der_node968"), South = c("south_anc_node1145_noSCH", "south_der_node1194"),
          Coast = c("coast_anc_node997", "coast_der_node1057"))
GO <- unlist(P, use.names = FALSE)
TS <- read.delim(file.path(O, "results/six_group_anc_der_tests.tsv"))
fp <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3)))
fmt <- function(x, d = 4) ifelse(is.na(x), "", sub("\\.$", "", formatC(signif(x, d), format = "fg", digits = d, flag = "#")))
rows <- list()
add <- function(stat, set, summ, vals, diff, p, test) {
  r <- data.frame(Statistic = stat, `Sample set` = set, Summary = summ, check.names = FALSE)
  for (g in GO) r[[GL[[g]]]] <- vals[[g]]
  r$Test <- test
  for (c in names(P)) { r[[paste(c, "frontier - core")]] <- diff[[c]]; r[[paste(c, "p")]] <- p[[c]] }
  rows[[length(rows) + 1]] <<- r
}
SETL <- c(all = "All plants", without_G2plus = "Without selfed G2+ lines")
# ---- statistics with tests (six_group_anc_der_tests.tsv) ----
tested <- list(pi = c("Nucleotide diversity pi (25-kb windows)", "Median of 1-Mb block means", "Wilcoxon signed-rank, paired 1-Mb blocks"),
               tajimas_d = c("Tajima's D (25-kb windows)", "Median of 1-Mb block means", "Wilcoxon signed-rank, paired 1-Mb blocks"),
               heterozygosity = c("Heterozygosity per called site", "Median per individual", "Mann-Whitney U"),
               ROH_total_Mb = c("Total ROH >= 100 kb (Mb)", "Median per individual", "Mann-Whitney U"),
               load_deleterious = c("Frontier deleterious (SIFT <= 0.05) / synonymous", "Median per individual", "Mann-Whitney U"),
               load_lof = c("Frontier loss-of-function / synonymous", "Median per individual", "Mann-Whitney U"))
for (st in names(tested)) for (s in names(SETL)) {
  t <- TS[TS$statistic == st & TS$set == s, ]; if (!nrow(t)) next
  stopifnot(nrow(t) == 3)
  vals <- list(); diff <- list(); p <- list()
  for (c in names(P)) { x <- t[t$clade == c, ]; vals[[P[[c]][1]]] <- fmt(x$median_anc); vals[[P[[c]][2]]] <- fmt(x$median_der)
    diff[[c]] <- fmt(x$median_der - x$median_anc, 3); p[[c]] <- fp(x$p) }
  add(tested[[st]][1], SETL[[s]], tested[[st]][2], vals, diff, p, tested[[st]][3])
}
# number of individuals used in the per-individual tests
for (s in names(SETL)) {
  t <- TS[TS$statistic == "heterozygosity" & TS$set == s, ]; vals <- list()
  for (c in names(P)) { x <- t[t$clade == c, ]; vals[[P[[c]][1]]] <- as.character(x$n_anc); vals[[P[[c]][2]]] <- as.character(x$n_der) }
  add("Individuals (n)", SETL[[s]], "Count", vals, setNames(as.list(rep("", 3)), names(P)), setNames(as.list(rep("", 3)), names(P)), "")
}
# ---- genome-wide diversity, all plants vs without G2+ (no test) ----
dv <- read.delim(file.path(SS, "selfing_sensitivity_diversity_roh_20261204/results/diversity_group_set_summary.tsv"))
gws <- list(pi = "Genome-wide pi (all callable sites)", theta_w = "Genome-wide Watterson's theta", tajimas_d_mean_window = "Mean Tajima's D over windows")
for (st in names(gws)) for (s in c(FULL = "All plants", NO_G2PLUS = "Without selfed G2+ lines")) {
  k <- names(which(c(FULL = "All plants", NO_G2PLUS = "Without selfed G2+ lines") == s))
  d <- dv[dv$sample_set == k, ]; stopifnot(all(GO %in% d$group))
  v <- setNames(d[[st]], d$group); vals <- lapply(setNames(GO, GO), function(g) fmt(v[[g]]))
  diff <- lapply(P, function(pp) fmt(v[[pp[2]]] - v[[pp[1]]], 3))
  add(gws[[st]], s, "Pooled estimate", vals, diff, setNames(as.list(rep("", 3)), names(P)), "Not tested")
}
nn <- setNames(dv$n[dv$sample_set == "NO_G2PLUS"], dv$group[dv$sample_set == "NO_G2PLUS"])   # same plants as the per-individual no-G2+ tests
t <- TS[TS$statistic == "heterozygosity" & TS$set == "without_G2plus", ]
for (c in names(P)) stopifnot(nn[[P[[c]][1]]] == t$n_anc[t$clade == c], nn[[P[[c]][2]]] == t$n_der[t$clade == c])
# ---- LD decay (all plants, no test) ----
ld <- read.delim(file.path(SS, "ld_decay_figure_20261124/results/LD_decay_distances.tsv")); stopifnot(all(GO %in% ld$group))
for (k in c(decay50_kb = "LD decay to 50% (kb)", decay90_kb = "LD decay to 90% (kb)")) {
  col <- names(which(c(decay50_kb = "LD decay to 50% (kb)", decay90_kb = "LD decay to 90% (kb)") == k))
  v <- setNames(ld[[col]], ld$group)
  add(k, "All plants", "Distance where r2 has fallen 50% / 90% of the way from 0-500 bp to the 240-300 kb background",
      lapply(setNames(GO, GO), function(g) fmt(v[[g]], 3)), lapply(P, function(pp) fmt(v[[pp[2]]] - v[[pp[1]]], 3)),
      setNames(as.list(rep("", 3)), names(P)), "Not tested")
}
tab <- do.call(rbind, rows)
stopifnot(nrow(tab) == 10 + 2 + 6 + 2, !anyNA(tab$Statistic))
# check: values equal the Fig 2 test table
stopifnot(tab[tab$Statistic == tested$pi[1], "North core"] == fmt(TS$median_anc[TS$statistic == "pi" & TS$clade == "North"]))
write_tab(tab, "T_diversity_tests", "<NUM> Table. Diversity, linkage disequilibrium, runs of homozygosity, heterozygosity and genetic load in the six groups, with core-versus-frontier tests.",
  c("Values are per group; 'frontier - core' is the frontier minus the core value within each clade (North, South, Coast).",
    "pi and Tajima's D (25-kb windows): 25-kb windows with >= 30% callable sequence were averaged within 1-Mb blocks; values are medians of block means; blocks present in both groups of a clade were compared with a two-sided Wilcoxon signed-rank test (blocks reduce window autocorrelation). Tested with all plants only.",
    "Heterozygosity per called site, total ROH (PLINK, runs >= 100 kb) and genetic load (est-sfs weighted derived deleterious or loss-of-function alleles divided by synonymous, SNPable-masked): medians per individual (Fig 2F plots means), two-sided Mann-Whitney U test, for all plants and without selfed lab lines of generation G2 or later (G2+).",
    "Genome-wide pi, Watterson's theta and mean Tajima's D are pooled estimates over all callable sites for all plants and without G2+ lines; not tested (one value per group). Coast without G2+ lines has only 6 and 5 plants.",
    "LD decay: distances from the per-group r2 decay curves (Fig 2B); not tested.",
    "p values are not corrected for multiple tests. These are the tests shown as stars in Fig 2."))
cat("T_diversity_tests rows", nrow(tab), "cols", ncol(tab), "\n")
