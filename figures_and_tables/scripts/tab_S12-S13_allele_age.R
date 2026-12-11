# tables of allele age (Relate, interval rule vs FSC split) and CLUES2 selection strength for the
# current sweep windows (keep_primary: >= 200 SNPs, >= 30% callable; P(hard)+P(soft) >= 0.9; 3-fold type rule). Matches S14 Fig A-C.
# Sources (read-only):
#   selection_scans/q2_clues2_current_windows_20261205/results/Q2_current_windows_markers.tsv, Q2_current_windows_summary.tsv
#   selection_scans/q2_clues2_current_windows_20261205/results/CLUES2_current_windows_markers.tsv, CLUES2_current_windows_der_vs_anc.tsv
#   selection_scans/clues2_north_isafe_recent_selection_20261108/results/selection_coefficients.tsv
#   selection_scans/clues2_{coast,south}_isafe_recent_20261111/results/selection_coefficients.tsv
# Writes tabs T_relate_age, T_clues2 (summary) and data file tables/data/D_clues2_markers (per window / marker).
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
# write_data: shared helper in table_helpers.R (numbered file names, 8 Dec 2026)
S <- file.path(F, "selection_scans"); D <- file.path(S, "q2_clues2_current_windows_20261205/results")
cl <- c(north = "North", south = "South", coast = "Coast"); lin <- c(anc = "ancestral", der = "derived")
GO6 <- unname(GL)

# ---------------- T_relate_age ----------------
m <- read.delim(file.path(D, "Q2_current_windows_markers.tsv"))
m <- m[m$marker_recipe == "native_default_top1_iSAFE" & m$central_sweep_score >= 0.9, ]
m <- m[!duplicated(m[, c("pair", "target", "unique_mutation_id")]), ]           # as S14 Fig A/B
m$Group <- paste(cl[m$pair], lin[m$target])
sm <- read.delim(file.path(D, "Q2_current_windows_summary.tsv"))
sm <- sm[sm$support_cutoff == 0.9 & sm$recipe == "native_default_top1_iSAFE", ]
one <- function(d, g, ty) {
  p <- d$pair[1]; t <- d$target[1]; s <- sm[sm$pair == p & sm$type == ty, ]
  n <- nrow(d); k <- table(factor(d$interval_assignment, levels = c("pre", "ambiguous", "post")))
  if (ty == "all") stopifnot(n == s[[paste0(t, "_n")]], abs(k[["post"]] / n - s[[paste0(t, "_frac_post")]]) < 1e-9)
  data.frame(Group = g, `Window type` = ty, `Markers dated` = n,
    `Pre-split` = k[["pre"]], Ambiguous = k[["ambiguous"]], `Post-split` = k[["post"]],
    `Fraction post-split` = round(k[["post"]] / n, 3),
    `False-post rate (simulated)` = round(s[[paste0(t, "_false_post_rate")]], 3),
    `Post-split excess` = round(k[["post"]] / n - s[[paste0(t, "_false_post_rate")]], 3),
    `Fraction private and young` = round(mean(d$origin == "private_young"), 3),
    `Median age (generations)` = round(median(d$age_median)),
    `Median lower 95% bound` = round(median(d$age_lower95)), `Median upper 95% bound` = round(median(d$age_upper95)),
    `Median age / split` = round(median(d$age_over_split), 2),
    `FSC split (generations)` = round(d$split_point[1]),
    `Split 95% CI` = sprintf("%s-%s", format(round(d$split_lower95[1]), big.mark = ","), format(round(d$split_upper95[1]), big.mark = ",")),
    check.names = FALSE)
}
A <- do.call(rbind, lapply(GO6, function(g) { d <- m[m$Group == g, ]
  rbind(one(d, g, "all"), do.call(rbind, lapply(c("hard", "soft", "ambiguous"), function(ty) if (any(d$type3 == ty)) one(d[d$type3 == ty, ], g, ty)))) }))
stopifnot(sum(A$`Markers dated`[A$`Window type` == "all"]) == nrow(m), all(A$Ambiguous + A$`Pre-split` + A$`Post-split` == A$`Markers dated`))
ct <- sm[sm$type == "all", ]
ctxt <- sprintf("%s derived minus ancestral post-split excess %+.2f [95%% CI %+.2f, %+.2f]; private-young fraction %+.2f [%+.2f, %+.2f].",
  cl[ct$pair], ct$der_minus_anc_post_excess, ct$der_minus_anc_post_excess_lo, ct$der_minus_anc_post_excess_hi,
  ct$der_minus_anc_frac_private_young, ct$der_minus_anc_frac_private_young_lo, ct$der_minus_anc_frac_private_young_hi)
write_tab(A, "T_relate_age", "<NUM> Table. Relate ages of sweep-window alleles relative to the FSC split, per group and window type.",
  c("Windows: 50-kb diPloSHIC targets with >= 200 segregating SNPs and >= 30% callable, P(hard)+P(soft) >= 0.9; window type by the 3-fold rule (hard if P(hard) >= 3 P(soft), soft if the reverse, otherwise ambiguous). 'all' = all three types.",
    "Marker: native top-1 iSAFE SNP of each window, kept only when the Relate-dated derived allele (Porch polarization) is the focal-enriched allele; each unique mutation counted once per group.",
    "Pre-split / post-split: Relate 95% age interval entirely older / younger than the FSC split 95% bootstrap CI of the pair; ambiguous = overlap.",
    "False-post rate: fraction of truly pre-split selected alleles called post-split in Relate simulations with real-data settings (Q7b; 'all' windows, per focal group). Post-split excess = fraction post-split minus false-post rate.",
    "Private and young: allele absent from the partner group (< 10%) and median age younger than the split.",
    "Median age and bounds: medians across markers of each marker's Relate median, lower and upper 95% bound (generations; 1 generation = 1 year).",
    "Derived minus ancestral, 1,000 bootstraps over 1-Mb blocks (all window types):", ctxt,
    "Relate overestimates the ages of young alleles in simulations, so post-split fractions are lower bounds; the marker is linked to the sweep, not a known causal allele."))

# ---------------- T_clues2 ----------------
M <- read.delim(file.path(D, "CLUES2_current_windows_markers.tsv"))
RT <- c(north = "clues2_north_isafe_recent_selection_20261108", coast = "clues2_coast_isafe_recent_20261111", south = "clues2_south_isafe_recent_20261111")
co <- do.call(rbind, lapply(names(RT), function(p) { x <- read.delim(file.path(S, RT[[p]], "results/selection_coefficients.tsv")); x$pair <- p; x }))
key <- function(d) paste(d$pair, d$target, d$chrom, as.integer(d$position1))
two <- co[co$model == "two_epoch", ]; con <- co[co$model == "constant", ]
stopifnot(!any(duplicated(key(two))), !any(duplicated(key(con))))
M$k <- key(M); i2 <- match(M$k, key(two)); i1 <- match(M$k, key(con))
est <- M$estimable %in% c(TRUE, "True")
stopifnot(all(!is.na(i2[est])), all(two$state[i2[est]] == "complete"), all(abs(two$s_recent[i2[est]] - M$s_recent[est]) < 1e-9))
dAIC <- con$AIC_relative_to_neutral[i1] - two$AIC_relative_to_neutral[i2]
stopifnot(all(abs(dAIC[est] - M$delta_AIC_constant_minus_two[est]) < 1e-6))
status <- ifelse(est, "fitted", ifelse(!is.na(M$no_marker_reason) & M$no_marker_reason != "", "no eligible iSAFE marker",
                 ifelse(!is.na(i2), paste("not estimable:", two$reason[i2]), "not estimable: candidate fixed or not fitted")))
r6 <- function(x) signif(x, 4)
B <- data.frame(Group = paste(cl[M$pair], lin[M$target]), Chromosome = M$chrom,
  `Window start (bp)` = M$start0, `Window end (bp)` = M$start0 + 50000, `P(hard)+P(soft)` = round(M$score, 3), `Window type` = M$type,
  `Marker position (bp)` = ifelse(is.na(M$position1), NA, as.integer(M$position1)), `Derived allele` = two$derived_base[i2],
  `iSAFE rank` = two$isafe_rank[i2], `Focal frequency` = round(two$target_frequency[i2], 3), `Partner frequency` = round(two$paired_frequency[i2], 3),
  Status = status,
  `s constant` = ifelse(est, r6(con$s_recent[i1]), NA), `s constant lower 95%` = ifelse(est, r6(con$recent_lower95[i1]), NA), `s constant upper 95%` = ifelse(est, r6(con$recent_upper95[i1]), NA),
  `logLR constant` = ifelse(est, con$logLR[i1], NA),
  `s recent (0-20k gen)` = ifelse(est, r6(two$s_recent[i2]), NA), `s recent lower 95%` = ifelse(est, r6(two$recent_lower95[i2]), NA), `s recent upper 95%` = ifelse(est, r6(two$recent_upper95[i2]), NA),
  `s older (20-50k gen)` = ifelse(est, r6(two$s_older[i2]), NA), `s older lower 95%` = ifelse(est, r6(two$older_lower95[i2]), NA), `s older upper 95%` = ifelse(est, r6(two$older_upper95[i2]), NA),
  `logLR two-epoch` = ifelse(est, two$logLR[i2], NA),
  `delta AIC (constant - two-epoch)` = ifelse(est, round(dAIC, 3), NA),
  `Preferred model` = ifelse(est, ifelse(dAIC > 2, "two-epoch", "constant"), NA), check.names = FALSE)
B <- B[order(match(B$Group, GO6), B$Chromosome, B$`Window start (bp)`), ]
stopifnot(nrow(B) == 914, sum(B$Status == "fitted") == 385)
cs <- read.delim(file.path(D, "CLUES2_current_windows_der_vs_anc.tsv"))
cn <- sprintf("%s: derived minus ancestral median s recent %+.5f [95%% CI %+.5f, %+.5f] (%d / %d fitted markers).", cl[cs$pair],
  cs$der_minus_anc_median_s_recent, cs$lo95, cs$hi95, cs$n_anc, cs$n_der)
write_data(B, "D_clues2_markers", "<NUM> Data. CLUES2 selection estimates per marker.",
  c("One row per current sweep window (50-kb diPloSHIC target, >= 200 SNPs, >= 30% callable, P(hard)+P(soft) >= 0.9; type by the 3-fold rule).",
    "Marker: native iSAFE candidate of the window that passed the predefined QC (focal derived frequency >= 0.5, focal minus partner >= 0.20, >= 90% called); positions 1-based. Window start 0-based.",
    "Status: fitted; no eligible iSAFE marker (no candidate passed QC); not estimable (allele fixed, or the Relate branch sampler changed the observed allele states).",
    "CLUES2 on 20 sampled Relate genealogies of the focal group, horizon 50,000 generations, h = 0.5, |s| <= 0.1. Constant model: one s over 0-50,000 generations. Two-epoch model: s recent (0-20,000) and s older (20,000-50,000). 95% intervals are native normal approximations.",
    "logLR: log-likelihood ratio against s = 0. Preferred model: two-epoch if its AIC is lower by > 2.",
    "Group comparisons use the two-epoch s recent (1,000 bootstraps over 1-Mb blocks):", cn,
    "s is estimated given each group's own Relate coalescence history; the marker is linked to the sweep, not a known causal allele."))
# summary per group and window type (two-epoch s recent, as in S14 Fig C)
q <- function(x, p) signif(quantile(x, p, names = FALSE), 3)
C2 <- do.call(rbind, lapply(GO6, function(g) do.call(rbind, lapply(c("all", "hard", "soft", "ambiguous"), function(ty) {
  d <- B[B$Group == g & (ty == "all" | B$`Window type` == ty), ]; if (!nrow(d)) return(NULL); e <- d[d$Status == "fitted", ]
  data.frame(Group = g, `Window type` = ty, `Sweep windows` = nrow(d), `Fitted markers` = nrow(e),
    `No eligible marker` = sum(d$Status == "no eligible iSAFE marker"), `Not estimable` = sum(grepl("^not estimable", d$Status)),
    `Median s recent` = if (nrow(e)) q(e$`s recent (0-20k gen)`, .5) else NA,
    `IQR s recent` = if (nrow(e)) sprintf("%s to %s", q(e$`s recent (0-20k gen)`, .25), q(e$`s recent (0-20k gen)`, .75)) else NA,
    `Recent CI above 0` = sum(e$`s recent lower 95%` > 0), `Recent CI below 0` = sum(e$`s recent upper 95%` < 0),
    `Median s older` = if (nrow(e)) q(e$`s older (20-50k gen)`, .5) else NA,
    `Two-epoch preferred` = sum(e$`Preferred model` == "two-epoch"), `Constant preferred` = sum(e$`Preferred model` == "constant"), check.names = FALSE) }))))
ref <- read.delim(file.path(D, "CLUES2_current_windows_summary.tsv"))
ref$Group <- paste(cl[ref$pair], lin[ref$target]); j <- match(paste(C2$Group, C2$`Window type`), paste(ref$Group, ref$type))
stopifnot(all(!is.na(j)), all(C2$`Sweep windows` == ref$current_windows[j]), all(C2$`Fitted markers` == ref$fitted[j]),
          all(is.na(ref$median_s_recent[j]) | abs(C2$`Median s recent` - ref$median_s_recent[j]) <= 1e-5))
write_tab(C2, "T_clues2", "<NUM> Table. CLUES2 selection strength of sweep-window markers, per group and window type.",
  c("Sweep windows: 50-kb diPloSHIC targets with >= 200 segregating SNPs and >= 30% callable, P(hard)+P(soft) >= 0.9; window type by the 3-fold rule; 'all' = all types.",
    "Fitted markers: windows with a native iSAFE marker that passed QC and a complete CLUES2 fit. No eligible marker: no candidate passed QC. Not estimable: allele fixed or allele states changed by the Relate branch sampler.",
    "s recent / s older: two-epoch CLUES2 model (0-20,000 and 20,000-50,000 generations), h = 0.5, 20 Relate genealogies of the focal group. IQR across markers. Recent CI above / below 0: markers whose native 95% interval of s recent excludes 0.",
    "Two-epoch preferred: AIC lower than the constant-s model by > 2; otherwise constant.",
    "Derived minus ancestral median s recent, 1,000 bootstraps over 1-Mb blocks:", cn,
    "s depends on each group's own Relate coalescence history; markers are linked to the sweep, not known causal alleles. Per-marker estimates: CLUES2 data file."))
cat("relate", dim(A), "clues", dim(C2), "markers", dim(B), "\n")
