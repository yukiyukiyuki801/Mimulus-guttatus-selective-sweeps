# summary table of the robustness tests of the ancestral-hard / derived-soft contrast.
# One row per test; numbers are computed here from the tables plotted in Fig 4 and S16 Fig (and S8, S10, S15 Figs) where possible,
# otherwise quoted from note 43 (../43_hardsoft_colonization_hypotheses.md; H0/H0c, H13, B1, B7).
# Sources (read-only): selection_scans/robustness_current_rules_20261205/results/{diploshic_heldout_AUC, structured_sims_current_rule,
#   pooling_current_rules_summary, c4b_expansion_current_rules, c5_sample_size_current_rules, c1_corrected_current_rules_summary}.tsv;
#   hardsoft_colonization_hypotheses_20261112/results/{H14_classifier_swap_current_rule, H13_crossdemography_current_rule}.tsv;
#   diploshic_{south_anc_noG2plus_20261204, noG2plus_north_anc_20261205, noG2plus_south_der_20261205}/results/summary_by_subset.tsv;
#   paper_figures_plosbio_20261204/results/S13_panel{A..F}_used.tsv (S15 Fig) and S7_hard_share_by_rule_used.tsv (S12 Fig A);
#   relate_age_recovery_presplit_20261123/results/q7b_true_origin_by_group.tsv;
#   current_rule_retabulation_20261207/results/{B1_shared_standing_current_rules, B7_window_fdM_current_rules, B7_candidate_windows_current_rules}.tsv
#   (B1 and B7 rerun under the current rules, 8 Dec 2026); species_level_introgression_20261113/results/B7_genomewide_anc_vs_der.tsv.
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
S <- file.path(F, "selection_scans"); R <- file.path(S, "robustness_current_rules_20261205/results")
H <- file.path(S, "hardsoft_colonization_hypotheses_20261112/results"); U <- file.path(O, "results")
f2 <- function(x) sprintf("%.2f", x); rng <- function(x, d = 2) sprintf(paste0("%.", d, "f-%.", d, "f"), min(x), max(x))
GS <- c(north_anc_node672 = "North core", north_der_node968 = "North frontier", south_anc_node1145_noSCH = "South core",
        south_der_node1194 = "South frontier", coast_anc_node997 = "Coast core", coast_der_node1057 = "Coast frontier")

# held-out accuracy
au <- read.delim(file.path(R, "diploshic_heldout_AUC.tsv")); au$group <- to_cf(au$group)
r_auc <- sprintf("AUC sweep vs not %s (Coast frontier %.2f); hard vs soft %s.", rng(au$AUC_sweep_vs_nonsweep[au$group != "Coast frontier"], 3),
                 au$AUC_sweep_vs_nonsweep[au$group == "Coast frontier"], rng(au$AUC_hard_vs_soft))
# classifier swap
a <- read.delim(file.path(H, "H14_classifier_swap_current_rule.tsv")); a <- a[a$cutoff == 0.9 & a$n_hard + a$n_soft > 0, ]
hs <- function(fe) a$hard_share[a$features_of == fe & a$classifier_of != "north_der_node968" & !(a$classifier_of %in% "south_anc_node1145_noSCH")]
sw <- function(anc, der) { x <- merge(a[a$features_of == anc, c("classifier_of", "hard_share", "n_hard")], a[a$features_of == der, c("classifier_of", "hard_share", "n_hard")], by = "classifier_of")
  x <- x[x$n_hard.x + x$n_hard.y > 0, ]; c(n = nrow(x), wins = sum(x$hard_share.x > x$hard_share.y)) }
sN <- sw("north_anc_node672", "north_der_node968"); sS <- sw("south_anc_node1145_noSCH", "south_der_node1194"); sC <- sw("coast_anc_node997", "coast_der_node1057")
r_swap <- sprintf("Core > frontier proportion of hard sweeps under %d of %d classifiers that call any hard window in North and %d of %d in South; Coast core > frontier under %d of %d. Hard-window counts vary 0-77 with the classifier; the North frontier classifier calls no hard window in any group.",
                  sN[["wins"]], sN[["n"]], sS[["wins"]], sS[["n"]], sC[["wins"]], sC[["n"]])
# structured SLiM
st <- read.delim(file.path(R, "structured_sims_current_rule.tsv")); st <- st[st$subset == "all", ]
ne <- st[st$true_class == "neutral", ]; hd <- st[st$true_class == "hard", ]; sf <- st[st$true_class == "soft", ]
nd <- hd[hd$group == "north_der_node968", ]; cds <- sf[sf$group == "coast_der_node1057", ]
r_st <- sprintf("Neutral called a sweep in %s%% of histories. Typed true hard sweeps called hard: share %s. North frontier true hard: %.0f%% hard, %.0f%% soft, %.0f%% ambiguous. True soft typed soft in all groups except Coast frontier (%.0f%% hard, %.0f%% soft).",
  rng(100 * (1 - ne$not_sweep), 1), rng(hd$hard_share), 100 * nd$hard, 100 * nd$soft, 100 * nd$ambiguous, 100 * cds$hard, 100 * cds$soft)
# cross-demography (discoal, all six CNNs)
cd <- read.delim(file.path(H, "H13_crossdemography_current_rule.tsv"))
# single sites
pc <- read.delim(file.path(R, "pooling_current_rules_summary.tsv")); pc$g <- GS[pc$group]
s1 <- function(site) pc[pc$site == site, ]
k1 <- s1("199+SDP"); k2 <- s1("291+KFC"); k3 <- s1("126")
r_site <- sprintf("North frontier sites %.2f (SDP, n = 5; same-n draws %.2f, range %.2f-%.2f) and %.2f (KFC, n = 11; draws %.3f); North core sites %s; South frontier site 126 %.2f (draws %.2f); South core sites %s; Coast core sites %s.",
  k1$local_hard_share, k1$random_hard_share_mean, k1$random_hard_share_min, k1$random_hard_share_max, k2$local_hard_share, k2$random_hard_share_mean,
  rng(pc$local_hard_share[pc$g == "North core"]), k3$local_hard_share, k3$random_hard_share_mean, rng(pc$local_hard_share[pc$g == "South core"]), rng(pc$local_hard_share[pc$g == "Coast core"]))
# range expansion
ce <- read.delim(file.path(R, "c4b_expansion_current_rules.tsv"))
b4 <- ce[ce$run_set == "B4", ]; nn <- ce[ce$run_set == "N4", ]
gv <- function(reg, ss) b4$hard_share[b4$region == reg & b4$sample_set == ss]
r_exp <- sprintf("Neutral expansions: sweep calls in %s%% of replicates. Single-origin sweeps typed hard in the core / expanded range: North %.2f / %.2f, Coast %.2f / %.2f, South %.2f / %.2f (6-44 typed calls per set). Standing-variant sweeps mostly undetected or soft.",
  rng(100 * nn$frac_sweep[nn$sample_set != "der_random"], 0), gv("north", "anc_core"), gv("north", "der_pooled"), gv("coast", "anc_core"), gv("coast", "der_pooled"), gv("south", "anc_core"), gv("south", "der_pooled"))
# selfed G2+ lines
SF <- c("North anc" = "diploshic_noG2plus_north_anc_20261205", "South anc" = "diploshic_south_anc_noG2plus_20261204", "South der" = "diploshic_noG2plus_south_der_20261205")
sel <- sapply(names(SF), function(g) { x <- read.delim(file.path(S, SF[[g]], "results/summary_by_subset.tsv")); x <- x[x$target_set == "keep_primary", ]
  dr <- x$hard_share[x$kind == "draw"]; sprintf("%s %.2f -> %.2f (same-size draws median %.2f, %.2f-%.2f)", to_cf(g), x$hard_share[x$kind == "full"], x$hard_share[x$kind == "noG2plus"], median(dr), min(dr), max(dr)) })
# C1 confusion correction (S16 Fig A)
c1 <- read.delim(file.path(U, "S13_panelA_used.tsv")); cc <- c1[c1$method == "corrected", ]; cc$lin <- c(core = "anc", frontier = "der", anc = "anc", der = "der")[cc$lin]
gc <- function(cl, l, s) cc$est[cc$clade == cl & cc$lin == l & cc$src == s]; pc1 <- function(cl, s) cc$p_anc_gt_der[cc$clade == cl & cc$lin == "anc" & cc$src == s]
r_c1 <- sprintf("Corrected proportion of hard sweeps, discoal / structured SLiM confusion: North core %.2f / %.2f vs frontier %.2f / %.2f (core > frontier in %.0f%% / %.0f%% of bootstraps); South core %.2f / %.2f vs frontier %.2f / %.2f (%.0f%% / %.0f%%); Coast estimates collapse to 0.",
  gc("north", "anc", "confusion: discoal"), gc("north", "anc", "confusion: SLiM"), gc("north", "der", "confusion: discoal"), gc("north", "der", "confusion: SLiM"),
  100 * pc1("north", "confusion: discoal"), 100 * pc1("north", "confusion: SLiM"), gc("south", "anc", "confusion: discoal"), gc("south", "anc", "confusion: SLiM"),
  gc("south", "der", "confusion: discoal"), gc("south", "der", "confusion: SLiM"), 100 * pc1("south", "confusion: discoal"), 100 * pc1("south", "confusion: SLiM"))
# C5 sample size
c5 <- read.delim(file.path(R, "c5_sample_size_current_rules.tsv"))
c5m <- function(g, role, smp) mean(c5$hard_share[c5$group == g & c5$classifier_role == role & c5$sample == smp], na.rm = TRUE)
pr <- unique(c5$classifier_role[c5$classifier_role != "own"])
r_c5 <- sprintf("Own classifier, full vs downsampled (mean of 5): North frontier (28 -> 18) %.2f vs %.3f; South core (23 -> 22) %.2f vs %.2f; Coast core (23 -> 17) %.2f vs %.2f. Partner classifier: North frontier %.2f vs %.2f.",
  c5m("north_der_node968", "own", "full"), c5m("north_der_node968", "own", "downsampled"), c5m("south_anc_node1145_noSCH", "own", "full"), c5m("south_anc_node1145_noSCH", "own", "downsampled"),
  c5m("coast_anc_node997", "own", "full"), c5m("coast_anc_node997", "own", "downsampled"), c5m("north_der_node968", pr, "full"), c5m("north_der_node968", pr, "downsampled"))
# per-population gradient (S16 Fig C)
pg <- read.delim(file.path(U, "S13_panelC_used.tsv"))
gtx <- function(cl, cls) { x <- pg[pg$clade == cl & pg$classifier_role == cls, ]; sprintf("%s %s classifier: rho %.2f (p = %.3f; lineage-model p = %.2f, %d units)", cl, c(anc = "core", der = "frontier")[sub("_classifier", "", cls)], x$spearman_rho, x$p, x$p_lin, x$n_units) }
r_grad <- paste0(paste(gtx("South", "anc_classifier"), gtx("South", "der_classifier"), gtx("North", "anc_classifier"), sep = "; "), "; North frontier classifier uninformative (0-3 hard calls per unit).")
# Ne and F (S16 Fig D)
d <- read.delim(file.path(U, "S13_panelD_used.tsv")); dF <- d[d$v == "Inbreeding F", ]; dN <- d[d$v == "Ne (x 1,000)", ]
r_ne <- sprintf("Harmonic-mean Ne 0-250k generations %s thousand; groups with larger Ne have higher proportion of hard sweeps (Spearman rho %.2f, six groups). Genome-wide F = 1 - Ho/He %s; the most soft-dominated group (North frontier) has the highest F (%.3f), rho %.2f.",
  rng(dN$x, 0), cor(dN$x, dN$y, method = "spearman"), rng(dF$x, 3), dF$x[dF$g == "North frontier"], cor(dF$x, dF$y, method = "spearman"))
# inversions (S16 Fig E)
iv <- read.delim(file.path(U, "S13_panelE_used.tsv")); dv <- tapply(seq_len(nrow(iv)), iv$g, function(i) abs(diff(iv$hard_share[i])))
r_inv <- sprintf("Proportion of hard sweeps with vs without targets in the buffered Chr5/8/14 inversions differs by at most %.3f (%s).", max(dv), paste(sprintf("%s %.2f -> %.2f", names(dv), sapply(names(dv), function(g) iv$hard_share[iv$g == g & iv$scope == "all"]), sapply(names(dv), function(g) iv$hard_share[iv$g == g & iv$scope == "no inversions"])), collapse = ", "))
# surfing (S16 Fig F)
sfm <- read.delim(file.path(U, "S13_panelF_used.tsv")); sfm$g <- GS[sfm$group]
r_surf <- sprintf("Sweep-marker clines beyond the matched neutral 95th percentile (5%% expected): %s.", paste(sprintf("%s %.2f", sfm$g, sfm$frac_beyond_null95), collapse = ", "))
# SNP filter and thresholds (S12 Fig A)
th <- read.delim(file.path(U, "S7_hard_share_by_rule_used.tsv")); th$label <- to_cf(th$label)
tr <- function(g, rule) th$hard_share[th$label == g & th$rule == rule]
r_th <- sprintf("Proportion of hard sweeps, core / frontier, current rule vs no SNP filter vs plain argmax: North %.2f / %.2f, %.2f / %.2f, %.2f / %.2f; South %.2f / %.2f, %.2f / %.2f, %.2f / %.2f; Coast %.2f / %.2f, %.2f / %.2f, %.2f / %.2f.",
  tr("North core", "d_P0.9_3fold_filter"), tr("North frontier", "d_P0.9_3fold_filter"), tr("North core", "d0_P0.9_3fold_nofilter"), tr("North frontier", "d0_P0.9_3fold_nofilter"), tr("North core", "a_argmax_nofilter"), tr("North frontier", "a_argmax_nofilter"),
  tr("South core", "d_P0.9_3fold_filter"), tr("South frontier", "d_P0.9_3fold_filter"), tr("South core", "d0_P0.9_3fold_nofilter"), tr("South frontier", "d0_P0.9_3fold_nofilter"), tr("South core", "a_argmax_nofilter"), tr("South frontier", "a_argmax_nofilter"),
  tr("Coast core", "d_P0.9_3fold_filter"), tr("Coast frontier", "d_P0.9_3fold_filter"), tr("Coast core", "d0_P0.9_3fold_nofilter"), tr("Coast frontier", "d0_P0.9_3fold_nofilter"), tr("Coast core", "a_argmax_nofilter"), tr("Coast frontier", "a_argmax_nofilter"))
# Q7b Relate age recovery
q7 <- read.delim(file.path(S, "relate_age_recovery_presplit_20261123/results/q7b_true_origin_by_group.tsv"))
qp <- q7[q7$true_origin == "pre", ]; qo <- q7[q7$true_origin == "post", ]
r_q7 <- sprintf("True pre-split alleles called pre %s, post %s (South frontier %.2f); true post-split alleles called post %s, pre at most %.2f; the rest ambiguous.",
  rng(qp$pre), rng(qp$post), qp$post[qp$pair == "south" & qp$focal == "der"], rng(qo$post), max(qo$pre))
# B1 shared standing variation (current rules, rerun 8 Dec 2026)
RT <- file.path(S, "current_rule_retabulation_20261207/results")
b1 <- read.delim(file.path(RT, "B1_shared_standing_current_rules.tsv")); b1 <- b1[b1$rule == "P0.9_3fold_filter", ]
b1t <- function(p, t, cl) { x <- b1[b1$pair == p & b1$target == t, ]; n <- x[[paste0("n_", cl)]]; k <- x[[paste0("n_common_", cl)]]
  if (n == 0) sprintf("%s: no %s markers", cl, cl) else sprintf("%s %d/%d (%.2f)", cl, k, n, k / n) }
b1g <- function(p, lab) sprintf("%s soft %s, hard %s", lab, sub("^soft ", "", b1t(p, "der", "soft")), sub("^hard ", "", b1t(p, "der", "hard")))
r_b1 <- sprintf("Focal-enriched derived alleles common (> 10%%) in the partner group, soft windows: North frontier %s, Coast frontier %s, South frontier %s. Hard windows: North frontier none typed, Coast frontier %s, South frontier %s (Fisher p = 1). Earlier argmax rule: South frontier hard 0.28 vs soft 0.11 (p = 0.015); this difference does not persist.",
  sub("^soft ", "", b1t("north", "der", "soft")), sub("^soft ", "", b1t("coast", "der", "soft")), sub("^soft ", "", b1t("south", "der", "soft")),
  sub("^hard ", "", b1t("coast", "der", "hard")), sub("^hard ", "", b1t("south", "der", "hard")))
# B7 introgression from other species (window part rerun under current rules, 8 Dec 2026; genome-wide D does not use windows)
gw <- read.delim(file.path(S, "species_level_introgression_20261113/results/B7_genomewide_anc_vs_der.tsv")); gw$toward_derived <- as.character(gw$toward_derived) == "True"
b7 <- read.delim(file.path(RT, "B7_window_fdM_current_rules.tsv")); b7 <- b7[b7$universe == "all_common_windows", ]
b7c <- read.delim(file.path(RT, "B7_candidate_windows_current_rules.tsv"))
w7 <- function(P1, rc, dn, cl) { x <- b7[b7$P1 == P1 & b7$recipient == rc & b7$donor == dn & b7$focal_class == cl, ]; sprintf("%+.3f (one-sided p = %.3f, %d windows)", x$diff, x$p_greater, x$n_focal) }
r_b7 <- sprintf("Genome-wide, %d of %d trios show excess sharing with the core group; the exceptions are decorus -> North frontier (D = %.3f-%.3f) and -> Coast frontier. fdM in frontier soft vs other windows: S. decorus -> North frontier %s; nasutus -> South frontier %s; nasutus -> Coast frontier %s. Clade-level donor candidate windows in current-rule sweeps: %d-%d per pair.",
  sum(!gw$toward_derived), nrow(gw), min(gw$D[gw$clade == "north" & gw$toward_derived]), max(gw$D[gw$clade == "north" & gw$toward_derived]),
  w7("north_anc", "north_der", "southern_decorus", "soft"), w7("south_anc", "south_der", "nasutus", "soft"), w7("coast_anc", "coast_der", "nasutus", "soft"),
  min(tapply(b7c$n_in_class, paste(b7c$recipient, b7c$donor), sum)), max(tapply(b7c$n_in_class, paste(b7c$recipient, b7c$donor), sum)))
r_cd <- sprintf("Neutral detected <= %.0f%% under every pair. Typing depends on the classifier (North frontier CNN soft-leaning, Coast frontier CNN hard-leaning) and on the simulated demography.", 100 * max(cd$detected[cd$true_class == "neutral"]))
stopifnot(nrow(b1) == 6, nrow(b7) == 16, nrow(ne) == 6, nrow(pc) == 10, nrow(sfm) == 6, nrow(qp) == 6, length(sel) == 3)

T <- data.frame(Test = character(), Question = character(), `Data and method` = character(), Result = character(), Conclusion = character(), `Shown in` = character(), check.names = FALSE)
add <- function(...) T[nrow(T) + 1, ] <<- c(...)
add("Held-out classifier accuracy", "Can the six diPloSHIC classifiers detect and type sweeps?",
    "1,500 held-out discoal simulations per group (300 per class), each group's own frozen CNN.", r_auc,
    "Detection is reliable in all groups; hard/soft typing is good but weakest in North frontier and Coast frontier.", "Fig 4A")
add("Classifier swap", "Is the contrast in the data or in the classifier trained on each group's demography?",
    "Real windows of each group (SNP filter, P(hard)+P(soft) >= 0.9, 3-fold rule) scored by all six frozen CNNs.", r_swap,
    "The North and South core > frontier direction is in the data; Coast both groups low (frontier slightly harder); absolute counts depend on the classifier.", "Fig 4B")
add("Structured SLiM simulations", "Does unmodelled population structure create false sweeps or mistype sweeps?",
    "500 neutral, hard and soft structured SLiM histories per group (locality demes, migration) through each group's own CNN, current rule.", r_st,
    "Structure gives few false sweeps; the North frontier classifier can call hard sweeps, so the near-absence of real North frontier hard calls is not a blind spot. Coast frontier typing leans hard.", "Fig 4C")
add("Cross-demography simulations", "Does a mismatch between true and training demography create sweeps or shift types?",
    sprintf("Each group's 1,500 discoal simulations scored by all six CNNs (%d demography x classifier x class rows).", nrow(cd)),
    r_cd,
    "Demographic mismatch does not create sweeps but can shift hard/soft proportions; supports the classifier-swap test.", "This table only")
add("Single sampling sites", "Does pooling distant populations make sweeps look soft?",
    "Sites with >= 4 diploids (10-km clusters) vs ten same-n random draws from the same group, full-group CNN.", r_site,
    "Pooling contributes to North frontier softness, but single North frontier sites stay far softer than North core sites.", "Fig 4D")
add("Range-expansion simulations", "Can expansion alone make single-origin sweeps look soft?",
    "Calibrated stepping-stone expansions with selfing (SLiM); neutral, new mutation at colonisation and standing-variant sweeps; sampled in the core and the expanded range.", r_exp,
    "Expansion can make identical single-origin sweeps look less hard in North and Coast; a caveat for the North contrast, not for South.", "Fig 4E")
add("Lab-selfed (G2+) lines removed", "Do lab-selfed sequenced lines inflate hard calls?",
    "Groups where removing G2+ plants leaves >= 16 plants; same-size random draws as controls.", paste0(paste(sel, collapse = "; "), "."),
    "Removing selfed lines changes proportion of hard sweeps no more than random subsampling of the same size.", "Fig 4F")
add("Confusion-matrix correction", "Does the contrast remain after correcting for classifier error rates?",
    "Adjusted classify-and-count (ACC) with discoal (primary) or structured SLiM confusion matrices; 1,000 paired 1-Mb block bootstraps.", r_c1,
    "North contrast robust; South direction holds; Coast uninformative (too few typed sweeps).", "S16 Fig A")
add("Sample size", "Do the different group sizes explain the contrast?",
    "Larger group of each pair downsampled 5 times to the partner's n, scored with own and partner CNNs.", r_c5,
    "Group size does not explain the contrasts.", "S16 Fig B")
add("Per-population gradient", "Does proportion of hard sweeps decline with distance from the clade core across populations?",
    "The 55 GEA populations (32 with >= 8 plants) subsampled to n = 8 from all 662 genomes, own clade CNNs; Spearman rho with km from the core; lineage as a random effect.", r_grad,
    "Proportion of hard sweeps declines with distance in South with both classifiers; in North only with the core classifier. Neither gradient is significant after lineage control. Distance and lineage are confounded.", "S16 Fig C")
add("Effective size and inbreeding", "Do Ne (Pennings & Hermisson) or selfing explain proportion of hard sweeps?",
    "Harmonic-mean Ne from each group's moments history; F from 131 focal samples; descriptive correlations across six groups.", r_ne,
    "Not explained by Ne (larger Ne should favour soft sweeps, the opposite) or by selfing (the most inbred group is the most soft).", "S16 Fig D")
add("Inversions", "Do known inversions drive the calls?", "Targets inside published Chr5/8/14 inversion coordinates (Kollar et al. 2025) +/- 0.5 Mb removed.", r_inv,
    "Not explained by inversions.", "S16 Fig E")
add("Allele surfing", "Can neutral surfing explain sweep-allele clines along the expansion?",
    "Derived-allele frequency vs distance from the core for sweep markers, compared with ~200 frequency-matched neutral SNPs; exact binomial test vs 5%.", r_surf,
    "Clines exceed surfing in North and Coast (selection along the expansion); weaker in South.", "S16 Fig F")
add("SNP filter and support cutoff", "Do SNP-poor windows or the chosen cutoffs drive the contrast?",
    "Proportion of hard sweeps with and without the SNP filter (>= 200 SNPs, >= 30% callable), at P(hard)+P(soft) >= 0.7 / 0.9 and plain argmax.", r_th,
    "North contrast stable under all rules; South gap smaller under the current rule; Coast core always low.", "S12 Fig A")
add("Polarization", "Are derived alleles correctly polarized with Porch?",
    "est-sfs (model 2) with Porch only or tilingii + Porch vs the direct Porch calls, genome-wide and at dated sweep markers.",
    "Two-outgroup est-sfs agrees at 97.0-97.7% of SNPs and 94-98% of sweep markers; disagreement concentrated at near-fixed derived alleles.",
    "No polarization-dependent analysis needs redoing.", "S10 Fig")
add("Relate age recovery", "Can Relate assign sweep alleles to before or after the split?",
    "Simulations under FSC histories, local selection in the focal group, true phase, Relate with real-data settings, interval rule vs the split CI.", r_q7,
    "Post-split calls are partly false (one third in the simulated mix); allele-age contrasts are reported with a false-post correction and treated as supporting.", "S15 Fig D, E")
add("Shared standing variation", "Are frontier soft sweeps standing variants shared with the core group?",
    "Partner-group frequency (> 10%) of focal-enriched derived FST markers (focal minus partner frequency >= 0.2) in hard vs soft windows (current rules).",
    r_b1, "Frontier soft sweeps are not mainly shared core standing variation; hard vs soft cannot be compared (few typed hard markers).", "This table only")
add("Introgression from other species", "Does introgression from non-guttatus species explain frontier softness?",
    "Native Dsuite on six-group trios with each donor taxon; fdM in current-rule sweep vs other windows (10,000 circular shifts).",
    r_b7, "Not explained by introgression: the genome-wide decorus excess in North frontier is not concentrated in its soft windows, and nasutus sharing in Coast frontier is raised in both hard and soft windows; see the introgression results for nasutus in South.", "This table only")
write_tab(T, "T_robustness", "<NUM> Table. Robustness tests of the core versus frontier difference in hard and soft sweeps.",
  c("Current sweep rules unless stated: 50-kb diPloSHIC targets with >= 200 segregating SNPs and >= 30% callable, P(hard)+P(soft) >= 0.9, hard/soft by the 3-fold rule (hard if P(hard) >= 3 P(soft), soft if the reverse, otherwise ambiguous).",
    "Proportion of hard sweeps = hard / (hard + soft). Core and frontier: the two focal groups of each clade.",
    "All rows that use empirical sweep windows apply the current rule (shared standing variation and introgression from other species rerun under it, 8 Dec 2026).",
    "'Not shown' rows are documented in the project notes and Methods."))
cat(nrow(T), "rows\n")
