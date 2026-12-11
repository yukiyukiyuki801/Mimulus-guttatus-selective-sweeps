# lineage, ENM/evoregion and BioGeoBEARS (max 1 region) summary tables. Reads existing files read-only.
# Sources:
#   paper_figures_plosbio_20261204/results/S_lineage_tree_lineages.tsv (made by software/S2_lineage_tree.R: n samples, populations, UFBoot)
#   paper_figures_plosbio_20261204/results/S_herodotools_lineage_enm_summary.tsv (made by software/S4_herodotools.R: AUC, TSS, occupied grid cells)
#   enm/sdm_modeling_lineages_no_thin_current_maxent/combined/<lineage>_presence_background_training_points.csv (presence records)
#   herodotools/biogeobears_22tips_dated_AD_20261108/max1/inputs/original_ENM_region_occupation.tsv (cells per K = 4 evoregion A-D)
#   herodotools/biogeobears_22tips_dated_AD_20261108/max1/inputs/tip_region_assignments_review.tsv (coded tip region)
#   herodotools/biogeobears_22tips_dated_AD_20261108/max1/model_comparison.tsv, model_attempt_status.tsv, selected_model.txt
#   herodotools/biogeobears_22tips_dated_AD_20261108/max1/node_ages_and_modal_ranges.tsv, dated_node_ages.tsv, DIVALIKEJ_node_range_probabilities.tsv
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
BG <- file.path(F, "herodotools/biogeobears_22tips_dated_AD_20261108/max1"); E <- file.path(F, "enm/sdm_modeling_lineages_no_thin_current_maxent/combined")
REG <- c(A = "A interior / Great Basin", B = "B north (Pacific Northwest to Alaska)", C = "C southwest (Arizona / New Mexico / Mexico)", D = "D California")

# ---- lineages ----
lo <- read.delim(file.path(O, "results/S_lineage_tree_lineages.tsv"), stringsAsFactors = FALSE)
tr <- read.delim(file.path(BG, "inputs/tip_region_assignments_review.tsv"), stringsAsFactors = FALSE)
stopifnot(nrow(lo) == 23, sum(lo$n) == 662, setequal(tr$lineage, lo$lineage[!lo$excl]))
k <- match(lo$lineage, tr$lineage); stopifnot(all(tr$n_samples[k] == lo$n, na.rm = TRUE), all(tr$n_localities[k] == lo$npop, na.rm = TRUE))
L <- data.frame(Lineage = lo$lineage, Clade = lo$clade, Samples = lo$n, Sites = lo$npop, `UFBoot support (%)` = lo$ufb,
  `BioGeoBEARS region` = ifelse(is.na(k), NA, REG[tr$coded_region[k]]),
  `Region source` = ifelse(is.na(k), NA, ifelse(grepl("ENM", tr$assignment_source[k]), "modal ENM grid cells", "sampled locations")),
  Note = ifelse(lo$excl, "excluded from dating and BioGeoBEARS (basal southern BDR/TCR samples)", ifelse(lo$lineage == "S_stony", "single sample; no crown support", NA)),
  check.names = FALSE)
write_tab(L, "T_lineages", "<NUM> Table. The 23 M. guttatus lineage units.", c(
  "Lineage units are well-supported clades of the per-sample IQ-TREE tree of the 662 M. guttatus (4-fold, LD-pruned SNPs), named by clade (N/C/S) and tree node.",
  "Samples and Sites = number of sequenced samples and sampling sites in each lineage. UFBoot = ultrafast bootstrap support for the lineage crown (-: single sample).",
  "BioGeoBEARS region = the single K = 4 evoregion (Herodotools) coded for the lineage tip: the region holding most of its ENM-occupied 0.5-degree cells, or, for lineages without an ENM, the region of its sampled sites.",
  "S_node666 was removed before dating and biogeographic analysis, leaving 22 lineages."))

# ---- ENM + evoregion occupation ----
en <- read.delim(file.path(O, "results/S_herodotools_lineage_enm_summary.tsv"), stringsAsFactors = FALSE)
oc <- read.delim(file.path(BG, "inputs/original_ENM_region_occupation.tsv"), stringsAsFactors = FALSE)
stopifnot(nrow(en) == 18, setequal(unique(oc$lineage), en$lineage))
nocc <- sapply(en$lineage, function(l) { p <- read.csv(file.path(E, paste0(l, "_presence_background_training_points.csv"))); sum(p$Occurrence == 1) })
fr <- t(sapply(en$lineage, function(l) { o <- oc[oc$lineage == l, ]; stopifnot(sum(o$n_cells) == en$n[en$lineage == l]); setNames(o$occupation_fraction, o$evoregion)[c("A", "B", "C", "D")] }))
main <- colnames(fr)[max.col(fr, ties.method = "first")]
H <- data.frame(Lineage = en$lineage, Clade = en$clade, `Presence records` = unname(nocc),
  `Occupied grid cells` = en$n, `Main evoregion` = unname(REG[main]), `Share in main evoregion` = round(apply(fr, 1, max), 2),
  `Share A` = round(fr[, "A"], 2), `Share B` = round(fr[, "B"], 2), `Share C` = round(fr[, "C"], 2), `Share D` = round(fr[, "D"], 2), check.names = FALSE)
stopifnot(all(main == tr$coded_region[match(en$lineage, tr$lineage)]))
write_tab(H, "T_herodotools_enm", "<NUM> Table. Lineage niche models and evoregion occupation.", c(
  "One MaxEnt ecological niche model (current climate, no spatial thinning) per lineage with at least 7 presence records (18 of 22 dated lineages).",
  "Presence records = sampled individuals with coordinates used as presences. Model evaluation scores (AUC, TSS) are given in S4 Fig A.",
  "Occupied grid cells = 0.5-degree cells predicted present (binary map); these define the lineage-by-cell matrix used by Herodotools.",
  "Evoregions = K = 4 Herodotools evoregions (A interior / Great Basin, B north, C southwest, D California). Shares = fraction of occupied cells in each evoregion; main evoregion = largest share (the region coded for BioGeoBEARS)."))

# ---- BioGeoBEARS models ----
mc <- read.delim(file.path(BG, "model_comparison.tsv")); st <- read.delim(file.path(BG, "model_attempt_status.tsv"))
sel <- trimws(readLines(file.path(BG, "selected_model.txt"))[1]); stopifnot(sel == "DIVALIKEJ", nrow(st) == 6)
NM <- c(DEC = "DEC", DECJ = "DEC+J", DIVALIKE = "DIVALIKE", DIVALIKEJ = "DIVALIKE+J", BAYAREALIKE = "BAYAREALIKE", BAYAREALIKEJ = "BAYAREALIKE+J")
M <- merge(st[, c("model", "usable_starts", "status")], mc, by = "model", all.x = TRUE); M <- M[match(names(NM), M$model), ]
Mt <- data.frame(Model = NM[M$model], Status = ifelse(M$status == "usable", "estimated", "not estimable with one-region ranges"),
  `Usable starts` = paste0(M$usable_starts, "/3"), `log L` = round(M$log_likelihood, 3), k = M$n_parameters,
  d = signif(M$d, 3), e = signif(M$e, 3), j = signif(M$j, 3), AIC = round(M$AIC, 3), AICc = round(M$AICc, 3),
  `Delta AICc` = round(M$delta_AICc, 3), `AICc weight` = round(M$AICc_weight, 3), Selected = ifelse(M$model == sel, "yes", NA), check.names = FALSE)
stopifnot(sum(Mt$Status == "estimated") == 3)
write_tab(Mt, "T_biogeobears_models", "<NUM> Table. BioGeoBEARS model comparison (ranges of one region).", c(
  "22 dated lineages, four regions (K = 4 evoregions A-D), maximum range size 1; branch lengths from the MCMCtree dated tree (median ages, Ma). Three optimization starts per model.",
  "Without +J, models have no way to change range when ranges hold one region (no range expansion is possible), so DEC, DIVALIKE and BAYAREALIKE could not be fitted.",
  "d = dispersal, e = extinction (at its lower bound 1e-12), j = founder-event (jump) rate. k = free parameters.",
  "The three +J models have identical likelihoods (differences < 1e-6); DIVALIKE+J is the nominal selected model and the three give the same node ranges."))

# ---- BioGeoBEARS nodes ----
na <- read.delim(file.path(BG, "node_ages_and_modal_ranges.tsv")); na <- na[na$model == sel & na$node_type == "internal", ]
da <- read.delim(file.path(BG, "dated_node_ages.tsv")); pr <- read.delim(file.path(BG, paste0(sel, "_node_range_probabilities.tsv")))
stopifnot(nrow(na) == 21, all(na$node_label %in% da$node_label))
de <- da$descendant_clades[match(na$node_label, da$node_label)]
short <- function(x) paste(sub("^([NCS])_node", "\\1", sub("S_stony", "S stony", strsplit(x, ",")[[1]])), collapse = ", ")
other <- sapply(na$node_label, function(n) { q <- pr[pr$node_label == n & pr$state != "null" & pr$probability >= 0.05, ]; q <- q[order(-q$probability), ]
  q <- q[q$state != na$modal_range[na$node_label == n], ]; if (!nrow(q)) NA else paste(sprintf("%s %.2f", q$state, q$probability), collapse = "; ") })
N <- data.frame(Node = na$node_label, `Descendant lineages (n)` = sapply(strsplit(de, ","), length), `Descendant lineages` = sapply(de, short),
  `Median age (Ma)` = round(na$median_age_Ma, 3), `95% interval low (Ma)` = round(na$lower_025_Ma, 3), `95% interval high (Ma)` = round(na$upper_975_Ma, 3),
  `Most probable range` = na$modal_range, Probability = round(na$modal_probability, 3), `Other ranges (P >= 0.05)` = unname(other), check.names = FALSE)
N <- N[order(-N$`Median age (Ma)`), ]
write_tab(N, "T_biogeobears_nodes", "<NUM> Table. Node ages and ancestral ranges of the 22 dated lineages (DIVALIKE+J, one region).", c(
  "Model comparison (ranges of one region, 3 starts each): DEC, DIVALIKE and BAYAREALIKE are not estimable without the jump parameter; DEC+J, DIVALIKE+J and BAYAREALIKE+J reach the same log likelihood (-21.393, k = 3, AICc 50.12, weight 0.333 each). DIVALIKE+J is shown; the three tied models give the same most probable range at all 21 nodes (probabilities equal to 4 decimals).",
  "Internal nodes of the dated lineage tree, oldest first. Ages: MCMCtree posterior median and 95% interval (million years ago), 500 genes, fixed topology, soft calibrations.",
  "Descendant lineages abbreviated as N/C/S + node number. The oldest node is the M. guttatus crown.",
  "Most probable range = ancestral region with highest marginal probability under DIVALIKE+J with ranges of one region (A interior / Great Basin, B north, C southwest, D California).",
  "Other ranges = remaining regions with probability >= 0.05."))
