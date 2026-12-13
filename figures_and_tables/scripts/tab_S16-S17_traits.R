# common-garden trait tests, derived vs ancestral within each clade.
# Sources (read-only): selection_scans/morphology_six_groups_20261204/results/{LMM_contrasts, LMM_model_info_n_per_group,
#   trait_transformations, PERMANOVA_pairwise_popmeans, F2_PCscore_der_vs_anc}.tsv and results/prepared.rds (observed raw values,
#   population-level group matching). Phenotypes: Branch et al. bioRxiv 2026 (doi 10.64898/2026.09.30.755782).
# Writes tabs T_traits (one row per trait) and T_traits_multivariate (PERMANOVA and PC scores per clade).
source("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/paper_figures_plosbio_20261204/software/table_helpers.R")
M <- file.path(F, "selection_scans/morphology_six_groups_20261204/results")
ct <- read.delim(file.path(M, "LMM_contrasts.tsv")); inf <- read.delim(file.path(M, "LMM_model_info_n_per_group.tsv"), check.names = FALSE)
tf <- read.delim(file.path(M, "trait_transformations.tsv")); P <- readRDS(file.path(M, "prepared.rds"))
LAB <- c(Flowering = "Flowering time", germ_time = "Germination time", Node = "Node of first flower", Stolons = "Stolons",
  Internode12 = "Internode 1-2 length", Internode23 = "Internode 2-3 length", StemThick = "Stem thickness", FloralPC1 = "Floral size PC1",
  PistilStamen = "Pistil - stamen length (herkogamy)", proportion.absorbing = "UV-absorbing proportion of corolla", gs = "Stomatal conductance (gs)",
  sla = "Specific leaf area", d13C = "d13C", d15N = "d15N", CN = "C:N ratio", stomata_density = "Stomatal density", Stomata_length = "Stomatal length",
  trichomes = "Trichomes", Lobing = "Leaf lobing", tlp = "Turgor loss point", Wilt = "Wilt", Gs_wilt = "gs at wilt",
  TotalFlowerLength = "Total flower length", CorollaWidth = "Corolla width", CorollaTubeLength = "Corolla tube length", StamenLength = "Stamen length", PistilLength = "Pistil length")
cl <- c("North", "South", "Coast")
g <- P$g; six <- !is.na(g$group_label); stopifnot(sum(six) == 113)
rawv <- function(v) if (v %in% names(g)) g[[v]] else P$G[[v]]     # Floral PC1 exists only as the transformed PC score
row <- function(v, an) {
  x <- rawv(v)[six]; gl <- as.character(g$group_label[six])
  out <- data.frame(Trait = LAB[[v]], Analysis = ifelse(an == "primary_population_level", "primary", "supplementary floral trait"),
                    Transform = if (v == "FloralPC1") "PC1 of 5 floral traits" else tf$transform[tf$trait == v], check.names = FALSE)
  for (c in cl) {
    k <- ct[ct$trait == v & ct$analysis == an & ct$contrast == paste0(c, ": der - anc"), ]; stopifnot(nrow(k) == 1)
    a <- x[gl == paste(c, "anc")]; d <- x[gl == paste(c, "der")]
    out[[paste(c, "n core/frontier")]] <- sprintf("%d / %d", sum(!is.na(a)), sum(!is.na(d)))
    out[[paste(c, "mean core")]] <- signif(mean(a, na.rm = TRUE), 3); out[[paste(c, "mean frontier")]] <- signif(mean(d, na.rm = TRUE), 3)
    out[[paste(c, "effect (SD)")]] <- round(k$estimate, 2); out[[paste(c, "p")]] <- signif(k$p.value, 2); out[[paste(c, "q (BH)")]] <- signif(k$p_BH, 2)
  }
  out }
T1 <- rbind(do.call(rbind, lapply(P$analysis_traits, row, an = "primary_population_level")),
            do.call(rbind, lapply(c("TotalFlowerLength", "CorollaWidth", "CorollaTubeLength", "StamenLength", "PistilLength"), row, an = "supplementary_individual_floral_traits")))
# n check against the model input (primary traits)
ip <- inf[inf$analysis == "primary_population_level", ]
for (v in P$analysis_traits) { r <- T1[T1$Trait == LAB[[v]] & T1$Analysis == "primary", ]; i <- ip[ip$trait == v, ]
  for (c in cl) stopifnot(r[[paste(c, "n core/frontier")]] == sprintf("%d / %d", i[[paste(c, "anc")]], i[[paste(c, "der")]])) }
stopifnot(nrow(T1) == 27)
write_tab(T1, "T_traits", "<NUM> Table. Common-garden traits of frontier vs core groups within each clade.",
  c("Plants of the six focal groups grown in a common greenhouse garden (Branch et al. 2026), matched to groups by population (113 plants).",
    "n core/frontier: plants with an observed value. Means: raw observed values (units as in the source data; Floral size PC1 is a score).",
    "Effect (SD): frontier minus core estimated marginal mean from a linear mixed model, trait ~ clade x lineage + batch + (1|population) + (1|bench) + (1|tray), trait transformed (column Transform, least-skewed of raw / log(x+1) / sqrt) and z-scored among six-group plants. Kenward-Roger df; observed values only, no imputation.",
    "q (BH): Benjamini-Hochberg across the 22 primary traits within each contrast; the five individual floral traits form a separate supplementary family.",
    "Germination time may reflect seed age (North frontier seeds collected in 2016) rather than genetic differences.",
    "Plants were grown after one refresh generation; maternal effects are reduced, not removed. North frontier has only 9 plants from 5 populations, so its tests have low power."))

# multivariate
pm <- read.delim(file.path(M, "PERMANOVA_pairwise_popmeans.tsv")); pc <- read.delim(file.path(M, "F2_PCscore_der_vs_anc.tsv"))
T2 <- rbind(do.call(rbind, lapply(cl, function(c) { k <- pm[pm$comparison == sprintf("%s anc vs %s der", c, c), ]; stopifnot(nrow(k) == 1)
  data.frame(Clade = c, Measure = "PERMANOVA, 16 traits (population means)", `Populations core/frontier` = sprintf("%d / %d", k$n_pops_1, k$n_pops_2),
             `Effect` = sprintf("R2 = %.3f", k$R2), p = signif(k$p, 2), `q (BH)` = signif(k$p_BH, 2), check.names = FALSE) })),
  do.call(rbind, lapply(seq_len(nrow(pc)), function(i) data.frame(Clade = pc$clade[i], Measure = paste(pc$PC[i], "score"), `Populations core/frontier` = "",
    Effect = sprintf("%+.2f SD (SE %.2f)", pc$estimate[i], pc$SE[i]), p = signif(pc$p[i], 2), `q (BH)` = signif(pc$p_BH[i], 2), check.names = FALSE))))
T2 <- T2[order(match(T2$Clade, cl)), ]; stopifnot(nrow(T2) == 15)
write_tab(T2, "T_traits_multivariate", "<NUM> Table. Multivariate common-garden divergence of frontier vs core groups within each clade.",
  c("PERMANOVA: Euclidean distance on scaled population means of 16 traits (>= 80% complete; imputed by regularized iterative PCA, greenhouse-adjusted), 9,999 permutations; q = BH across the pairwise comparisons.",
    "PC scores: scores on PC1-PC4 of the six-group trait PCA (PC1 24.6%, PC2 15.6% of variance); effect = frontier minus core from score ~ clade x lineage + (1|population); q = BH across the 12 tests.",
    "North frontier is represented by 3 populations in the PERMANOVA (5 when plants with >= 35% observed traits are imputed; p = 0.04)."))
cat(dim(T1), dim(T2), "\n")
