# Step 4: per-trait linear mixed models and PERMANOVA (4 Dec 2026)
suppressPackageStartupMessages({library(lme4); library(lmerTest); library(emmeans); library(vegan)})
setwd("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/morphology_six_groups_20261204")
P <- readRDS("results/prepared.rds"); set.seed(20261204)
emm_options(lmer.df = "kenward-roger", lmerTest.limit = 5000, pbkrtest.limit = 5000)
G <- P$G; g <- P$g
six <- !is.na(g$group)
D0 <- data.frame(g[six, c("Code", "group_label", "clade", "lineage", "Batch", "BenchID", "TrayID", "pop", "match_level", "cross_type_sample")], G[six, P$analysis_traits])
D0$pop <- droplevels(D0$pop); D0$group_label <- droplevels(D0$group_label)
D0$selfed_line <- ifelse(is.na(D0$cross_type_sample), NA, ifelse(D0$cross_type_sample %in% c("Field", "Crossed"), "not_selfed", "selfed"))
floral5 <- c("TotalFlowerLength", "CorollaWidth", "CorollaTubeLength", "StamenLength", "PistilLength")
for (v in floral5) D0[[v]] <- G[six, v]
traits <- P$analysis_traits

fit_one <- function(D, v, extra = NULL) {
  dd <- D[!is.na(D[[v]]), ]; if (!is.null(extra)) dd <- dd[!is.na(dd[[extra]]), ]
  dd$y <- (dd[[v]] - mean(dd[[v]])) / sd(dd[[v]])        # SD units among six-group plants
  ng <- table(dd$group_label)
  if (any(ng < 2)) return(NULL)
  f <- paste("y ~ clade * lineage + Batch", if (!is.null(extra)) paste("+", extra), "+ (1|pop) + (1|BenchID) + (1|TrayID)")
  m <- suppressMessages(lmer(as.formula(f), data = dd, control = lmerControl(check.conv.singular = "ignore", check.nlev.gtr.1 = "ignore", check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore")))
  a <- anova(m, ddf = "Kenward-Roger", type = 3)
  em <- emmeans(m, ~ lineage | clade)
  w <- as.data.frame(summary(contrast(em, list(der_minus_anc = c(-1, 1)))))
  w$contrast <- paste0(w$clade, ": der - anc")
  e2 <- suppressMessages(emmeans(m, ~ lineage)); w2 <- as.data.frame(summary(contrast(e2, list(der_minus_anc = c(-1, 1)))))
  w2$contrast <- "all clades: der - anc"
  e3 <- suppressMessages(emmeans(m, ~ clade)); w3 <- as.data.frame(summary(pairs(e3, reverse = FALSE)))
  w3$contrast <- paste0("clade ", w3$contrast)
  ct <- rbind(w[, c("contrast", "estimate", "SE", "df", "t.ratio", "p.value")], w2[, c("contrast", "estimate", "SE", "df", "t.ratio", "p.value")],
              w3[, c("contrast", "estimate", "SE", "df", "t.ratio", "p.value")])
  vc <- as.data.frame(VarCorr(m))
  list(anova = data.frame(trait = v, term = rownames(a), F = a$`F value`, NumDF = a$NumDF, DenDF = a$DenDF, p = a$`Pr(>F)`),
       contr = data.frame(trait = v, ct),
       info = data.frame(trait = v, n_plants = nrow(dd), n_pops = length(unique(dd$pop)), t(as.matrix(ng)), check.names = FALSE,
                         var_pop = vc$vcov[vc$grp == "pop"], var_resid = vc$vcov[vc$grp == "Residual"], singular = isSingular(m)))
}
run_set <- function(D, traits, label, extra = NULL) {
  r <- lapply(traits, function(v) fit_one(D, v, extra)); r <- r[!sapply(r, is.null)]
  an <- do.call(rbind, lapply(r, `[[`, "anova")); ct <- do.call(rbind, lapply(r, `[[`, "contr")); inf <- do.call(rbind, lapply(r, `[[`, "info"))
  an <- an[an$term %in% c("clade", "lineage", "clade:lineage", extra), ]
  an$p_BH <- ave(an$p, an$term, FUN = function(p) p.adjust(p, "BH"))
  ct$p_BH <- ave(ct$p.value, ct$contrast, FUN = function(p) p.adjust(p, "BH"))
  an$analysis <- ct$analysis <- inf$analysis <- label
  list(anova = an, contr = ct, info = inf)
}
num <- function(df) { for (k in names(df)) if (is.numeric(df[[k]])) df[[k]] <- signif(df[[k]], 4); df }
R1 <- run_set(D0, traits, "primary_population_level")
R2 <- run_set(D0[D0$match_level == "sample", ], traits, "sensitivity_sample_level")
R3 <- run_set(D0[D0$match_level == "sample", ], traits, "sensitivity_sample_level_plus_selfed_line", extra = "selfed_line")
R4 <- run_set(D0, floral5, "supplementary_individual_floral_traits")
wr <- function(x, f) write.table(num(x), file.path("results", f), sep = "\t", row.names = FALSE, quote = FALSE)
wr(rbind(R1$anova, R2$anova, R3$anova, R4$anova), "LMM_anova_clade_lineage.tsv")
wr(rbind(R1$contr, R2$contr, R3$contr, R4$contr), "LMM_contrasts.tsv")
wr(rbind(R1$info, R2$info, R4$info), "LMM_model_info_n_per_group.tsv")
print(num(R1$anova[R1$anova$p < 0.05, ])); print(num(R1$contr[R1$contr$p.value < 0.05, ]))

# ---------------- PERMANOVA ----------------
pc <- readRDS("results/pca_objects.rds"); d6 <- pc$d6; X6 <- pc$X6
pm <- aggregate(as.data.frame(X6), list(pop = d6$popkey, group_label = d6$group_label), mean)
pm$clade <- factor(sub(" .*", "", pm$group_label), levels = c("North", "South", "Coast")); pm$lineage <- factor(sub(".* ", "", pm$group_label))
pm$n_plants <- as.vector(table(d6$popkey)[pm$pop])
Y <- scale(as.matrix(pm[, colnames(X6)]))
perm_tab <- function(fit, label) { x <- as.data.frame(fit); data.frame(analysis = label, term = rownames(x), x, check.names = FALSE) }
nperm <- 9999
out <- list()
out[[1]] <- perm_tab(adonis2(dist(Y) ~ clade * lineage, data = pm, permutations = nperm, by = "terms"), "popmeans_clade_then_lineage")
out[[2]] <- perm_tab(adonis2(dist(Y) ~ lineage * clade, data = pm, permutations = nperm, by = "terms"), "popmeans_lineage_then_clade")
out[[3]] <- perm_tab(adonis2(dist(Y) ~ group_label, data = pm, permutations = nperm), "popmeans_six_groups")
pw <- list()
pairs_list <- list(c("North anc", "North der"), c("South anc", "South der"), c("Coast anc", "Coast der"))
for (cl in c("North", "South", "Coast")) for (cl2 in c("North", "South", "Coast")) if (cl < cl2) pairs_list[[length(pairs_list) + 1]] <- c(cl, cl2)
for (pr in pairs_list) {
  if (grepl(" ", pr[1])) { sel <- pm$group_label %in% pr; f <- droplevels(factor(pm$group_label[sel])) } else { sel <- pm$clade %in% pr; f <- droplevels(pm$clade[sel]) }
  Ys <- scale(as.matrix(pm[sel, colnames(X6)]))
  a <- adonis2(dist(Ys) ~ f, permutations = nperm)
  bd <- permutest(betadisper(dist(Ys), f), permutations = 999)
  pw[[length(pw) + 1]] <- data.frame(comparison = paste(pr, collapse = " vs "), n_pops_1 = sum(f == levels(f)[1]), n_pops_2 = sum(f == levels(f)[2]),
                                     R2 = a$R2[1], F = a$F[1], p = a$`Pr(>F)`[1], betadisper_p = bd$tab$`Pr(>F)`[1])
}
pw <- do.call(rbind, pw); pw$p_BH <- p.adjust(pw$p, "BH")
bd6 <- permutest(betadisper(dist(Y), pm$group_label), permutations = 999)
# sensitivity: observed (not imputed) greenhouse-adjusted population means, populations with all trait means
A <- P$A[six, P$pca_traits]; po <- aggregate(A, list(pop = g$popkey[six], group_label = g$group_label[six]), mean, na.rm = TRUE)
po <- po[complete.cases(po[, P$pca_traits]), ]; po$clade <- factor(sub(" .*", "", po$group_label), levels = c("North", "South", "Coast")); po$lineage <- factor(sub(".* ", "", po$group_label))
out[[4]] <- perm_tab(adonis2(dist(scale(po[, P$pca_traits])) ~ clade * lineage, data = po, permutations = nperm, by = "terms"), sprintf("popmeans_observed_noimpute_%dpops", nrow(po)))
# sensitivity: imputation keeping plants with >=35% observed PCA traits (all 9 North der plants' populations except CTA retained)
k3 <- P$I3$keep; s3 <- !is.na(g$group[k3])
X3 <- P$I3$X[s3, ]; p3 <- aggregate(as.data.frame(X3), list(pop = g$popkey[k3][s3], group_label = g$group_label[k3][s3]), mean)
p3$clade <- factor(sub(" .*", "", p3$group_label), levels = c("North", "South", "Coast")); p3$lineage <- factor(sub(".* ", "", p3$group_label))
out[[6]] <- perm_tab(adonis2(dist(scale(p3[, colnames(X3)])) ~ clade * lineage, data = p3, permutations = nperm, by = "terms"), sprintf("popmeans_imputed_min35pct_%dpops", nrow(p3)))
for (cl in c("North", "South", "Coast")) { sel <- p3$clade == cl; a <- adonis2(dist(scale(p3[sel, colnames(X3)])) ~ lineage, data = p3[sel, ], permutations = nperm)
  pw_extra <- data.frame(comparison = paste0(cl, " anc vs der (min35pct imputation)"), n_pops_1 = sum(sel & p3$lineage == "anc"), n_pops_2 = sum(sel & p3$lineage == "der"), R2 = a$R2[1], F = a$F[1], p = a$`Pr(>F)`[1], betadisper_p = NA)
  if (!exists("pwx")) pwx <- pw_extra else pwx <- rbind(pwx, pw_extra) }
# plant level (pseudoreplicated; permutations ignore population structure -> anti-conservative, shown for comparison only)
out[[5]] <- perm_tab(adonis2(dist(scale(X6)) ~ clade * lineage, data = d6, permutations = nperm, by = "terms"), "plant_level_free_permutation_PSEUDOREPLICATED")
pt <- do.call(rbind, out)
wr(pt, "PERMANOVA_terms.tsv"); pwx$p_BH <- NA; wr(rbind(pw, pwx), "PERMANOVA_pairwise_popmeans.tsv")
wr(data.frame(test = "betadisper six groups (pop means)", F = bd6$tab$F[1], p = bd6$tab$`Pr(>F)`[1]), "PERMANOVA_betadisper_six_groups.tsv")
wr(data.frame(pm[, c("pop", "group_label", "n_plants")]), "PERMANOVA_population_table.tsv")
print(num(pt)); print(num(pw))
