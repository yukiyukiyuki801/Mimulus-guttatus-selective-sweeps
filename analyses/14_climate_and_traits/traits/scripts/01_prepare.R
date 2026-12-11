# six-group common-garden phenotypes.
# Step 1: match phenotyped M. guttatus plants to the six focal groups,
# choose per-trait transformations, build the floral-size PC, remove
# greenhouse batch/bench/tray effects and impute for PCA.
suppressPackageStartupMessages({library(lme4); library(missMDA)})
setwd("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/morphology_six_groups_20261204")
set.seed(20261204)

d <- read.csv("inputs/All_species_Phenotype_Data_Dec.12.2025.csv", check.names = TRUE, stringsAsFactors = FALSE)
g <- d[d$Species == "gutt", ]
stopifnot(nrow(g) == 658)
for (v in c("Flowering", "germ_time")) g[[v]] <- suppressWarnings(as.numeric(g[[v]]))
g$germ_time[!is.na(g$germ_time) & g$germ_time < 0] <- NA   # '-45427' spreadsheet error

s <- read.delim("../sample_crosstype_audit_20261203/results/six_group_sample_crosstype.tsv", stringsAsFactors = FALSE)
grp_levels <- c("north_anc_node672", "north_der_node968", "south_anc_node1145_noSCH",
                "south_der_node1194", "coast_anc_node997", "coast_der_node1057")
grp_lab <- c("North anc", "North der", "South anc", "South der", "Coast anc", "Coast der")
names(grp_lab) <- grp_levels

norm_pop <- function(x) {
  x <- sub("^[0-9]+ +", "", trimws(x))           # leading year prefix, e.g. '16 KFC'
  x <- toupper(gsub("[^A-Za-z0-9]", "", x))
  alias <- c(OBR = "OPR", FALLENLEAF = "FALLENLEAFLAKE", WRIGHTCABIN = "WRIGHTSLAKERD")
  ifelse(x %in% names(alias), alias[x], x)
}

# population -> group map from the six-group samples
s$popkey <- norm_pop(s$PopCode)
pm <- unique(s[, c("popkey", "group")])
conf <- pm[pm$popkey %in% pm$popkey[duplicated(pm$popkey)], ]
write.table(conf, "results/population_group_conflicts.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
if (nrow(conf)) cat("CONFLICTS:\n") ; print(conf)
pm <- pm[!pm$popkey %in% conf$popkey, ]

g$popkey <- norm_pop(g[["Population.1"]])
g$group_pop <- pm$group[match(g$popkey, pm$popkey)]
g$group_sample <- s$group[match(g$Code, s$code)]
g$cross_type_sample <- s$cross_type[match(g$Code, s$code)]
# a sample-level match must agree with its population-level match
chk <- g[!is.na(g$group_sample), ]
stopifnot(all(chk$group_sample == chk$group_pop, na.rm = TRUE))
g$match_level <- ifelse(!is.na(g$group_sample), "sample", ifelse(!is.na(g$group_pop), "population", "none"))
g$group <- factor(g$group_pop, levels = grp_levels)
g$group_label <- factor(grp_lab[as.character(g$group)], levels = grp_lab)
g$clade <- factor(sub(" .*", "", as.character(g$group_label)), levels = c("North", "South", "Coast"))
g$lineage <- factor(sub(".* ", "", as.character(g$group_label)), levels = c("anc", "der"))
g$Batch <- factor(g[["Batch.x"]]); g$BenchID <- factor(paste(g$Batch, g$Bench)); g$TrayID <- factor(paste(g$Batch, g$Bench, g$Tray))
g$pop <- factor(g$popkey)

# which six-group populations were / were not phenotyped
pp <- unique(s[, c("group", "PopCode", "popkey")])
pp$n_plants_pop_level <- sapply(pp$popkey, function(k) sum(g$popkey == k))
pp$n_plants_sample_level <- sapply(seq_len(nrow(pp)), function(i) sum(g$Code %in% s$code[s$popkey == pp$popkey[i]]))
pp$sheet_population <- sapply(pp$popkey, function(k) paste(unique(g[["Population.1"]][g$popkey == k]), collapse = ";"))
write.table(pp[order(pp$group, pp$popkey), ], "results/six_group_population_phenotype_coverage.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# ---------------- traits ----------------
floral <- c("TotalFlowerLength", "CorollaWidth", "CorollaTubeLength", "StamenLength", "PistilLength")
cont <- c("Flowering", "germ_time", "Node", "Stolons", "Internode12", "Internode23", "StemThick", floral,
          "PistilStamen", "proportion.absorbing", "gs", "sla", "d13C", "d15N", "CN", "stomata_density",
          "Stomata_length", "trichomes", "Lobing", "tlp", "Wilt", "Gs_wilt")
skew <- function(x) { x <- x[is.finite(x)]; m <- mean(x); mean((x - m)^3) / sd(x)^3 }
tf <- do.call(rbind, lapply(cont, function(v) {
  x <- g[[v]]; cand <- list(raw = x)
  if (min(x, na.rm = TRUE) >= 0) { cand$log1p <- log1p(x); cand$sqrt <- sqrt(x) }
  sk <- sapply(cand, skew); best <- names(which.min(abs(sk)))
  data.frame(trait = v, n_gutt = sum(!is.na(x)), completeness_gutt = round(mean(!is.na(x)), 3),
             skew_raw = round(sk["raw"], 3), skew_log1p = round(unname(sk["log1p"]), 3),
             skew_sqrt = round(unname(sk["sqrt"]), 3), transform = best)
}))
rownames(tf) <- tf$trait
tx <- function(x, how) switch(how, raw = x, log1p = log1p(x), sqrt = sqrt(x))
G <- g
for (v in cont) G[[v]] <- tx(g[[v]], tf[v, "transform"])

# floral size PC (all 658 guttatus with complete floral data, scaled transformed traits)
fl_cor <- cor(G[floral], use = "pairwise.complete.obs")
ok <- complete.cases(G[floral])
fp <- prcomp(G[ok, floral], scale. = TRUE)
if (mean(fp$rotation[, 1]) < 0) fp$rotation[, 1] <- -fp$rotation[, 1]
G$FloralPC1 <- NA; G$FloralPC1[ok] <- scale(G[ok, floral], fp$center, fp$scale) %*% fp$rotation[, 1]
write.table(data.frame(trait = floral, loading_PC1 = round(fp$rotation[, 1], 3), mean_r_with_others = round((colSums(fl_cor) - 1) / 4, 3)),
            "results/floral_PC_loadings.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("Floral PC1 explains %.1f%% (n=%d); mean pairwise r = %.2f\n", 100 * fp$sdev[1]^2 / sum(fp$sdev^2), sum(ok), mean(fl_cor[upper.tri(fl_cor)])))
tf <- rbind(tf, data.frame(trait = "FloralPC1", n_gutt = sum(ok), completeness_gutt = round(mean(ok), 3), skew_raw = round(skew(G$FloralPC1), 3),
                           skew_log1p = NA, skew_sqrt = NA, transform = "PC1 of 5 transformed floral traits", row.names = "FloralPC1"))
write.table(tf, "results/trait_transformations.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# ---------------- greenhouse adjustment ----------------
# y ~ Batch + (1|population) + (1|Batch:Bench) + (1|Batch:Bench:Tray) on all 658 guttatus;
# adjusted value = y - Batch fixed effect - Bench BLUP - Tray BLUP (population effect kept).
analysis_traits <- c("Flowering", "germ_time", "Node", "Stolons", "Internode12", "Internode23", "StemThick", "FloralPC1",
                     "PistilStamen", "proportion.absorbing", "gs", "sla", "d13C", "d15N", "CN", "stomata_density",
                     "Stomata_length", "trichomes", "Lobing", "tlp", "Wilt", "Gs_wilt")
A <- G; envvar <- list()
for (v in analysis_traits) {
  dd <- G[!is.na(G[[v]]), ]; dd$y <- dd[[v]]
  m <- lmer(y ~ Batch + (1 | pop) + (1 | BenchID) + (1 | TrayID), data = dd, REML = TRUE,
            control = lmerControl(check.conv.singular = "ignore"))
  re <- ranef(m); fe <- fixef(m)
  bshift <- ifelse(dd$Batch == levels(G$Batch)[2], fe[2], 0)
  bshift <- bshift - mean(ifelse(G$Batch == levels(G$Batch)[2], fe[2], 0), na.rm = TRUE)  # centre
  bb <- re$BenchID[as.character(dd$BenchID), 1]; tt <- re$TrayID[as.character(dd$TrayID), 1]
  A[[v]][!is.na(G[[v]])] <- dd$y - bshift - bb - tt
  vc <- as.data.frame(VarCorr(m))
  envvar[[v]] <- data.frame(trait = v, n = nrow(dd), batch_effect = round(fe[2], 4),
                            var_pop = vc$vcov[vc$grp == "pop"], var_bench = vc$vcov[vc$grp == "BenchID"],
                            var_tray = vc$vcov[vc$grp == "TrayID"], var_resid = vc$vcov[vc$grp == "Residual"])
}
ev <- do.call(rbind, envvar); ev$prop_bench_tray <- round((ev$var_bench + ev$var_tray) / (ev$var_pop + ev$var_bench + ev$var_tray + ev$var_resid), 3)
write.table(ev, "results/greenhouse_adjustment_variance_components.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# ---------------- imputation for PCA ----------------
pca_traits <- tf$trait[tf$trait %in% analysis_traits & tf$completeness_gutt >= 0.80]
pca_traits_sens <- tf$trait[tf$trait %in% analysis_traits & tf$completeness_gutt >= 0.70]
cat("PCA traits (>=80%):", pca_traits, "\nSensitivity (>=70%):", setdiff(pca_traits_sens, pca_traits), "\n")
impute <- function(D, traits, min_frac = 0.5) {
  X <- as.matrix(D[, traits]); keep <- rowMeans(!is.na(X)) >= min_frac
  Xs <- scale(X[keep, ])
  ncp <- estim_ncpPCA(Xs, ncp.max = 5, method.cv = "Kfold", nbsim = 20, verbose = FALSE)$ncp
  imp <- imputePCA(Xs, ncp = max(ncp, 2))$completeObs
  list(X = imp, keep = keep, ncp = max(ncp, 2))
}
I1 <- impute(A, pca_traits); I2 <- impute(A, pca_traits_sens); I0 <- impute(G, pca_traits)
I3 <- impute(A, pca_traits, min_frac = 0.35)   # sensitivity: keep plants with >=35% of PCA traits
cat("Imputation ncp:", I1$ncp, I2$ncp, I0$ncp, "; plants kept:", sum(I1$keep), sum(I2$keep), "\n")

meta <- c("Code", "Population.1", "PopNum", "popkey", "Batch.x", "GH", "Bench", "Tray", "Latitude", "Longitude", "Geogroup",
          "Class", "match_level", "group", "group_label", "clade", "lineage", "group_sample", "cross_type_sample")
saveRDS(list(g = g, G = G, A = A, meta = meta, analysis_traits = analysis_traits, pca_traits = pca_traits,
             pca_traits_sens = pca_traits_sens, I1 = I1, I2 = I2, I0 = I0, I3 = I3, tf = tf, fp = fp, grp_lab = grp_lab),
        "results/prepared.rds")

out <- g[, meta]; out$floralPC1 <- round(G$FloralPC1, 4)
out$included_in_primary_PCA <- I1$keep
write.table(out, "results/guttatus_plants_group_match.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
mt <- table(g$group_label, g$match_level)[, c("sample", "population")]
mt <- cbind(mt, total_population_level = rowSums(mt),
            populations_phenotyped = tapply(g$popkey, g$group_label, function(z) length(unique(z)))[rownames(mt)],
            populations_in_group = tapply(pp$popkey, grp_lab[pp$group], function(z) length(unique(z)))[rownames(mt)])
print(mt)
write.table(data.frame(group = rownames(mt), mt, check.names = FALSE), "results/match_counts.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# trait completeness per group (raw observed values)
cg <- sapply(c(cont, "FloralPC1"), function(v) tapply(!is.na(G[[v]]), g$group_label, sum))
cg <- rbind(cg, all_guttatus = sapply(c(cont, "FloralPC1"), function(v) sum(!is.na(G[[v]]))))
write.table(data.frame(trait = colnames(cg), t(cg), check.names = FALSE), "results/trait_n_per_group.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
