# refit the best-tuned MaxEnt model per set and project it to LGM refugium maps.
# Selection from refugia/<set>_tuning_grid.tsv (random 10-fold CV): among settings with mean OR10 <= 0.20, take the highest mean
# continuous Boyce index, then the highest mean AUC (if none reach OR10 <= 0.20, the lowest OR10). "Good enough" flag: Boyce >= 0.5 and
# AUC >= 0.70 (reported; maps are produced either way and labelled). Refit on all occurrence cells with the chosen background buffer,
# predictors (sel6 / all19 / pca19 with the same PCA rotation applied to current and LGM rasters), feature classes and regularization.
# Projection: cloglog with clamping to WorldClim 1.4 current and LGM 3-GCM mean (5 arc-min), no ice mask. Refugium = LGM cells >=
# 10th-percentile training presence (P10). Extrapolation flag = any raw bioclim predictor outside the training range.
# Args: set. Outputs refugia/best_<set>_* (rasters, summary, map PNG/PDF).
suppressPackageStartupMessages({ library(terra); library(maxnet) })
SET <- commandArgs(TRUE)[1]
D <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/climate_paleo_20261201"; R <- file.path(D, "refugia")
WC <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/enm/climate/worldclim_5m/derived"
cur <- rast(file.path(WC, "current_bio1_19_5m.tif")); lgm <- rast(file.path(WC, "lgm_CCSM4_MIROC-ESM_MPI-ESM-P_mean_bio1_19_5m.tif"))
names(cur) <- names(lgm) <- paste0("bio", 1:19); SEL6 <- c("bio5", "bio6", "bio12", "bio15", "bio8", "bio18")
THIN <- Sys.getenv("REF_THIN", "cell") != "none"
T <- read.delim(file.path(R, paste0(SET, if (THIN) "" else "_nothin", "_tuning_grid.tsv")))
CS <- file.path(R, "common_setting.tsv")   # identical setting for all sets (user): chosen by select_common.py
if (file.exists(CS)) { cs <- read.delim(CS); best <- T[T$buffer_km == cs$buffer_km & T$predictors == cs$predictors & T$fc == cs$fc & T$rm == cs$rm, ][1, ]
} else { cand <- T[T$or10 <= 0.20, ]; if (!nrow(cand)) cand <- T[T$or10 == min(T$or10), ]; best <- cand[order(-cand$boyce, -cand$auc), ][1, ] }
good <- isTRUE(best$boyce >= 0.5 && best$auc >= 0.70)
cat(SET, "chosen:", best$buffer_km, best$predictors, best$fc, best$rm, "AUC", round(best$auc, 3), "OR10", round(best$or10, 3), "Boyce", round(best$boyce, 3), "good", good, "\n")
meta <- read.delim("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_existing_classifiers_20261114/design/sample_metadata_662.tsv")
occ <- if (SET == "merged") meta[meta$iqtree_three_clade %in% c("northern", "southern"), ] else meta[meta$iqtree_three_clade == SET, ]
xy <- unique(cbind(as.numeric(occ$Long), as.numeric(occ$Lat))); xy <- xy[complete.cases(xy), , drop = FALSE]
allcells <- cellFromXY(cur, xy); okc <- complete.cases(extract(cur, allcells))
cells <- if (THIN) unique(allcells[okc]) else allcells[okc]
P0 <- as.data.frame(extract(cur, cells)); pxy <- if (THIN) xyFromCell(cur, cells) else xy[okc, , drop = FALSE]; pts <- vect(pxy, crs = "EPSG:4326")
buf <- aggregate(buffer(pts, best$buffer_km * 1000)); cc <- cells(mask(cur[[1]], buf), buf)[, 2]
cc <- setdiff(cc[!is.na(values(cur[[1]])[cc])], unique(cells)); set.seed(20261201 + best$buffer_km)   # same background draw as tuning
bgc <- sample(cc, min(10000, length(cc))); B0 <- as.data.frame(extract(cur, bgc)); B0 <- B0[complete.cases(B0), ]
if (best$predictors == "sel6") { tf <- function(df) df[, SEL6] } else if (best$predictors == "all19") { tf <- function(df) df } else {
  pc <- prcomp(rbind(P0, B0), scale. = TRUE); k <- best$n_pc; tf <- function(df) as.data.frame(predict(pc, df)[, 1:k, drop = FALSE]) }
P <- tf(P0); B <- tf(B0); pa <- c(rep(1, nrow(P)), rep(0, nrow(B))); dat <- rbind(P, B)
m <- maxnet(pa, dat, maxnet.formula(pa, dat, classes = best$fc), regmult = best$rm)
pred <- function(r) { df <- as.data.frame(r, cells = TRUE, na.rm = TRUE); o <- rast(r[[1]]); values(o) <- NA
  o[df$cell] <- as.numeric(predict(m, tf(df[, paste0("bio", 1:19)]), type = "cloglog", clamp = TRUE)); o }
sc <- pred(cur); sl <- pred(lgm); thr <- as.numeric(quantile(predict(m, P, type = "cloglog", clamp = TRUE), .1))
used <- if (best$predictors == "sel6") SEL6 else paste0("bio", 1:19); rng <- apply(rbind(P0, B0)[, used], 2, range)
vl <- as.data.frame(lgm, cells = TRUE, na.rm = TRUE); outside <- rowSums(sapply(used, function(z) vl[[z]] < rng[1, z] | vl[[z]] > rng[2, z])) > 0
ext <- rast(lgm[[1]]); values(ext) <- NA; ext[vl$cell] <- as.numeric(outside); ref <- sl >= thr
for (nm in c("suitability_current", "suitability_lgm", "refugium_lgm_P10", "lgm_extrapolation")) {
  r <- switch(nm, suitability_current = sc, suitability_lgm = sl, refugium_lgm_P10 = ref, lgm_extrapolation = ext)
  writeRaster(r, file.path(R, paste0("best_", SET, if (THIN) "" else "_nothin", "_", nm, ".tif")), overwrite = TRUE) }
s <- data.frame(set = SET, buffer_km = best$buffer_km, predictors = best$predictors, fc = best$fc, rm = best$rm, cv = "random10fold",
                cv_auc = best$auc, cv_or10 = best$or10, cv_boyce = best$boyce, good_enough = good, occurrence_cells = nrow(P), threshold_P10 = thr,
                current_suitable_cells = global(sc >= thr, "sum", na.rm = TRUE)[1, 1], lgm_refugium_cells = global(ref, "sum", na.rm = TRUE)[1, 1],
                lgm_refugium_extrapolated_cells = global(ref & (ext == 1), "sum", na.rm = TRUE)[1, 1])
write.table(s, file.path(R, paste0("best_", SET, if (THIN) "" else "_nothin", "_summary.tsv")), sep = "\t", quote = FALSE, row.names = FALSE); print(s)
lab <- sprintf("%s | %d km, %s, %s, rm %g | CV AUC %.2f, OR10 %.2f, Boyce %.2f%s", SET, best$buffer_km, best$predictors, toupper(best$fc), best$rm,
               best$auc, best$or10, best$boyce, ifelse(good, "", " | BELOW 'good enough'"))
for (dev in c("png", "pdf")) {
  if (dev == "png") png(file.path(R, paste0("best_", SET, if (THIN) "" else "_nothin", "_maps.png")), width = 2100, height = 800, res = 140) else pdf(file.path(R, paste0("best_", SET, if (THIN) "" else "_nothin", "_maps.pdf")), width = 15, height = 5.7)
  par(mfrow = c(1, 3), oma = c(0, 0, 2, 0))
  plot(sc, main = "Current suitability (cloglog)", range = c(0, 1)); points(pxy, pch = 16, cex = .4, col = "red")
  plot(sl, main = "LGM suitability (cloglog)", range = c(0, 1))
  plot(ref, main = "LGM refugium (>= P10); grey = extrapolation", col = c("grey92", "darkgreen"), legend = FALSE)
  plot(ext, add = TRUE, col = c(NA, adjustcolor("grey20", .45)), legend = FALSE)
  mtext(lab, outer = TRUE, cex = .9); dev.off() }
