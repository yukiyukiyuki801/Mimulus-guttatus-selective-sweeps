# Refugium = LGM suitability >= P10 AND LGM climate within the training range (non-extrapolated; Elith et al. 2010 MESS logic),
# replacing the unmasked refugium (user: Alaska/BC coastal band at the LGM is not credible). No ice mask. Continuous suitability panels.
suppressPackageStartupMessages(library(terra))
R <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/climate_paleo_20261201/refugia"
for (S in c("northern", "southern")) {
  s <- read.delim(file.path(R, paste0("best_", S, "_summary.tsv"))); thr <- s$threshold_P10
  sc <- rast(file.path(R, paste0("best_", S, "_suitability_current.tif"))); sl <- rast(file.path(R, paste0("best_", S, "_suitability_lgm.tif")))
  ext <- rast(file.path(R, paste0("best_", S, "_lgm_extrapolation.tif")))
  ref <- (sl >= thr) & (ext == 0); writeRaster(ref, file.path(R, paste0("best_", S, "_refugium_lgm_P10_nonextrap.tif")), overwrite = TRUE)
  cat(S, "refugium cells: all", global(sl >= thr, "sum", na.rm = TRUE)[1, 1], "non-extrapolated", global(ref, "sum", na.rm = TRUE)[1, 1], "\n")
  occ <- read.delim("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_existing_classifiers_20261114/design/sample_metadata_662.tsv")
  occ <- occ[occ$iqtree_three_clade == S, ]
  for (dev in c("png", "pdf")) {
    if (dev == "png") png(file.path(R, paste0("best_", S, "_maps_v2.png")), width = 2100, height = 800, res = 140) else pdf(file.path(R, paste0("best_", S, "_maps_v2.pdf")), width = 15, height = 5.7)
    par(mfrow = c(1, 3), oma = c(0, 0, 2, 0)); pal <- hcl.colors(50, "YlGn", rev = TRUE)
    plot(sc, main = "Current suitability (cloglog)", col = pal, range = c(0, 1), type = "continuous"); points(as.numeric(occ$Long), as.numeric(occ$Lat), pch = 16, cex = .4, col = "red")
    plot(sl, main = "LGM suitability (cloglog)", col = pal, range = c(0, 1), type = "continuous")
    plot(ref, main = "LGM refugium: >= P10 and within training climate", col = c("grey92", "darkgreen"), legend = FALSE, type = "classes")
    mtext(sprintf("%s | %d km, %s, %s, rm %g | CV AUC %.2f, OR10 %.2f, Boyce %.2f", S, s$buffer_km, s$predictors, toupper(s$fc), s$rm, s$cv_auc, s$cv_or10, s$cv_boyce), outer = TRUE)
    dev.off() } }
