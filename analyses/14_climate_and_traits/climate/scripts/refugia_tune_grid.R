# broader MaxEnt tuning to improve the refugia models (user: no GBIF; same sampling-site
# occurrences). Same data and workflow as refugia_enm.R; grid:
#   background buffer 100 / 200 / 300 / 500 km (accessible area; NOTE: AUC depends on background extent, so buffers are compared
#   side by side, not selected on AUC alone)
#   predictors: sel6 (bio5, bio6, bio12, bio15, bio8, bio18), all19, pca19 (PCs of standardized bio1-19 explaining 95% variance,
#   rotation fitted on presence + background of that buffer)
#   feature classes l, lq, lqh, lqhp, h ; regularization multiplier 0.25, 0.5, 1, 2, 4, 8
#   evaluation: random 10-fold cross-validation (10 runs, each withholding a random 10% of occurrence cells and of background), as
#   MaxEnt replicates = 10 / crossvalidate (user choice). Spatial blocks not used. Metrics: mean test
#   AUC, mean 10th-percentile training-presence omission (OR10), and mean continuous Boyce index (Hirzel et al. 2006, 10 moving
#   windows over suitability) on test presences vs test background.
# Env REF_THIN=none: use every unique sampling coordinate (no per-cell thinning; user wants maximum sample size).
# Args: set (northern | southern | merged). Output refugia/<set>_tuning_grid.tsv
suppressPackageStartupMessages({ library(terra); library(maxnet); library(dismo) })
args <- commandArgs(TRUE); SET <- args[1]
D <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/climate_paleo_20261201"
WC <- "/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/enm/climate/worldclim_5m/derived"
cur <- rast(file.path(WC, "current_bio1_19_5m.tif")); names(cur) <- paste0("bio", 1:19)
SEL6 <- c("bio5", "bio6", "bio12", "bio15", "bio8", "bio18")
meta <- read.delim("/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/population_sweeps_existing_classifiers_20261114/design/sample_metadata_662.tsv")
occ <- if (SET == "merged") meta[meta$iqtree_three_clade %in% c("northern", "southern"), ] else meta[meta$iqtree_three_clade == SET, ]
xy <- unique(cbind(as.numeric(occ$Long), as.numeric(occ$Lat))); xy <- xy[complete.cases(xy), , drop = FALSE]
THIN <- Sys.getenv("REF_THIN", "cell") != "none"   # cell = one record per 5-arc-min cell (default); none = every unique sampling coordinate
allcells <- cellFromXY(cur, xy); okc <- complete.cases(extract(cur, allcells))
cells <- if (THIN) unique(allcells[okc]) else allcells[okc]   # unthinned: duplicate cells kept (more weight on densely sampled cells)
P0 <- as.data.frame(extract(cur, cells)); pxy <- if (THIN) xyFromCell(cur, cells) else xy[okc, , drop = FALSE]; pts <- vect(pxy, crs = "EPSG:4326")
boyce <- function(p, b) {   # continuous Boyce index (Spearman of P/E ratio over moving windows)
  r <- range(c(p, b)); w <- (r[2] - r[1]) / 10; s <- seq(r[1], r[2] - w, length.out = 100)
  pe <- sapply(s, function(a) { fp <- mean(p >= a & p < a + w); fe <- mean(b >= a & b < a + w); if (fe > 0) fp / fe else NA })
  ok <- is.finite(pe); if (sum(ok) < 5) return(NA); suppressWarnings(cor(s[ok], pe[ok], method = "spearman")) }
set.seed(7); K <- 10; km <- kmeans(pxy, centers = K, nstart = 25); fold_sp <- km$cluster; uc <- unique(cells); fc_ <- setNames(sample(rep(1:K, length.out = length(uc))), uc); fold_rd <- unname(fc_[as.character(cells)])   # folds by cell: duplicates of one cell never split between training and test
out <- list()
for (bufkm in c(100, 200, 300, 500)) {
  buf <- aggregate(buffer(pts, bufkm * 1000)); cand <- cells(mask(cur[[1]], buf), buf)[, 2]
  cand <- setdiff(cand[!is.na(values(cur[[1]])[cand])], unique(cells)); set.seed(20261201 + bufkm)
  bgc <- sample(cand, min(10000, length(cand))); B0 <- as.data.frame(extract(cur, bgc)); bxy <- xyFromCell(cur, bgc)
  ok <- complete.cases(B0); B0 <- B0[ok, ]; bxy <- bxy[ok, ]
  bf_sp <- apply(bxy, 1, function(p) which.min(colSums((t(km$centers) - p)^2))); bf_rd <- sample(rep(1:K, length.out = nrow(B0)))
  pc <- prcomp(rbind(P0, B0), scale. = TRUE); npc <- which(cumsum(pc$sdev^2) / sum(pc$sdev^2) >= .95)[1]
  sets <- list(sel6 = list(P = P0[, SEL6], B = B0[, SEL6]), all19 = list(P = P0, B = B0),
               pca19 = list(P = as.data.frame(predict(pc, P0)[, 1:npc]), B = as.data.frame(predict(pc, B0)[, 1:npc])))
  for (vs in names(sets)) for (fc in c("l", "lq", "lqh", "lqhp", "h")) for (rm in c(.25, .5, 1, 2, 4, 8)) {
    for (cvn in c("random")) {   # user: 10-fold = 10 runs, each withholding a random 10% of occurrences (as MaxEnt replicates=10, crossvalidate)
      pf <- if (cvn == "spatial") fold_sp else fold_rd; bf <- if (cvn == "spatial") bf_sp else bf_rd
      om <- auc <- by <- c()
      for (f in 1:K) {
        Ptr <- sets[[vs]]$P[pf != f, , drop = FALSE]; Btr <- sets[[vs]]$B[bf != f, , drop = FALSE]
        tr <- c(rep(1, nrow(Ptr)), rep(0, nrow(Btr))); dat <- rbind(Ptr, Btr)
        m <- tryCatch(maxnet(tr, dat, maxnet.formula(tr, dat, classes = fc), regmult = rm), error = function(e) NULL)
        if (is.null(m) || sum(pf == f) < 2) next
        ptr <- predict(m, Ptr, type = "cloglog", clamp = TRUE); pte <- predict(m, sets[[vs]]$P[pf == f, , drop = FALSE], type = "cloglog", clamp = TRUE)
        bte <- predict(m, sets[[vs]]$B[bf == f, , drop = FALSE], type = "cloglog", clamp = TRUE)
        om <- c(om, mean(pte < quantile(ptr, .1))); auc <- c(auc, dismo::evaluate(p = as.numeric(pte), a = as.numeric(bte))@auc)
        by <- c(by, boyce(as.numeric(pte), as.numeric(bte)))
      }
      out[[length(out) + 1]] <- data.frame(set = SET, buffer_km = bufkm, predictors = vs, n_pc = ifelse(vs == "pca19", npc, NA), fc = fc, rm = rm,
                                           cv = cvn, folds = length(auc), auc = mean(auc), or10 = mean(om), boyce = mean(by, na.rm = TRUE))
    }
  }
  cat(SET, bufkm, "done\n")
}
T <- do.call(rbind, out); write.table(T, file.path(D, "refugia", paste0(SET, if (THIN) "" else "_nothin", "_tuning_grid.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
S <- T[T$cv == "random", ]; S <- S[order(S$buffer_km, S$or10, -S$auc), ]
print(do.call(rbind, lapply(split(S, S$buffer_km), function(x) x[1:3, ])))
